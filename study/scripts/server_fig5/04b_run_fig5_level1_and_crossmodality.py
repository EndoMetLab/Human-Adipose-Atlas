#!/usr/bin/env python3
"""
Figure 5b & 5e Comprehensive Reference Mapping & Cross-Modality OOD Validation:
1. Bidirectional cross-cohort Level-1 transfer (CAP -> GSE176171 [130,511] & GSE176171 -> CAP [217,328])
   using scPoli + scArches (winner of Fig. 1e Level-1 benchmark).
2. Full-atlas scPoli reference (347,839 nuclei, 20 donor batches, 11 Level-1 classes) mapped onto:
   (a) Independent external snRNA-seq cohort SCP2849 (130,664 abdominal SAT nuclei, 8 major author classes);
   (b) Cross-modality whole-cell SVF scRNA-seq cohort Tabula Sapiens Fat (93,195 10x 3' v3 cells,
       evaluating shared SVF classes, missing-mature-adipocyte capture bias, and out-of-distribution
       uncertainty rejection on erythrocytes, skeletal muscle cells, and enterocytes).

All source files in ./work/server are read-only; outputs written to ./study/fig5_mapping_scpower_v1/results.
"""
from __future__ import annotations

import gc
import json
import os
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "12")
os.environ.setdefault("MKL_NUM_THREADS", "12")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread
from sklearn.metrics import f1_score, precision_score, recall_score
import torch
from scarches.models.scpoli import scPoli

SEED = 8701
UNKNOWN = "Unknown_Query"

WORK_IN = Path("./work/benchmark/inputs")
TS_H5AD = Path("./work/server/data/CELLxGENE_Tabula_Sapiens_Fat/Tabula_Sapiens_Fat_f0a4155a.h5ad")
HOME_BASE = Path("./study/fig5_mapping_scpower_v1")
OUT_DIR = HOME_BASE / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def log(msg: str) -> None:
    print(f"[Fig5-Map {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def train_scpoli_ref(adata_ref: ad.AnnData, n_epochs: int = 30, pre_epochs: int = 22) -> scPoli:
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    X_dense = adata_ref.X.toarray().astype(np.float32) if sp.issparse(adata_ref.X) else np.asarray(adata_ref.X, dtype=np.float32)
    ad_fit = ad.AnnData(
        X=X_dense,
        obs=adata_ref.obs[["batch_id", "broad_cell_type"]].copy(),
        var=adata_ref.var.copy(),
    )
    model = scPoli(
        adata=ad_fit,
        condition_keys="batch_id",
        cell_type_keys="broad_cell_type",
        unknown_ct_names=[UNKNOWN],
        recon_loss="mse",
        latent_dim=15,
        hidden_layer_sizes=[128, 64],
        embedding_dims=5,
    )
    model.train(
        n_epochs=n_epochs,
        pretraining_epochs=pre_epochs,
        eta=10,
        batch_size=1024,
        unlabeled_prototype_training=False,
    )
    return model


def map_query_scpoli(ref_model: scPoli, X_query_dense: np.ndarray, batch_ids: np.ndarray, var_df: pd.DataFrame):
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    obs_q = pd.DataFrame({
        "batch_id": batch_ids.astype(str),
        "broad_cell_type": UNKNOWN,
    })
    ad_q = ad.AnnData(X=X_query_dense, obs=obs_q, var=var_df.copy())
    adapted = scPoli.load_query_data(
        adata=ad_q,
        reference_model=ref_model,
        labeled_indices=[],
        unknown_ct_names=[UNKNOWN],
    )
    adapted.train(
        n_epochs=15,
        pretraining_epochs=15,
        eta=10,
        batch_size=1024,
        unlabeled_prototype_training=False,
    )
    res_raw = adapted.classify(ad_q, scale_uncertainties=False)["broad_cell_type"]
    res_scaled = adapted.classify(ad_q, scale_uncertainties=True)["broad_cell_type"]
    preds = np.asarray(res_raw["preds"], dtype=str)
    raw_dist = np.asarray(res_raw["uncert"], dtype=np.float32)
    scaled_uncert = np.asarray(res_scaled["uncert"], dtype=np.float32)
    q_latent = adapted.get_latent(ad_q, mean=True).astype(np.float32)
    return preds, raw_dist, scaled_uncert, q_latent


def compute_confusion_and_metrics(y_true: pd.Series, y_pred: pd.Series, tag: str):
    ct = pd.crosstab(y_true, y_pred, dropna=False)
    ct_norm = ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)

    common = sorted(set(y_true.unique()) & set(y_pred.unique()))
    mask = y_true.isin(common)
    yt = y_true[mask]
    yp = y_pred[mask]

    w_prec = float(precision_score(yt, yp, labels=common, average="weighted", zero_division=0))
    w_rec = float(recall_score(yt, yp, labels=common, average="weighted", zero_division=0))
    w_f1 = float(f1_score(yt, yp, labels=common, average="weighted", zero_division=0))
    m_f1 = float(f1_score(yt, yp, labels=common, average="macro", zero_division=0))
    acc = float((yt.to_numpy() == yp.to_numpy()).mean())

    summary = {
        "task": tag,
        "n_total_cells": int(len(y_true)),
        "n_common_ontology_cells": int(mask.sum()),
        "n_common_classes": int(len(common)),
        "accuracy": acc,
        "weighted_precision": w_prec,
        "weighted_recall": w_rec,
        "weighted_f1": w_f1,
        "macro_f1": m_f1,
    }
    log(f"[{tag}] Acc={acc:.4f}, Weighted Prec={w_prec:.4f}, Weighted Recall={w_rec:.4f}, Macro-F1={m_f1:.4f}")
    return ct, ct_norm, summary


def load_tabula_sapiens_3804(genes_3804: list[str]):
    log("Loading Tabula Sapiens Fat 10x 3' v3 raw counts via h5py (read-only)...")
    with h5py.File(TS_H5AD, "r") as f:
        def read_cat_or_arr(grp):
            if isinstance(grp, h5py.Group) and "categories" in grp:
                cats = [c.decode("utf-8") if isinstance(c, bytes) else str(c) for c in grp["categories"][:]]
                codes = grp["codes"][:]
                return np.array([cats[c] if c >= 0 else "" for c in codes], dtype=object)
            arr = grp[:]
            return np.array([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in arr], dtype=object)

        assay = read_cat_or_arr(f["obs"]["assay"])
        cell_type = read_cat_or_arr(f["obs"]["cell_type"])
        free_annot = read_cat_or_arr(f["obs"]["free_annotation"])
        compartment = read_cat_or_arr(f["obs"]["compartment"])
        donor_id = read_cat_or_arr(f["obs"]["donor_id"])
        cell_ids = read_cat_or_arr(f["obs"]["_index"])

        raw_var_names = read_cat_or_arr(f["raw"]["var"]["feature_name"])
        indptr = f["raw"]["X"]["indptr"][:]
        indices = f["raw"]["X"]["indices"][:]
        data = f["raw"]["X"]["data"][:]
        n_cells = len(indptr) - 1
        n_genes = len(raw_var_names)
        X_raw = sp.csr_matrix((data, indices, indptr), shape=(n_cells, n_genes), dtype=np.float32)

    # Filter to 10x 3' v3 droplet cells (93,195 cells, excluding 1,220 full-length Smart-seq2 plate cells)
    keep_10x = assay == "10x 3' v3"
    X_raw = X_raw[keep_10x]
    obs_ts = pd.DataFrame({
        "cell_id": cell_ids[keep_10x],
        "donor_id": donor_id[keep_10x],
        "cell_type": cell_type[keep_10x],
        "free_annotation": free_annot[keep_10x],
        "compartment": compartment[keep_10x],
    })
    obs_ts["batch_id"] = "TabulaSapiens__" + obs_ts["donor_id"].astype(str)

    # Full-library log1p(CP10K) normalization before subsetting to 3,804 reference genes
    lib_sizes = np.asarray(X_raw.sum(axis=1)).ravel()
    valid = lib_sizes > 0
    X_raw = X_raw[valid]
    obs_ts = obs_ts.iloc[valid].reset_index(drop=True)
    lib_sizes = lib_sizes[valid]

    inv_sf = sp.diags(10000.0 / lib_sizes)
    X_norm = (inv_sf @ X_raw).tocsr()
    X_norm.data = np.log1p(X_norm.data)

    # Align columns to exact 3,804 reference genes (sum duplicate gene symbols if any)
    gene_to_cols: dict[str, list[int]] = {}
    for idx_g, gname in enumerate(raw_var_names):
        s = str(gname).strip()
        if s:
            gene_to_cols.setdefault(s, []).append(idx_g)

    X_aligned = np.zeros((X_norm.shape[0], len(genes_3804)), dtype=np.float32)
    matched = 0
    for j, g in enumerate(genes_3804):
        cols = gene_to_cols.get(g)
        if cols:
            matched += 1
            if len(cols) == 1:
                X_aligned[:, j] = X_norm[:, cols[0]].toarray().ravel()
            else:
                X_aligned[:, j] = np.asarray(X_norm[:, cols].sum(axis=1)).ravel()
    log(f"Tabula Sapiens 10x cells={len(obs_ts)}, matched reference genes={matched}/{len(genes_3804)}")
    return X_aligned, obs_ts


def harmonize_ts_label(row) -> tuple[str, str]:
    """Return (harmonized_level1_or_ood, category_group: 'In-atlas SVF' vs 'Out-of-distribution' vs 'Ambiguous')."""
    ct = str(row["cell_type"]).lower()
    fa = str(row["free_annotation"]).lower()
    if "enterocyte" in fa or "enterocyte" in ct:
        return "OOD: Enterocyte", "Out-of-distribution"
    if "erythrocyte" in ct or "erythrocyte" in fa or "platelet" in ct:
        return "OOD: Erythrocyte/Platelet", "Out-of-distribution"
    if ct == "muscle cell" or "fast muscle" in fa or fa == "muscle cell":
        return "OOD: Skeletal muscle", "Out-of-distribution"
    if "hematopoietic precursor" in ct:
        return "OOD: Hematopoietic precursor", "Out-of-distribution"
    if ct == "leukocyte":
        return "Broad leukocyte (untyped)", "Ambiguous"
    if any(k in ct for k in ["fibroblast", "mesenchymal stem cell"]) and "myofibroblast" not in ct:
        return "Stromal/ASC", "In-atlas SVF"
    if any(k in ct for k in ["macrophage", "monocyte", "neutrophil", "dendritic"]):
        return "Myeloid/DC", "In-atlas SVF"
    if any(k in ct for k in ["t cell", "b cell", "natural killer", "nk t", "plasma cell"]):
        return "Lymphoid", "In-atlas SVF"
    if "endothelial" in ct:
        return "Endothelial", "In-atlas SVF"
    if any(k in ct for k in ["smooth muscle", "pericyte", "myofibroblast"]):
        return "Pericyte/SMC", "In-atlas SVF"
    if "mast" in ct:
        return "Mast", "In-atlas SVF"
    return f"Other ({ct})", "Ambiguous"


def harmonize_scp2849_label(lbl: str) -> str:
    m = {
        "ASPCs": "Stromal/ASC",
        "Adipocytes": "Adipocyte",
        "ECs": "Endothelial",
        "Myeloid immune cells": "Myeloid/DC",
        "Pericytes": "Pericyte/SMC",
        "SMCs": "Pericyte/SMC",
        "Lymphoid immune cells": "Lymphoid",
        "Mast cells": "Mast",
        "Lymphatic ECs": "Lymphatic endothelial",
    }
    return m.get(str(lbl), str(lbl))


def main():
    adata = ad.read_h5ad(WORK_IN / "allcell_347839_3804.h5ad")
    genes_3804 = adata.var_names.tolist()
    log(f"Loaded reference AnnData: {adata.shape}, GPU={torch.cuda.is_available()}")

    summaries = []

    # ------------------------------------------------------------------
    # 1. Bidirectional Level-1 transfer: CAP <-> GSE176171
    # ------------------------------------------------------------------
    for ref_ds, qry_ds in [("CAP", "GSE176171"), ("GSE176171", "CAP")]:
        tag = f"{ref_ds}_to_{qry_ds}"
        log(f"=== Bidirectional Level-1 transfer: {tag} ===")
        ad_ref = adata[adata.obs["dataset"] == ref_ds].copy()
        ad_qry = adata[adata.obs["dataset"] == qry_ds].copy()
        model_bi = train_scpoli_ref(ad_ref, n_epochs=28, pre_epochs=20)
        Xq = ad_qry.X.toarray().astype(np.float32)
        preds, raw_u, scl_u, _ = map_query_scpoli(model_bi, Xq, ad_qry.obs["batch_id"].to_numpy(), adata.var)

        ct, ct_norm, summ = compute_confusion_and_metrics(
            pd.Series(ad_qry.obs["broad_cell_type"].to_numpy(), name="True_Label"),
            pd.Series(preds, name="Predicted_Label"),
            tag,
        )
        ct.to_csv(OUT_DIR / f"level1_confusion_counts_{tag}.csv")
        ct_norm.to_csv(OUT_DIR / f"level1_confusion_rownorm_{tag}.csv")
        # Repeat evaluation after applying the 0.5 uncertainty threshold.
        keep = scl_u <= 0.5
        _, ct_norm_filt, summ_filt = compute_confusion_and_metrics(
            pd.Series(ad_qry.obs["broad_cell_type"].to_numpy()[keep], name="True_Label"),
            pd.Series(preds[keep], name="Predicted_Label"),
            f"{tag}_uncert_le_0.5",
        )
        summ_filt["retained_fraction"] = float(keep.mean())
        ct_norm_filt.to_csv(OUT_DIR / f"level1_confusion_rownorm_{tag}_filt05.csv")
        summaries.extend([summ, summ_filt])
        del ad_ref, ad_qry, Xq, model_bi
        torch.cuda.empty_cache()
        gc.collect()

    # ------------------------------------------------------------------
    # 2. Train Full-Atlas Reference Model (all 347,839 nuclei)
    # ------------------------------------------------------------------
    log("=== Training Full-Atlas scPoli Reference Model (347,839 nuclei, 20 donor batches) ===")
    full_ref_model = train_scpoli_ref(adata, n_epochs=30, pre_epochs=22)
    ref_latent = full_ref_model.get_latent(
        ad.AnnData(X=adata.X.toarray().astype(np.float32), obs=adata.obs[["batch_id", "broad_cell_type"]].copy(), var=adata.var.copy()),
        mean=True,
    ).astype(np.float32)

    # ------------------------------------------------------------------
    # 3. Map External Independent snRNA-seq Cohort: SCP2849 (130,664 nuclei)
    # ------------------------------------------------------------------
    scp_status = HOME_BASE / "scp2849_export_status.txt"
    for _ in range(90):
        if scp_status.exists():
            break
        time.sleep(5)
    if scp_status.exists():
        log("=== Mapping External Independent snRNA-seq Cohort SCP2849 ===")
        X_scp = mmread(WORK_IN / "scp2849_3804_lognorm.mtx").T.tocsr().toarray().astype(np.float32)
        md_scp = pd.read_csv(WORK_IN / "scp2849_metadata.csv.gz", dtype=str)
        scp_batches = ("SCP2849__" + md_scp["donor_id"].astype(str)).to_numpy()
        preds_scp, raw_u_scp, scl_u_scp, _ = map_query_scpoli(full_ref_model, X_scp, scp_batches, adata.var)

        true_scp = md_scp["labels_major"].map(harmonize_scp2849_label)
        ct_scp, ct_scp_norm, summ_scp = compute_confusion_and_metrics(
            pd.Series(true_scp.to_numpy(), name="Author_Label"),
            pd.Series(preds_scp, name="Predicted_Label"),
            "External_SCP2849_all",
        )
        ct_scp.to_csv(OUT_DIR / "level1_confusion_counts_SCP2849.csv")
        ct_scp_norm.to_csv(OUT_DIR / "level1_confusion_rownorm_SCP2849.csv")

        keep_scp = scl_u_scp <= 0.5
        _, ct_scp_filt, summ_scp_filt = compute_confusion_and_metrics(
            pd.Series(true_scp.to_numpy()[keep_scp], name="Author_Label"),
            pd.Series(preds_scp[keep_scp], name="Predicted_Label"),
            "External_SCP2849_uncert_le_0.5",
        )
        summ_scp_filt["retained_fraction"] = float(keep_scp.mean())
        ct_scp_filt.to_csv(OUT_DIR / "level1_confusion_rownorm_SCP2849_filt05.csv")
        summaries.extend([summ_scp, summ_scp_filt])
        del X_scp
        torch.cuda.empty_cache()
        gc.collect()

    # ------------------------------------------------------------------
    # 4. Map Cross-Modality SVF scRNA-seq Cohort: Tabula Sapiens Fat (93,195 cells)
    # ------------------------------------------------------------------
    log("=== Mapping Cross-Modality SVF scRNA-seq Cohort: Tabula Sapiens Fat ===")
    X_ts, obs_ts = load_tabula_sapiens_3804(genes_3804)
    preds_ts, raw_u_ts, scl_u_ts, ts_latent = map_query_scpoli(
        full_ref_model, X_ts, obs_ts["batch_id"].to_numpy(), adata.var
    )

    harm_info = [harmonize_ts_label(r) for _, r in obs_ts.iterrows()]
    obs_ts["harmonized_label"] = [x[0] for x in harm_info]
    obs_ts["ood_group"] = [x[1] for x in harm_info]
    obs_ts["predicted_level1"] = preds_ts
    obs_ts["raw_uncertainty"] = raw_u_ts
    obs_ts["scaled_uncertainty"] = scl_u_ts

    # Merge Lymphatic endothelial into Endothelial only for harmonized Tabula Sapiens comparison since TS labels all as 'endothelial cell'
    pred_for_ts = pd.Series(preds_ts).replace({"Lymphatic endothelial": "Endothelial"})
    in_mask = (obs_ts["ood_group"] == "In-atlas SVF").to_numpy()
    ct_ts, ct_ts_norm, summ_ts = compute_confusion_and_metrics(
        pd.Series(obs_ts.loc[in_mask, "harmonized_label"].to_numpy(), name="TS_SVF_Label"),
        pd.Series(pred_for_ts.to_numpy()[in_mask], name="Predicted_Label"),
        "CrossModality_TabulaSapiens_SVF_all",
    )
    ct_ts.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_counts.csv")
    ct_ts_norm.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_rownorm.csv")

    keep_ts = in_mask & (scl_u_ts <= 0.5)
    _, ct_ts_filt, summ_ts_filt = compute_confusion_and_metrics(
        pd.Series(obs_ts.loc[keep_ts, "harmonized_label"].to_numpy(), name="TS_SVF_Label"),
        pd.Series(pred_for_ts.to_numpy()[keep_ts], name="Predicted_Label"),
        "CrossModality_TabulaSapiens_SVF_uncert_le_0.5",
    )
    summ_ts_filt["retained_fraction"] = float((scl_u_ts[in_mask] <= 0.5).mean())
    ct_ts_filt.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_rownorm_filt05.csv")
    summaries.extend([summ_ts, summ_ts_filt])

    # OOD Uncertainty Summary per cell type (In-atlas SVF vs Erythrocyte / Muscle / Enterocyte OOD)
    ood_summary = (
        obs_ts.groupby(["ood_group", "harmonized_label"], observed=True)
        .agg(
            n_cells=("cell_id", "count"),
            mean_scaled_uncert=("scaled_uncertainty", "mean"),
            median_scaled_uncert=("scaled_uncertainty", "median"),
            q75_scaled_uncert=("scaled_uncertainty", lambda s: float(np.quantile(s, 0.75))),
            frac_rejected_gt05=("scaled_uncertainty", lambda s: float((s > 0.5).mean())),
            frac_rejected_gt04=("scaled_uncertainty", lambda s: float((s > 0.4).mean())),
            mean_raw_dist=("raw_uncertainty", "mean"),
            top_predicted=("predicted_level1", lambda s: s.value_counts().index[0]),
        )
        .reset_index()
        .sort_values(["ood_group", "median_scaled_uncert"], ascending=[True, False])
    )
    ood_summary.to_csv(OUT_DIR / "tabula_sapiens_ood_uncertainty_summary.csv", index=False)

    # Modality capture comparison (snRNA-seq Reference 347,839 vs SVF scRNA-seq 93,195)
    ref_comp = adata.obs["broad_cell_type"].value_counts(normalize=True).rename("snRNA_atlas_fraction")
    ts_pred_comp = pd.Series(preds_ts[scl_u_ts <= 0.5]).value_counts(normalize=True).rename("SVF_mapped_fraction")
    ts_author_comp = obs_ts.loc[in_mask, "harmonized_label"].value_counts(normalize=True).rename("SVF_author_fraction")
    comp_df = pd.concat([ref_comp, ts_pred_comp, ts_author_comp], axis=1).fillna(0.0).reset_index().rename(columns={"index": "cell_type"})
    comp_df.to_csv(OUT_DIR / "modality_capture_snRNA_vs_SVF_comparison.csv", index=False)

    # Retain all out-of-reference cells in the UMAP subsample.
    log("Computing joint Reference + Tabula Sapiens Query UMAP for Panel 5e visualization...")
    rng = np.random.default_rng(SEED)
    ref_sub_idx = rng.choice(adata.n_obs, size=25000, replace=False)
    ood_idx = np.flatnonzero((obs_ts["ood_group"] == "Out-of-distribution").to_numpy())
    in_idx = np.flatnonzero((obs_ts["ood_group"] == "In-atlas SVF").to_numpy())
    ts_in_sub = rng.choice(in_idx, size=min(18000, len(in_idx)), replace=False)
    ts_sub_idx = np.sort(np.concatenate([ood_idx, ts_in_sub]))

    Z_joint = np.vstack([ref_latent[ref_sub_idx], ts_latent[ts_sub_idx]])
    obs_joint = pd.DataFrame({
        "source": (["Reference_snRNA"] * len(ref_sub_idx)) + (["Query_TabulaSapiens_SVF"] * len(ts_sub_idx)),
        "label": np.concatenate([
            adata.obs["broad_cell_type"].to_numpy()[ref_sub_idx],
            obs_ts["harmonized_label"].to_numpy()[ts_sub_idx],
        ]),
        "predicted_level1": np.concatenate([
            adata.obs["broad_cell_type"].to_numpy()[ref_sub_idx],
            preds_ts[ts_sub_idx],
        ]),
        "ood_group": (["Reference"] * len(ref_sub_idx)) + obs_ts["ood_group"].iloc[ts_sub_idx].tolist(),
        "scaled_uncertainty": np.concatenate([
            np.zeros(len(ref_sub_idx), dtype=np.float32),
            scl_u_ts[ts_sub_idx],
        ]),
    })
    ad_umap = ad.AnnData(X=Z_joint, obs=obs_joint)
    sc.pp.neighbors(ad_umap, use_rep="X", n_neighbors=30, random_state=SEED)
    sc.tl.umap(ad_umap, min_dist=0.25, random_state=SEED)
    obs_joint["umap_1"] = ad_umap.obsm["X_umap"][:, 0]
    obs_joint["umap_2"] = ad_umap.obsm["X_umap"][:, 1]
    obs_joint.to_csv(OUT_DIR / "joint_reference_tabulasapiens_umap_coords.csv.gz", index=False, compression="gzip")

    pd.DataFrame(summaries).to_csv(OUT_DIR / "fig5_level1_and_external_mapping_summary.csv", index=False)
    (OUT_DIR / "FIG5_MAPPING_COMPLETE.txt").write_text("MAPPING_DONE\n", encoding="utf-8")
    log("Reference mapping complete.")


if __name__ == "__main__":
    main()

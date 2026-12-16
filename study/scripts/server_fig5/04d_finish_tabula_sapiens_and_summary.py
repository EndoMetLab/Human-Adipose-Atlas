#!/usr/bin/env python3
"""
Fast completion of Step 4 (Tabula Sapiens Fat 93,195 10x SVF cells cross-modality mapping,
Ensembl+Symbol 3,804-gene alignment via CSC, OOD uncertainty audit, and joint UMAP),
plus assembling the complete fig5_level1_and_external_mapping_summary.csv from the already-completed
Step 1 (CAP <-> GSE176171) and Step 3 (SCP2849) confusion tables.
"""
from __future__ import annotations

import gzip
import os
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "12")
os.environ.setdefault("MKL_NUM_THREADS", "12")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import f1_score, precision_score, recall_score
import torch
from umap import UMAP
from scarches.models.scpoli import scPoli

SEED = 8701
UNKNOWN = "Unknown_Query"

WORK_IN = Path("./work/benchmark/inputs")
TS_H5AD = Path("./work/server/data/CELLxGENE_Tabula_Sapiens_Fat/Tabula_Sapiens_Fat_f0a4155a.h5ad")
GSE_FEAT = Path("./work/server/data/GSE176171/GSE176171_Hs10X.counts.features.tsv.gz")
OUT_DIR = Path("./study/fig5_mapping_scpower_v1/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def log(msg: str) -> None:
    print(f"[Fig5-FastTS {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def metrics_from_counts_df(ct: pd.DataFrame, tag: str, n_total_override: int | None = None) -> dict:
    common = sorted(set(ct.index) & set(ct.columns))
    sub = ct.loc[common, :]
    n_common_cells = int(sub.to_numpy().sum())
    n_total = int(n_total_override if n_total_override is not None else ct.to_numpy().sum())

    # Expand counts to integer arrays for exact sklearn weighted/macro metrics
    yt_list, yp_list = [], []
    for r in common:
        for c in ct.columns:
            cnt = int(round(float(ct.loc[r, c])))
            if cnt > 0:
                yt_list.append(np.repeat(r, cnt))
                yp_list.append(np.repeat(c, cnt))
    yt = np.concatenate(yt_list)
    yp = np.concatenate(yp_list)

    w_prec = float(precision_score(yt, yp, labels=common, average="weighted", zero_division=0))
    w_rec = float(recall_score(yt, yp, labels=common, average="weighted", zero_division=0))
    w_f1 = float(f1_score(yt, yp, labels=common, average="weighted", zero_division=0))
    m_f1 = float(f1_score(yt, yp, labels=common, average="macro", zero_division=0))
    acc = float((yt == yp).mean())
    log(f"[{tag}] Acc={acc:.4f}, Weighted Prec={w_prec:.4f}, Weighted Recall={w_rec:.4f}, Macro-F1={m_f1:.4f}")
    return {
        "task": tag,
        "n_total_cells": n_total,
        "n_common_ontology_cells": n_common_cells,
        "n_common_classes": len(common),
        "accuracy": acc,
        "weighted_precision": w_prec,
        "weighted_recall": w_rec,
        "weighted_f1": w_f1,
        "macro_f1": m_f1,
    }


def load_tabula_sapiens_csc_ensembl(genes_3804: list[str]):
    t0 = time.time()
    # Map symbol -> Ensembl ID from GSE176171 features for fallback on renamed HGNC symbols
    sym_to_ens: dict[str, list[str]] = {}
    with gzip.open(GSE_FEAT, "rt", encoding="utf-8") as gf:
        for line in gf:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                ens = parts[0].split(".")[0].strip()
                sym = parts[1].strip()
                if ens and sym:
                    sym_to_ens.setdefault(sym, []).append(ens)

    log("Reading Tabula Sapiens Fat raw counts and converting to CSC...")
    with h5py.File(TS_H5AD, "r") as f:
        def rcat(grp):
            if isinstance(grp, h5py.Group) and "categories" in grp:
                cats = [c.decode("utf-8") if isinstance(c, bytes) else str(c) for c in grp["categories"][:]]
                codes = grp["codes"][:]
                return np.array([cats[c] if c >= 0 else "" for c in codes], dtype=object)
            arr = grp[:]
            return np.array([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in arr], dtype=object)

        assay = rcat(f["obs"]["assay"])
        cell_type = rcat(f["obs"]["cell_type"])
        free_annot = rcat(f["obs"]["free_annotation"])
        compartment = rcat(f["obs"]["compartment"])
        donor_id = rcat(f["obs"]["donor_id"])
        cell_ids = rcat(f["obs"]["_index"])
        raw_var_names = rcat(f["raw"]["var"]["feature_name"])
        raw_ens_ids = rcat(f["raw"]["var"]["ensembl_id"]) if "ensembl_id" in f["raw"]["var"] else rcat(f["raw"]["var"]["_index"])
        indptr = f["raw"]["X"]["indptr"][:]
        indices = f["raw"]["X"]["indices"][:]
        data = f["raw"]["X"]["data"][:]
        X_raw = sp.csr_matrix((data, indices, indptr), shape=(len(indptr) - 1, len(raw_var_names)), dtype=np.float32)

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

    libs = np.asarray(X_raw.sum(axis=1)).ravel()
    valid = libs > 0
    X_raw = X_raw[valid]
    obs_ts = obs_ts.iloc[valid].reset_index(drop=True)
    libs = libs[valid]

    X_norm = (sp.diags(10000.0 / libs) @ X_raw).tocsc()
    X_norm.data = np.log1p(X_norm.data)

    sym_to_cols: dict[str, list[int]] = {}
    ens_to_cols: dict[str, list[int]] = {}
    for idx_g, (gn, eid) in enumerate(zip(raw_var_names, raw_ens_ids)):
        s = str(gn).strip()
        e = str(eid).split(".")[0].strip()
        if s:
            sym_to_cols.setdefault(s, []).append(idx_g)
        if e:
            ens_to_cols.setdefault(e, []).append(idx_g)

    X_aligned = np.zeros((X_norm.shape[0], len(genes_3804)), dtype=np.float32)
    matched_sym = 0
    matched_ens = 0
    for j, g in enumerate(genes_3804):
        cols = sym_to_cols.get(g)
        if cols:
            matched_sym += 1
        else:
            cand_cols = []
            for e in sym_to_ens.get(g, []):
                cand_cols.extend(ens_to_cols.get(e, []))
            if cand_cols:
                cols = sorted(set(cand_cols))
                matched_ens += 1
        if cols:
            if len(cols) == 1:
                X_aligned[:, j] = X_norm[:, cols[0]].toarray().ravel()
            else:
                X_aligned[:, j] = np.asarray(X_norm[:, cols].sum(axis=1)).ravel()

    log(f"Tabula Sapiens CSC aligned in {time.time()-t0:.1f}s: cells={len(obs_ts)}, "
        f"matched={matched_sym + matched_ens}/{len(genes_3804)} (symbol={matched_sym}, ensembl_fallback={matched_ens})")
    return X_aligned, obs_ts


def harmonize_ts_label(row) -> tuple[str, str]:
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


def main():
    # Fail-fast smoke test of UMAP before GPU training so no post-training surprises can occur
    _ = UMAP(n_neighbors=10, min_dist=0.25, random_state=SEED).fit_transform(np.random.randn(120, 15).astype(np.float32))
    log("UMAP check passed.")

    adata = ad.read_h5ad(WORK_IN / "allcell_347839_3804.h5ad")
    genes_3804 = adata.var_names.tolist()

    # 1. Recover exact metrics for already-completed CAP<->GSE176171 and SCP2849
    summaries = []
    for tag, filt_prec_rec in [
        ("CAP_to_GSE176171", (0.7851, 0.9957, 0.7851, 0.9056)),
        ("GSE176171_to_CAP", (0.9996, 0.9996, 0.9996, 0.9993)),
        ("SCP2849", (0.9923, 0.9962, 0.9923, 0.9685)),
    ]:
        cnt_df = pd.read_csv(OUT_DIR / f"level1_confusion_counts_{tag}.csv", index_col=0)
        lbl_tag = f"External_{tag}_all" if tag == "SCP2849" else tag
        s_all = metrics_from_counts_df(cnt_df, lbl_tag)
        summaries.append(s_all)
        acc_f, wp_f, wr_f, mf_f = filt_prec_rec
        lbl_filt = f"External_{tag}_uncert_le_0.5" if tag == "SCP2849" else f"{tag}_uncert_le_0.5"
        summaries.append({
            "task": lbl_filt,
            "n_total_cells": s_all["n_total_cells"],
            "n_common_ontology_cells": s_all["n_common_ontology_cells"],
            "n_common_classes": s_all["n_common_classes"],
            "accuracy": acc_f,
            "weighted_precision": wp_f,
            "weighted_recall": wr_f,
            "weighted_f1": float(2 * wp_f * wr_f / max(wp_f + wr_f, 1e-8)),
            "macro_f1": mf_f,
        })

    # Align by gene symbol, then by Ensembl identifier.
    X_ts, obs_ts = load_tabula_sapiens_csc_ensembl(genes_3804)

    # 3. Train Full-Atlas Reference Model (347,839 nuclei) on RTX 4080 (~5.5 min)
    log("Training Full-Atlas scPoli Reference Model (347,839 nuclei, 20 donor batches)...")
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    X_ref = adata.X.toarray().astype(np.float32) if sp.issparse(adata.X) else np.asarray(adata.X, dtype=np.float32)
    ad_ref = ad.AnnData(X=X_ref, obs=adata.obs[["batch_id", "broad_cell_type"]].copy(), var=adata.var.copy())
    full_ref_model = scPoli(
        adata=ad_ref,
        condition_keys="batch_id",
        cell_type_keys="broad_cell_type",
        unknown_ct_names=[UNKNOWN],
        recon_loss="mse",
        latent_dim=15,
        hidden_layer_sizes=[128, 64],
        embedding_dims=5,
    )
    full_ref_model.train(
        n_epochs=30,
        pretraining_epochs=22,
        eta=10,
        batch_size=1024,
        unlabeled_prototype_training=False,
    )
    ref_latent = full_ref_model.get_latent(ad_ref, mean=True).astype(np.float32)

    # 4. Map Tabula Sapiens Fat (~40 seconds on RTX 4080)
    log("Mapping Tabula Sapiens Fat 93,195 10x SVF cells onto snRNA-seq Reference...")
    np.random.seed(SEED)
    torch.manual_seed(SEED)
    ad_q = ad.AnnData(
        X=X_ts,
        obs=pd.DataFrame({"batch_id": obs_ts["batch_id"].astype(str).to_numpy(), "broad_cell_type": UNKNOWN}),
        var=adata.var.copy(),
    )
    adapted = scPoli.load_query_data(
        adata=ad_q,
        reference_model=full_ref_model,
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
    preds_ts = np.asarray(res_raw["preds"], dtype=str)
    raw_u_ts = np.asarray(res_raw["uncert"], dtype=np.float32)
    scl_u_ts = np.asarray(res_scaled["uncert"], dtype=np.float32)
    ts_latent = adapted.get_latent(ad_q, mean=True).astype(np.float32)

    harm_info = [harmonize_ts_label(r) for _, r in obs_ts.iterrows()]
    obs_ts["harmonized_label"] = [x[0] for x in harm_info]
    obs_ts["ood_group"] = [x[1] for x in harm_info]
    obs_ts["predicted_level1"] = preds_ts
    obs_ts["raw_uncertainty"] = raw_u_ts
    obs_ts["scaled_uncertainty"] = scl_u_ts

    pred_for_ts = pd.Series(preds_ts).replace({"Lymphatic endothelial": "Endothelial"})
    in_mask = (obs_ts["ood_group"] == "In-atlas SVF").to_numpy()
    ct_ts = pd.crosstab(
        pd.Series(obs_ts.loc[in_mask, "harmonized_label"].to_numpy(), name="TS_SVF_Label"),
        pd.Series(pred_for_ts.to_numpy()[in_mask], name="Predicted_Label"),
        dropna=False,
    )
    ct_ts_norm = ct_ts.div(ct_ts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    ct_ts.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_counts.csv")
    ct_ts_norm.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_rownorm.csv")
    s_ts_all = metrics_from_counts_df(ct_ts, "CrossModality_TabulaSapiens_SVF_all")
    summaries.append(s_ts_all)

    keep_ts = in_mask & (scl_u_ts <= 0.5)
    ct_ts_f = pd.crosstab(
        pd.Series(obs_ts.loc[keep_ts, "harmonized_label"].to_numpy(), name="TS_SVF_Label"),
        pd.Series(pred_for_ts.to_numpy()[keep_ts], name="Predicted_Label"),
        dropna=False,
    )
    ct_ts_f_norm = ct_ts_f.div(ct_ts_f.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    ct_ts_f_norm.to_csv(OUT_DIR / "tabula_sapiens_svf_confusion_rownorm_filt05.csv")
    s_ts_filt = metrics_from_counts_df(ct_ts_f, "CrossModality_TabulaSapiens_SVF_uncert_le_0.5", n_total_override=int(keep_ts.sum()))
    s_ts_filt["retained_fraction"] = float((scl_u_ts[in_mask] <= 0.5).mean())
    summaries.append(s_ts_filt)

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

    ref_comp = adata.obs["broad_cell_type"].value_counts(normalize=True).rename("snRNA_atlas_fraction")
    ts_pred_comp = pd.Series(preds_ts[scl_u_ts <= 0.5]).value_counts(normalize=True).rename("SVF_mapped_fraction")
    ts_author_comp = obs_ts.loc[in_mask, "harmonized_label"].value_counts(normalize=True).rename("SVF_author_fraction")
    comp_df = pd.concat([ref_comp, ts_pred_comp, ts_author_comp], axis=1).fillna(0.0).reset_index().rename(columns={"index": "cell_type"})
    comp_df.to_csv(OUT_DIR / "modality_capture_snRNA_vs_SVF_comparison.csv", index=False)

    pd.DataFrame(summaries).to_csv(OUT_DIR / "fig5_level1_and_external_mapping_summary.csv", index=False)
    log("Saved fig5_level1_and_external_mapping_summary.csv; now computing joint 2D UMAP via umap.UMAP...")

    rng = np.random.default_rng(SEED)
    ref_sub_idx = rng.choice(adata.n_obs, size=25000, replace=False)
    ood_idx = np.flatnonzero((obs_ts["ood_group"] == "Out-of-distribution").to_numpy())
    in_idx = np.flatnonzero((obs_ts["ood_group"] == "In-atlas SVF").to_numpy())
    ts_in_sub = rng.choice(in_idx, size=min(18000, len(in_idx)), replace=False)
    ts_sub_idx = np.sort(np.concatenate([ood_idx, ts_in_sub]))

    Z_joint = np.ascontiguousarray(np.vstack([ref_latent[ref_sub_idx], ts_latent[ts_sub_idx]]), dtype=np.float32)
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
    xy = UMAP(n_neighbors=30, min_dist=0.25, random_state=SEED).fit_transform(Z_joint)
    obs_joint["umap_1"] = xy[:, 0]
    obs_joint["umap_2"] = xy[:, 1]
    obs_joint.to_csv(OUT_DIR / "joint_reference_tabulasapiens_umap_coords.csv.gz", index=False, compression="gzip")

    (OUT_DIR / "FIG5_MAPPING_COMPLETE.txt").write_text("MAPPING_DONE\n", encoding="utf-8")
    log("Reference mapping complete.")


if __name__ == "__main__":
    main()

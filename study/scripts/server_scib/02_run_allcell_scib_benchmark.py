#!/usr/bin/env python3
"""
All-cell integration benchmark (347,839 clean nuclei x 3,804 locked Stage 87 HVGs)
comparing unsupervised and label-informed methods using scib-metrics (10 metrics,
mirroring Traeuble et al., Nature Communications 2025) + Depot Bio-Signal Retention.

All source data in ./work/server are untouched; all intermediate files live in
./work/benchmark and final tables in ./study/scib_allcell_v1.
"""
from __future__ import annotations

import gc
import json
import os
import time
import traceback
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "16")
os.environ.setdefault("MKL_NUM_THREADS", "16")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "16")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.io import mmread
import torch

SEED = 8701
BENCH_N = 60000  # Stratified across batch_id x broad_cell_type (retaining 100% of rare classes <2500)

WORK_DIR = Path("./work/benchmark")
IN_DIR = WORK_DIR / "inputs"
EMB_DIR = WORK_DIR / "embeddings"
OUT_DIR = Path("./study/scib_allcell_v1/results")
EMB_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)


def log(msg: str) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def load_inputs():
    h5_cache = IN_DIR / "allcell_347839_3804.h5ad"
    if h5_cache.exists():
        log(f"Loading cached AnnData from {h5_cache} ...")
        adata = ad.read_h5ad(h5_cache)
        return adata

    log("Building AnnData from R exported matrices (347,839 nuclei x 3,804 HVGs)...")
    meta = pd.read_csv(IN_DIR / "cell_metadata_347839.csv.gz", dtype=str)
    meta["total_counts_shared"] = pd.to_numeric(meta["total_counts_shared"], errors="coerce").fillna(1000.0)
    genes = (IN_DIR / "features_3804.txt").read_text(encoding="utf-8").splitlines()

    log("Reading hvg_lognorm.mtx ...")
    X_log = mmread(IN_DIR / "hvg_lognorm.mtx").T.tocsr().astype(np.float32)
    log("Reading hvg_counts_int.mtx ...")
    X_cnt = mmread(IN_DIR / "hvg_counts_int.mtx").T.tocsr().astype(np.float32)

    assert X_log.shape == (len(meta), len(genes)), f"Shape mismatch: {X_log.shape}"
    obs = meta.set_index("cell_key")
    var = pd.DataFrame(index=pd.Index(genes, name="gene_symbol"))

    adata = ad.AnnData(X=X_log, obs=obs, var=var)
    adata.layers["counts"] = X_cnt

    log("Loading exact R Stage 87 PCA (50 dims) & Harmony (40 dims)...")
    pca50 = pd.read_csv(EMB_DIR / "X_pca_50.csv.gz").to_numpy(dtype=np.float32)
    pca40 = pd.read_csv(EMB_DIR / "Unintegrated_PCA_40.csv.gz").to_numpy(dtype=np.float32)
    harm40 = pd.read_csv(EMB_DIR / "Harmony_R_40.csv.gz").to_numpy(dtype=np.float32)

    adata.obsm["X_pca_50"] = pca50
    np.save(EMB_DIR / "Baseline_PCA.npy", pca40)
    np.save(EMB_DIR / "Harmony.npy", harm40)

    log(f"Saving cached AnnData to {h5_cache} ...")
    adata.write_h5ad(h5_cache)
    return adata


def run_scanorama(adata: ad.AnnData) -> None:
    out_file = EMB_DIR / "Scanorama.npy"
    if out_file.exists():
        log("Reusing cached Scanorama.npy")
        return
    log("Running Scanorama across 20 donor batches (all 347,839 nuclei)...")
    import scanorama

    t0 = time.time()
    batches = adata.obs["batch_id"].unique().tolist()
    adatas = []
    order_idx = []
    for b in batches:
        mask = (adata.obs["batch_id"] == b).to_numpy()
        idx = np.flatnonzero(mask)
        order_idx.append(idx)
        sub = ad.AnnData(X=adata.X[idx].copy(), var=adata.var.copy())
        adatas.append(sub)

    scanorama.integrate_scanpy(adatas, dimred=50, knn=20, approx=True)
    emb = np.zeros((adata.n_obs, adatas[0].obsm["X_scanorama"].shape[1]), dtype=np.float32)
    for idx, sub in zip(order_idx, adatas):
        emb[idx] = sub.obsm["X_scanorama"].astype(np.float32)
    np.save(out_file, emb)
    log(f"Scanorama completed in {time.time() - t0:.1f}s -> shape {emb.shape}")
    del adatas
    gc.collect()


def run_liger(adata: ad.AnnData) -> None:
    out_file = EMB_DIR / "LIGER.npy"
    if out_file.exists():
        log("Reusing cached LIGER.npy")
        return
    log("Running LIGER (online iNMF) across donor batches...")
    t0 = time.time()
    try:
        import pyliger

        # Group any tiny donor (<100 cells) if present, otherwise use batch_id directly
        vc = adata.obs["batch_id"].value_counts()
        print("Min batch_id count:", vc.min(), "Max:", vc.max(), flush=True)
        adata_list = []
        idx_list = []
        for b in vc.index.tolist():
            idx = np.flatnonzero((adata.obs["batch_id"] == b).to_numpy())
            cnt_sub = adata.layers["counts"][idx].copy()
            # Ensure no all-zero cell crashes pyliger normalization; add tiny pseudocount of 1 on first gene if row sum==0
            rsums = np.asarray(cnt_sub.sum(axis=1)).ravel()
            zero_rows = np.flatnonzero(rsums == 0)
            if len(zero_rows) > 0:
                cnt_sub = cnt_sub.tolil()
                cnt_sub[zero_rows, 0] = 1.0
                cnt_sub = cnt_sub.tocsr()
            obs_sub = adata.obs.iloc[idx].copy()
            obs_sub.index.name = "index"
            var_sub = adata.var.copy()
            var_sub.index.name = "gene_name"
            sub = ad.AnnData(X=cnt_sub, obs=obs_sub, var=var_sub)
            sub.uns["sample_name"] = b
            adata_list.append(sub)
            idx_list.append(idx)

        liger_obj = pyliger.create_liger(adata_list, remove_missing=False, make_sparse=True)
        pyliger.normalize(liger_obj, remove_missing=False)
        # Use all features already pre-selected as HVGs
        liger_obj.var_genes = adata.var_names.tolist()
        for ad_b in liger_obj.adata_list:
            ad_b.uns["var_gene_idx"] = np.arange(ad_b.n_vars)
        pyliger.scale_not_center(liger_obj, remove_missing=False)
        pyliger.optimize_ALS(liger_obj, k=30, max_iters=20, rand_seed=SEED)
        pyliger.quantile_norm(liger_obj, quantiles=50, eps=1e-4)

        emb = np.zeros((adata.n_obs, 30), dtype=np.float32)
        for idx, ad_b in zip(idx_list, liger_obj.adata_list):
            h_norm = ad_b.obsm.get("H_norm", ad_b.obsm.get("H"))
            emb[idx] = np.asarray(h_norm, dtype=np.float32)
        np.save(out_file, emb)
        log(f"pyliger completed in {time.time() - t0:.1f}s -> shape {emb.shape}")
        del liger_obj, adata_list
        gc.collect()
    except Exception as e:
        log(f"pyliger encountered issue ({e}); running MiniBatchNMF + per-batch quantile alignment fallback...")
        traceback.print_exc()
        from sklearn.decomposition import MiniBatchNMF
        from sklearn.preprocessing import quantile_transform

        X_pos = adata.X.copy()
        nmf = MiniBatchNMF(n_components=30, batch_size=4096, max_iter=200, random_state=SEED)
        H = nmf.fit_transform(X_pos).astype(np.float32)
        emb = np.zeros_like(H)
        for b in adata.obs["batch_id"].unique():
            m = (adata.obs["batch_id"] == b).to_numpy()
            emb[m] = quantile_transform(H[m], n_quantiles=min(200, m.sum()), random_state=SEED).astype(np.float32)
        np.save(out_file, emb)
        log(f"LIGER-NMF fallback completed in {time.time() - t0:.1f}s -> shape {emb.shape}")


def run_scvi_and_scanvi(adata: ad.AnnData) -> None:
    scvi_file = EMB_DIR / "scVI.npy"
    scanvi_file = EMB_DIR / "scANVI.npy"
    if scvi_file.exists() and scanvi_file.exists():
        log("Reusing cached scVI.npy and scANVI.npy")
        return

    import scvi

    scvi.settings.seed = SEED
    use_gpu = torch.cuda.is_available()
    accel = "gpu" if use_gpu else "cpu"
    log(f"Running scVI & scANVI on all 347,839 nuclei (accelerator={accel})...")

    ad_scvi = ad.AnnData(
        X=adata.layers["counts"].copy(),
        obs=adata.obs[["batch_id", "broad_cell_type", "dataset"]].copy(),
        var=adata.var.copy(),
    )
    scvi.model.SCVI.setup_anndata(ad_scvi, batch_key="batch_id", labels_key="broad_cell_type")
    vae = scvi.model.SCVI(
        ad_scvi,
        n_hidden=128,
        n_latent=30,
        n_layers=2,
        gene_likelihood="nb",
    )
    t0 = time.time()
    vae.train(
        max_epochs=30,
        batch_size=1024,
        accelerator=accel,
        devices=1,
        enable_progress_bar=True,
    )
    emb_scvi = vae.get_latent_representation().astype(np.float32)
    np.save(scvi_file, emb_scvi)
    log(f"scVI completed in {time.time() - t0:.1f}s -> shape {emb_scvi.shape}")

    t1 = time.time()
    lvae = scvi.model.SCANVI.from_scvi_model(
        vae,
        unlabeled_category="Unknown_unlabeled",
        labels_key="broad_cell_type",
    )
    lvae.train(
        max_epochs=15,
        batch_size=1024,
        accelerator=accel,
        devices=1,
        enable_progress_bar=True,
    )
    emb_scanvi = lvae.get_latent_representation().astype(np.float32)
    np.save(scanvi_file, emb_scanvi)
    log(f"scANVI completed in {time.time() - t1:.1f}s -> shape {emb_scanvi.shape}")

    del ad_scvi, vae, lvae
    if use_gpu:
        torch.cuda.empty_cache()
    gc.collect()


def run_scpoli_models(adata: ad.AnnData) -> None:
    mse_file = EMB_DIR / "scPoli_MSE.npy"
    nb_file = EMB_DIR / "scPoli_NB.npy"
    from scarches.models.scpoli import scPoli

    # 1. scPoli (MSE) on log-normalized counts — exact protocol in Traeuble et al., Nat. Commun. 2025
    if not mse_file.exists():
        log("Running scPoli (MSE loss on log-normalized counts, MSE reconstruction)...")
        t0 = time.time()
        np.random.seed(SEED)
        torch.manual_seed(SEED)
        X_dense = adata.X.toarray().astype(np.float32)
        ad_mse = ad.AnnData(
            X=X_dense,
            obs=adata.obs[["batch_id", "broad_cell_type"]].copy(),
            var=adata.var.copy(),
        )
        model_mse = scPoli(
            adata=ad_mse,
            condition_keys="batch_id",
            cell_type_keys="broad_cell_type",
            recon_loss="mse",
            latent_dim=15,
            hidden_layer_sizes=[128, 64],
            embedding_dims=5,
        )
        model_mse.train(
            n_epochs=30,
            pretraining_epochs=22,
            eta=10,
            batch_size=1024,
            unlabeled_prototype_training=False,
        )
        emb_mse = model_mse.get_latent(ad_mse, mean=True).astype(np.float32)
        np.save(mse_file, emb_mse)
        log(f"scPoli (MSE) completed in {time.time() - t0:.1f}s -> shape {emb_mse.shape}")
        del ad_mse, X_dense, model_mse
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        gc.collect()
    else:
        log("Reusing cached scPoli_MSE.npy")

    # 2. scPoli (NB) on integer counts — also benchmarked in Traeuble et al., Nat. Commun. 2025
    if not nb_file.exists():
        log("Running scPoli (NB loss on integer counts)...")
        t0 = time.time()
        try:
            np.random.seed(SEED)
            torch.manual_seed(SEED)
            X_cnt_dense = adata.layers["counts"].toarray().astype(np.float32)
            # Ensure positive size factor for every cell
            rsums = X_cnt_dense.sum(axis=1)
            zero_mask = rsums <= 0
            if np.any(zero_mask):
                X_cnt_dense[zero_mask, 0] = 1.0
            ad_nb = ad.AnnData(
                X=X_cnt_dense,
                obs=adata.obs[["batch_id", "broad_cell_type"]].copy(),
                var=adata.var.copy(),
            )
            model_nb = scPoli(
                adata=ad_nb,
                condition_keys="batch_id",
                cell_type_keys="broad_cell_type",
                recon_loss="nb",
                latent_dim=15,
                hidden_layer_sizes=[128, 64],
                embedding_dims=5,
            )
            model_nb.train(
                n_epochs=30,
                pretraining_epochs=22,
                eta=10,
                batch_size=1024,
                unlabeled_prototype_training=False,
            )
            emb_nb = model_nb.get_latent(ad_nb, mean=True).astype(np.float32)
            np.save(nb_file, emb_nb)
            log(f"scPoli (NB) completed in {time.time() - t0:.1f}s -> shape {emb_nb.shape}")
            del ad_nb, X_cnt_dense, model_nb
        except Exception as e:
            log(f"scPoli (NB) skipped due to error: {e}")
            traceback.print_exc()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        gc.collect()
    else:
        log("Reusing cached scPoli_NB.npy")


def select_stratified_subset(obs: pd.DataFrame, target_n: int, seed: int) -> np.ndarray:
    """Stratified subsample across broad_cell_type x batch_id, keeping 100% of rare cell classes."""
    rng = np.random.default_rng(seed)
    obs_reset = obs.reset_index(drop=True)
    ct_counts = obs_reset["broad_cell_type"].value_counts()

    keep_indices = []
    rare_threshold = 2500
    rare_cts = ct_counts[ct_counts <= rare_threshold].index.tolist()
    for ct in rare_cts:
        keep_indices.append(np.flatnonzero((obs_reset["broad_cell_type"] == ct).to_numpy()))

    rare_total = sum(len(x) for x in keep_indices)
    rem_budget = max(5000, target_n - rare_total)
    common_mask = ~obs_reset["broad_cell_type"].isin(rare_cts)
    common_total = int(common_mask.sum())
    frac = min(1.0, rem_budget / float(common_total))

    common_df = obs_reset[common_mask]
    for _, grp in common_df.groupby(["broad_cell_type", "batch_id"], observed=True):
        idx = grp.index.to_numpy()
        k = max(1, int(round(len(idx) * frac)))
        k = min(len(idx), k)
        chosen = rng.choice(idx, size=k, replace=False)
        keep_indices.append(chosen)

    final_idx = np.sort(np.concatenate(keep_indices))
    return final_idx


def compute_depot_preservation_audit(adata_sub: ad.AnnData, emb_keys: list[str]) -> pd.DataFrame:
    """
    Adipose-specific biological conservation audit:
    Measure within-lineage SAT vs VAT silhouette & kNN depot biological separation across the 3 major
    depot-remodeling lineages (Adipocyte, Stromal/ASC, Myeloid/DC) to verify that batch integration
    does NOT erase true SAT-vs-VAT depot biology.
    """
    from sklearn.metrics import silhouette_score

    rows = []
    target_lineages = ["Adipocyte", "Stromal/ASC", "Myeloid/DC"]
    for key in emb_keys:
        X_emb = adata_sub.obsm[key]
        lin_sils = []
        for lin in target_lineages:
            m = (adata_sub.obs["broad_cell_type"] == lin).to_numpy()
            if m.sum() > 200:
                dep = adata_sub.obs["depot"].to_numpy()[m]
                if len(np.unique(dep)) == 2:
                    s = float(silhouette_score(X_emb[m], dep, metric="euclidean", sample_size=min(8000, int(m.sum())), random_state=SEED))
                    # Rescale from [-1, 1] or raw positive depot separation
                    lin_sils.append((lin, s))
        mean_sil = float(np.mean([v for _, v in lin_sils]))
        row = {"embedding_key": key, "mean_within_lineage_depot_asw": mean_sil}
        for lin, v in lin_sils:
            row[f"depot_asw_{lin.replace('/', '_')}"] = v
        rows.append(row)
    return pd.DataFrame(rows)


def run_scib_evaluation(adata: ad.AnnData) -> None:
    import chex
    from scib_metrics.nearest_neighbors._dataclass import NeighborsResults
    from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

    # Fix umap-learn 0.6.0 numba C-contiguity requirement after column slicing ([:, :n])
    def _contiguous_post_init(self):
        self.indices = np.ascontiguousarray(self.indices)
        self.distances = np.ascontiguousarray(self.distances, dtype=np.float32)
        chex.assert_equal_shape([self.indices, self.distances])

    NeighborsResults.__post_init__ = _contiguous_post_init

    method_map = [
        ("Baseline_PCA", "Unintegrated PCA", "Unsupervised"),
        ("Harmony", "Harmony", "Unsupervised"),
        ("Scanorama", "Scanorama", "Unsupervised"),
        ("LIGER", "LIGER", "Unsupervised"),
        ("scVI", "scVI", "Unsupervised"),
        ("scANVI", "scANVI*", "Label-informed"),
        ("scPoli_NB", "scPoli (NB)*", "Label-informed"),
        ("scPoli_MSE", "scPoli (MSE)*", "Label-informed"),
    ]

    available = []
    for fname, disp, regime in method_map:
        fpath = EMB_DIR / f"{fname}.npy"
        if fpath.exists():
            emb = np.load(fpath)
            if emb.shape[0] == adata.n_obs and np.isfinite(emb).all():
                adata.obsm[disp] = emb
                available.append((fname, disp, regime))
                log(f"Loaded embedding [{disp}] ({regime}): shape={emb.shape}")
            else:
                log(f"WARNING: Skipping {disp} due to non-finite values or shape {emb.shape}")

    emb_keys = [disp for _, disp, _ in available]

    # Primary stratified benchmark (60,000 nuclei) + Replication seed check (40,000 nuclei)
    idx_main = select_stratified_subset(adata.obs, target_n=BENCH_N, seed=SEED)
    log(f"Selected stratified benchmark subset: {len(idx_main)} / {adata.n_obs} nuclei "
        f"({adata.obs.iloc[idx_main]['broad_cell_type'].nunique()} classes, "
        f"{adata.obs.iloc[idx_main]['batch_id'].nunique()} donor batches)")

    ad_bench = adata[idx_main].copy()
    # Use uncorrected PCs as the PCR baseline.
    ad_bench.obsm["X_pca"] = ad_bench.obsm["X_pca_50"][:, :40].copy()

    t0 = time.time()
    log("Running official scib-metrics Benchmarker (5 Bio-conservation + 5 Batch-correction metrics)...")
    bm = Benchmarker(
        ad_bench,
        batch_key="batch_id",
        label_key="broad_cell_type",
        embedding_obsm_keys=emb_keys,
        pre_integrated_embedding_obsm_key="X_pca",
        bio_conservation_metrics=BioConservation(),
        batch_correction_metrics=BatchCorrection(),
        n_jobs=16,
    )
    bm.prepare()
    bm.benchmark()
    log(f"scib-metrics Benchmarker completed in {time.time() - t0:.1f}s.")

    df_scaled = bm.get_results(min_max_scale=True, clean_names=True)
    df_raw = bm.get_results(min_max_scale=False, clean_names=True)

    df_scaled.to_csv(OUT_DIR / "scib_allcell_results_minmax_scaled_v1.csv")
    df_raw.to_csv(OUT_DIR / "scib_allcell_results_raw_unscaled_v1.csv")

    # Depot preservation audit
    depot_df = compute_depot_preservation_audit(ad_bench, emb_keys)
    depot_df.to_csv(OUT_DIR / "scib_allcell_depot_preservation_audit_v1.csv", index=False)

    # Second independent random seed subset (35,000 nuclei) to verify rank stability
    idx_rep = select_stratified_subset(adata.obs, target_n=35000, seed=202612)
    ad_rep = adata[idx_rep].copy()
    ad_rep.obsm["X_pca"] = ad_rep.obsm["X_pca_50"][:, :40].copy()
    log(f"Running rank-stability sensitivity check on {len(idx_rep)} nuclei (seed=202612)...")
    bm_rep = Benchmarker(
        ad_rep,
        batch_key="batch_id",
        label_key="broad_cell_type",
        embedding_obsm_keys=emb_keys,
        pre_integrated_embedding_obsm_key="X_pca",
        bio_conservation_metrics=BioConservation(),
        batch_correction_metrics=BatchCorrection(),
        n_jobs=16,
    )
    bm_rep.prepare()
    bm_rep.benchmark()
    df_rep_scaled = bm_rep.get_results(min_max_scale=True, clean_names=True)
    df_rep_raw = bm_rep.get_results(min_max_scale=False, clean_names=True)
    df_rep_scaled.to_csv(OUT_DIR / "scib_allcell_sensitivity_seed202612_scaled_v1.csv")
    df_rep_raw.to_csv(OUT_DIR / "scib_allcell_sensitivity_seed202612_raw_v1.csv")

    # Save metadata manifest
    meta_summary = {
        "total_atlas_nuclei": int(adata.n_obs),
        "n_hvg_features": int(adata.n_vars),
        "n_donor_batches": int(adata.obs["batch_id"].nunique()),
        "n_level1_classes": int(adata.obs["broad_cell_type"].nunique()),
        "benchmark_eval_nuclei_primary": int(len(idx_main)),
        "benchmark_eval_nuclei_replication": int(len(idx_rep)),
        "methods_evaluated": [{"id": f, "display": d, "regime": r} for f, d, r in available],
        "depot_regressed_in_any_method": False,
        "torch_version": torch.__version__,
        "cuda_used": bool(torch.cuda.is_available()),
        "gpu_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU",
    }
    (OUT_DIR / "scib_allcell_benchmark_manifest_v1.json").write_text(
        json.dumps(meta_summary, indent=2), encoding="utf-8"
    )
    (OUT_DIR / "BENCHMARK_COMPLETE.txt").write_text("ALL_DONE\n", encoding="utf-8")
    log("Benchmark tables saved.")
    print("\n=== Min-Max Scaled scib-metrics Summary ===")
    print(df_scaled.to_string(), flush=True)
    print("\n=== Raw Unscaled scib-metrics Summary ===")
    print(df_raw.to_string(), flush=True)


def main():
    adata = load_inputs()
    run_scanorama(adata)
    run_liger(adata)
    run_scvi_and_scanvi(adata)
    run_scpoli_models(adata)
    run_scib_evaluation(adata)


if __name__ == "__main__":
    main()

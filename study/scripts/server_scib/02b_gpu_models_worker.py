#!/usr/bin/env python3
"""
Parallel GPU worker: trains scVI, scANVI, scPoli (MSE), and scPoli (NB) on RTX 4080
while CPU finishes Scanorama & LIGER, writing via atomic .tmp.npy -> .npy rename so
the main benchmark process seamlessly reuses completed GPU embeddings.
"""
import gc
import os
import time
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import torch

SEED = 8701
WORK_DIR = Path("./work/benchmark")
IN_DIR = WORK_DIR / "inputs"
EMB_DIR = WORK_DIR / "embeddings"


def log(msg: str) -> None:
    print(f"[GPU-Worker {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def save_atomic(arr: np.ndarray, target: Path) -> None:
    tmp = target.with_name(target.stem + "_atomic_tmp.npy")
    np.save(tmp, arr)
    os.replace(tmp, target)
    log(f"Atomically saved {target.name} shape={arr.shape}")


def main():
    adata = ad.read_h5ad(IN_DIR / "allcell_347839_3804.h5ad")
    log(f"Loaded AnnData {adata.shape}, GPU={torch.cuda.is_available()} ({torch.cuda.get_device_name(0) if torch.cuda.is_available() else 'CPU'})")

    scvi_file = EMB_DIR / "scVI.npy"
    scanvi_file = EMB_DIR / "scANVI.npy"
    if not (scvi_file.exists() and scanvi_file.exists()):
        import scvi

        scvi.settings.seed = SEED
        ad_scvi = ad.AnnData(
            X=adata.layers["counts"].copy(),
            obs=adata.obs[["batch_id", "broad_cell_type"]].copy(),
            var=adata.var.copy(),
        )
        scvi.model.SCVI.setup_anndata(ad_scvi, batch_key="batch_id", labels_key="broad_cell_type")
        vae = scvi.model.SCVI(ad_scvi, n_hidden=128, n_latent=30, n_layers=2, gene_likelihood="nb")
        t0 = time.time()
        vae.train(max_epochs=30, batch_size=1024, accelerator="gpu", devices=1, enable_progress_bar=False)
        emb_scvi = vae.get_latent_representation().astype(np.float32)
        save_atomic(emb_scvi, scvi_file)
        log(f"scVI done in {time.time() - t0:.1f}s")

        t1 = time.time()
        lvae = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown_unlabeled", labels_key="broad_cell_type")
        lvae.train(max_epochs=15, batch_size=1024, accelerator="gpu", devices=1, enable_progress_bar=False)
        emb_scanvi = lvae.get_latent_representation().astype(np.float32)
        save_atomic(emb_scanvi, scanvi_file)
        log(f"scANVI done in {time.time() - t1:.1f}s")
        del ad_scvi, vae, lvae
        torch.cuda.empty_cache()
        gc.collect()

    from scarches.models.scpoli import scPoli

    mse_file = EMB_DIR / "scPoli_MSE.npy"
    if not mse_file.exists():
        log("Training scPoli (MSE)...")
        t0 = time.time()
        np.random.seed(SEED)
        torch.manual_seed(SEED)
        X_dense = adata.X.toarray().astype(np.float32)
        ad_mse = ad.AnnData(X=X_dense, obs=adata.obs[["batch_id", "broad_cell_type"]].copy(), var=adata.var.copy())
        model_mse = scPoli(
            adata=ad_mse, condition_keys="batch_id", cell_type_keys="broad_cell_type",
            recon_loss="mse", latent_dim=15, hidden_layer_sizes=[128, 64], embedding_dims=5,
        )
        model_mse.train(n_epochs=30, pretraining_epochs=22, eta=10, batch_size=1024, unlabeled_prototype_training=False)
        emb_mse = model_mse.get_latent(ad_mse, mean=True).astype(np.float32)
        save_atomic(emb_mse, mse_file)
        log(f"scPoli (MSE) done in {time.time() - t0:.1f}s")
        del ad_mse, X_dense, model_mse
        torch.cuda.empty_cache()
        gc.collect()

    nb_file = EMB_DIR / "scPoli_NB.npy"
    if not nb_file.exists():
        log("Training scPoli (NB)...")
        t0 = time.time()
        try:
            np.random.seed(SEED)
            torch.manual_seed(SEED)
            X_cnt = adata.layers["counts"].toarray().astype(np.float32)
            rsums = X_cnt.sum(axis=1)
            if np.any(rsums <= 0):
                X_cnt[rsums <= 0, 0] = 1.0
            ad_nb = ad.AnnData(X=X_cnt, obs=adata.obs[["batch_id", "broad_cell_type"]].copy(), var=adata.var.copy())
            model_nb = scPoli(
                adata=ad_nb, condition_keys="batch_id", cell_type_keys="broad_cell_type",
                recon_loss="nb", latent_dim=15, hidden_layer_sizes=[128, 64], embedding_dims=5,
            )
            model_nb.train(n_epochs=30, pretraining_epochs=22, eta=10, batch_size=1024, unlabeled_prototype_training=False)
            emb_nb = model_nb.get_latent(ad_nb, mean=True).astype(np.float32)
            save_atomic(emb_nb, nb_file)
            log(f"scPoli (NB) done in {time.time() - t0:.1f}s")
            del ad_nb, X_cnt, model_nb
        except Exception as e:
            log(f"scPoli (NB) error: {e}")
            traceback.print_exc()
        torch.cuda.empty_cache()
        gc.collect()

    log("GPU model fits complete.")


if __name__ == "__main__":
    main()

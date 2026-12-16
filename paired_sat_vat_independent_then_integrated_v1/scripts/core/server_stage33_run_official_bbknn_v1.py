#!/usr/bin/env python3
"""Run official BBKNN on the shared PCA exported by Stage 33 R preparation."""

from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import bbknn
import numpy as np
import pandas as pd
import scanpy as sc


ROOT = Path(os.environ.get("SCRNA_ROOT", "./work/server"))
LINEAGE = os.environ.get("LINEAGE", "Adipocyte")
VALID = {"Adipocyte", "Stromal_ASC", "Myeloid_DC"}
if LINEAGE not in VALID:
    raise ValueError(f"LINEAGE must be one of {sorted(VALID)}")

SEED = 3333
NEIGHBORS_WITHIN_BATCH = 3
TRIM = 100
OUT_DIR = (
    ROOT / "results" / "stage33_harmony_bbknn_integration_validation_v1" / LINEAGE
)
INPUT = OUT_DIR / "stage33_pca_metadata_for_bbknn_v1.csv.gz"
LOG = OUT_DIR / f"stage33_{LINEAGE}_official_bbknn_v1.log"


class Tee:
    def __init__(self, path: Path):
        import sys

        self.stdout = sys.stdout
        self.file = path.open("w", encoding="utf-8")

    def write(self, text: str) -> None:
        self.stdout.write(text)
        self.file.write(text)
        self.file.flush()

    def flush(self) -> None:
        self.stdout.flush()
        self.file.flush()


def summarize_neighbors(
    distances,
    obs: pd.DataFrame,
    method: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    datasets = pd.Categorical(obs["dataset"], categories=["CAP", "GSE176171"]).codes
    labels_cat = pd.Categorical(obs["provisional_label"])
    labels = labels_cat.codes
    common_eligible = obs["common_eligible"].astype(str).str.lower().eq("true").to_numpy()

    n = obs.shape[0]
    rows = []
    for i in range(n):
        start, end = distances.indptr[i], distances.indptr[i + 1]
        idx = distances.indices[start:end]
        dist = distances.data[start:end]
        keep = idx != i
        idx, dist = idx[keep], dist[keep]
        if idx.size:
            order = np.argsort(dist)
            idx = idx[order]

        if idx.size == 0:
            rows.append((np.nan, np.nan, np.nan, np.nan, np.nan))
            continue

        neighbor_dataset = datasets[idx]
        neighbor_label = labels[idx]
        cross = neighbor_dataset != datasets[i]
        same = neighbor_label == labels[i]
        cross_n = int(cross.sum())
        p_cap = float(np.mean(neighbor_dataset == 0))
        ilisi = 1.0 / (p_cap * p_cap + (1.0 - p_cap) ** 2)

        transfer_correct = np.nan
        if common_eligible[i] and cross_n > 0:
            counts = np.bincount(neighbor_label[cross], minlength=len(labels_cat.categories))
            transfer_correct = float(np.argmax(counts) == labels[i])

        rows.append(
            (
                float(np.mean(cross)),
                ilisi,
                float(np.mean(same)),
                float(np.mean(same[cross])) if cross_n > 0 else np.nan,
                transfer_correct,
            )
        )

    cell = pd.DataFrame(
        rows,
        columns=[
            "cross_dataset_fraction",
            "dataset_iLISI",
            "same_label_neighbor_fraction",
            "cross_dataset_same_label_fraction",
            "cross_dataset_label_transfer_correct",
        ],
        index=obs.index,
    )
    cell.insert(0, "method", method)
    cell.insert(0, "cell_key", obs.index)

    joined = pd.concat(
        [
            obs[["dataset", "provisional_label"]].copy(),
            pd.Series(common_eligible, index=obs.index, name="common_eligible"),
            cell.set_index("cell_key").drop(columns="method"),
        ],
        axis=1,
    )
    eligible = joined[joined["common_eligible"]].copy()
    metric_columns = [
        "cross_dataset_fraction",
        "dataset_iLISI",
        "same_label_neighbor_fraction",
        "cross_dataset_same_label_fraction",
    ]
    state = (
        eligible.groupby(["dataset", "provisional_label"], observed=True)
        .agg(
            n_cells=("provisional_label", "size"),
            **{f"median_{x}": (x, "median") for x in metric_columns},
            cross_dataset_label_transfer_accuracy=(
                "cross_dataset_label_transfer_correct",
                "mean",
            ),
        )
        .reset_index()
        .rename(columns={"provisional_label": "state"})
    )
    state["method"] = method

    overall = pd.DataFrame(
        {
            "n_cells": [eligible.shape[0]],
            **{
                f"median_{x}": [eligible[x].median()]
                for x in metric_columns
            },
            "cross_dataset_label_transfer_accuracy": [
                eligible["cross_dataset_label_transfer_correct"].mean()
            ],
            "method": [method],
        }
    )
    return cell.reset_index(drop=True), state, overall


def main() -> None:
    import sys

    tee = Tee(LOG)
    sys.stdout = tee
    sys.stderr = tee

    print("Stage 33 official BBKNN")
    print(f"Lineage: {LINEAGE}")
    print(f"Input: {INPUT}")
    print(
        "Locked independent annotations; batch key is dataset-nested donor; "
        "depot is not a batch covariate."
    )

    frame = pd.read_csv(INPUT)
    pc_cols = [f"PC{i}" for i in range(1, 31)]
    missing = [x for x in pc_cols if x not in frame.columns]
    if missing:
        raise ValueError(f"Missing PCA columns: {missing}")

    obs = frame.drop(columns=pc_cols).copy()
    obs["cell_key"] = obs["cell_key"].astype(str)
    obs = obs.set_index("cell_key", drop=True)
    pca = frame[pc_cols].to_numpy(dtype=np.float32, copy=True)
    del frame

    adata = ad.AnnData(
        X=np.zeros((obs.shape[0], 1), dtype=np.float32),
        obs=obs,
    )
    adata.obsm["X_pca"] = pca
    print(f"Cells: {adata.n_obs}; PCs: {pca.shape[1]}")
    print(f"Nested donor batches: {adata.obs['batch_id'].nunique()}")

    bbknn.bbknn(
        adata,
        batch_key="batch_id",
        use_rep="X_pca",
        n_pcs=30,
        neighbors_within_batch=NEIGHBORS_WITHIN_BATCH,
        trim=TRIM,
        computation="pynndescent",
        metric="euclidean",
        annoy_n_trees=10,
        pynndescent_n_neighbors=30,
        pynndescent_random_state=SEED,
    )
    print(
        "BBKNN graph:",
        adata.obsp["distances"].shape,
        "distance edges=",
        adata.obsp["distances"].nnz,
    )

    sc.tl.leiden(
        adata,
        resolution=0.6,
        random_state=SEED,
        key_added="bbknn_diagnostic_cluster",
        flavor="igraph",
        n_iterations=2,
    )
    sc.tl.umap(
        adata,
        min_dist=0.1,
        spread=1.0,
        random_state=SEED,
        maxiter=500,
    )

    coords = adata.obs.copy()
    coords["UMAP_1"] = adata.obsm["X_umap"][:, 0]
    coords["UMAP_2"] = adata.obsm["X_umap"][:, 1]
    coords.reset_index().to_csv(
        OUT_DIR / "stage33_bbknn_coordinates_and_metadata_v1.csv.gz",
        index=False,
        compression="gzip",
    )

    cell, state, overall = summarize_neighbors(
        adata.obsp["distances"].tocsr(),
        adata.obs,
        "BBKNN",
    )
    cell.to_csv(
        OUT_DIR / "stage33_bbknn_cell_level_knn_metrics_v1.csv.gz",
        index=False,
        compression="gzip",
    )
    state.to_csv(
        OUT_DIR / "stage33_bbknn_state_level_knn_metrics_v1.csv",
        index=False,
    )
    overall.to_csv(
        OUT_DIR / "stage33_bbknn_overall_knn_metrics_v1.csv",
        index=False,
    )

    versions = pd.DataFrame(
        {
            "package": ["python", "scanpy", "anndata", "bbknn", "numpy", "pandas"],
            "version": [
                sys.version.split()[0],
                sc.__version__,
                ad.__version__,
                getattr(bbknn, "__version__", "not_exposed"),
                np.__version__,
                pd.__version__,
            ],
        }
    )
    versions.to_csv(OUT_DIR / "stage33_python_package_versions_v1.csv", index=False)
    print("Stage 33 official BBKNN completed successfully")


if __name__ == "__main__":
    main()

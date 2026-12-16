"""Audit Miranda-only counts and extract the fixed Stage 103 inputs in chunks."""

import gzip
import json
import sys
from importlib.metadata import version
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import sparse
from scipy.io import mmwrite

project = Path(__file__).resolve().parents[2]
source = Path(sys.argv[1]) if len(sys.argv) > 1 else project.parent / "SCP3116/global_miranda_only_scp_lite.h5ad"
out = project / "analysis/79_stage103_scp3116_paired_validation_v1"
ref = project / "analysis/76_stage100_adipose_reference_v1"
out.mkdir(parents=True, exist_ok=True)
genes_used = {
    g.replace("_", "-")
    for c in ("CAP", "GSE176171")
    for g in (ref / f"stage100_{c}__Stromal_ASC_features.txt").read_text().splitlines()
}
neural_panel = ["GRIA4", "NRCAM", "ABLIM3"]
conditions = {"Obese", "Weightloss"}
depth, repetitions = 1000, 32
rng = np.random.default_rng(10300)


def depth_matched_score(counts, library_size):
    valid = library_size >= depth
    x = counts[valid].astype(np.int64)
    u = library_size[valid]
    total = np.zeros(len(x), dtype=float)
    for _ in range(repetitions):
        remaining_umi = u.copy()
        remaining_draws = np.full(len(x), depth, dtype=np.int64)
        for g in x.T:
            sampled = rng.hypergeometric(g, remaining_umi - g, remaining_draws)
            total += np.log1p(sampled * (1e4 / depth))
            remaining_umi -= g
            remaining_draws -= sampled
    score = np.full(len(counts), np.nan)
    score[valid] = total / (len(neural_panel) * repetitions)
    return score

with h5py.File(source, "r") as h:
    obs = read_elem(h["obs"])
    var = read_elem(h["raw/var"])
    raw = h["raw/X"]
    assert raw.attrs["encoding-type"] == "csr_matrix"
    assert tuple(raw.attrs["shape"]) == (len(obs), len(var))
    assert obs.index.is_unique and var.index.is_unique
    assert set(obs["dataset"]) == {"Miranda_et_al_2025"}
    assert set(obs["condition"]) == conditions | {"Lean"}
    assert not obs[["donor_id", "biosample_id", "SeqID", "condition", "cell_type_level1"]].isna().any().any()
    assert obs["cell_type_level1"].isin(["APC", "Adipocytes"]).any()
    sample_map = obs[["donor_id", "biosample_id", "condition", "SeqID"]].drop_duplicates()
    assert sample_map["biosample_id"].is_unique
    assert (sample_map.groupby("SeqID", observed=True)["condition"].nunique() == 1).all()
    pairs = sample_map.loc[sample_map["condition"].isin(conditions)].pivot(
        index="donor_id", columns="condition", values="biosample_id"
    )
    assert len(pairs) == 25 and not pairs.isna().any().any()
    assert (pairs["Obese"] == pairs.index.astype(str) + "B").all()
    assert (pairs["Weightloss"] == pairs.index.astype(str) + "FU").all()
    assert not set(pairs.index) & set(sample_map.loc[sample_map["condition"] == "Lean", "donor_id"])

    asc_features = [x for x in var.index if x in genes_used]
    neural_idx = var.index.get_indexer(neural_panel)
    assert min(neural_idx) >= 0 and len(asc_features) >= 1500
    asc_idx = var.index.get_indexer(asc_features)
    keep_pair = obs["condition"].isin(conditions).to_numpy()
    is_asc = (obs["cell_type_level1"] == "APC").to_numpy()
    is_adipo = (obs["cell_type_level1"] == "Adipocytes").to_numpy()
    ptr = raw["indptr"][:]
    n_umi = np.empty(len(obs), dtype=np.int64)
    n_features = np.diff(ptr)
    asc_chunks, asc_rows, program = [], [], []
    for start in range(0, len(obs), 384):
        stop = min(start + 384, len(obs))
        a, b = ptr[start], ptr[stop]
        data = raw["data"][a:b]
        assert (np.isfinite(data) & (data > 0) & (data == np.rint(data))).all(), (start, stop)
        chunk = sparse.csr_matrix((data.astype(np.int32), raw["indices"][a:b], ptr[start:stop + 1] - a),
                                  shape=(stop - start, len(var)))
        chunk.sort_indices()
        assert chunk.has_canonical_format
        n_umi[start:stop] = np.asarray(chunk.sum(axis=1)).ravel()
        qc = (n_umi[start:stop] >= 500) & (n_features[start:stop] >= 200) & keep_pair[start:stop]
        j = np.flatnonzero(qc & is_asc[start:stop])
        if len(j):
            asc_chunks.append(chunk[j, :][:, asc_idx].tocsr())
            asc_rows.extend(start + j)
        j = np.flatnonzero(qc & is_adipo[start:stop])
        if len(j):
            c = chunk[j, :][:, neural_idx].toarray()
            f = pd.DataFrame(np.log1p(c * 1e4 / n_umi[start + j, None]), columns=neural_panel)
            f["panel"] = f[neural_panel].mean(axis=1)
            f["panel_depth1000"] = depth_matched_score(c, n_umi[start + j])
            for k, gene in enumerate(neural_panel):
                f[f"{gene}_detected"] = c[:, k] > 0
            f.index = obs.index[start + j]
            program.append(f)
    assert ptr[-1] == len(raw["data"]) == len(raw["indices"])
    assert (n_umi > 0).all()

md = obs[["donor_id", "biosample_id", "condition", "SeqID", "cell_type_level1", "cell_type_level2"]].copy()
md["n_umi"] = n_umi
md["n_features"] = n_features
md["qc"] = (n_umi >= 500) & (n_features >= 200)
md.index.name = "cell_id"
sample_map.to_csv(out / "stage103_sample_pairs_audit_v1.csv", index=False)
md.groupby(["donor_id", "condition", "SeqID", "cell_type_level1"], observed=True).agg(
    published_n=("qc", "size"), qc_n=("qc", "sum"), median_umi=("n_umi", "median"),
    median_features=("n_features", "median")
).to_csv(out / "stage103_sample_qc_v1.csv")
asc_meta = md.iloc[asc_rows]
assert len(asc_meta) == (keep_pair & is_asc & md["qc"].to_numpy()).sum()
asc_meta.to_csv(out / "stage103_asc_query_metadata_v1.csv")
(out / "stage103_asc_query_features_v1.txt").write_text("\n".join(asc_features) + "\n", encoding="utf-8")
with gzip.open(out / "stage103_asc_query_counts_v1.mtx.gz", "wb", compresslevel=3) as f:
    mmwrite(f, sparse.vstack(asc_chunks, format="csr").T, field="integer", symmetry="general")
program = pd.concat(program).join(md, validate="one_to_one")
assert len(program) == (keep_pair & is_adipo & md["qc"].to_numpy()).sum()
metrics = neural_panel + ["panel", "panel_depth1000"] + [f"{g}_detected" for g in neural_panel]
strata = []
for name, x in (("all_adipocyte_lineage", program),
                ("author_fine_adipocytes_only", program.loc[program["cell_type_level2"] == "Adipocytes"])):
    agg = x.groupby(["donor_id", "condition"], observed=True)[metrics].mean()
    agg["lineage_n"] = x.groupby(["donor_id", "condition"], observed=True).size()
    agg["depth1000_n"] = x.groupby(["donor_id", "condition"], observed=True)["panel_depth1000"].count()
    agg["denominator"] = name
    strata.append(agg.reset_index())
pd.concat(strata, ignore_index=True).to_csv(out / "stage103_neural_program_by_donor_v1.csv", index=False)

audit = {
    "filename": source.name, "bytes": source.stat().st_size, "matrix": "raw/X",
    "nuclei": len(obs), "features": len(var), "audited_nonzero_integer_entries": int(ptr[-1]),
    "condition_nuclei": obs["condition"].value_counts().astype(int).to_dict(),
    "raw_library_size_exact_agreement_with_author_total_counts": float(np.mean(n_umi == obs["total_counts"].to_numpy())),
    "n_complete_published_pairs": len(pairs), "paired_asc_qc_nuclei": len(asc_meta),
    "paired_adipocyte_qc_nuclei": len(program), "neural_panel": neural_panel,
    "depth_sensitivity": {"target_umi": depth, "draws": repetitions, "seed": 10300},
    "package_versions": {k: version(k) for k in ("anndata", "scipy", "h5py", "numpy", "pandas")},
}
(out / "stage103_input_audit_v1.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
print(json.dumps(audit, indent=2))

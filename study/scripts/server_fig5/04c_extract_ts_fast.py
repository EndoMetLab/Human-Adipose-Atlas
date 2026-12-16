import h5py, numpy as np, pandas as pd, scipy.sparse as sp, time
t0 = time.time()
genes_3804 = [x.strip() for x in open("./work/benchmark/inputs/features_3804.txt") if x.strip()]
with h5py.File("./work/server/data/CELLxGENE_Tabula_Sapiens_Fat/Tabula_Sapiens_Fat_f0a4155a.h5ad", "r") as f:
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
    indptr = f["raw"]["X"]["indptr"][:]
    indices = f["raw"]["X"]["indices"][:]
    data = f["raw"]["X"]["data"][:]
    X_raw = sp.csr_matrix((data, indices, indptr), shape=(len(indptr)-1, len(raw_var_names)), dtype=np.float32)

keep = assay == "10x 3' v3"
X_raw = X_raw[keep]
obs_ts = pd.DataFrame({
    "cell_id": cell_ids[keep], "donor_id": donor_id[keep],
    "cell_type": cell_type[keep], "free_annotation": free_annot[keep], "compartment": compartment[keep]
})
obs_ts["batch_id"] = "TabulaSapiens__" + obs_ts["donor_id"].astype(str)
libs = np.asarray(X_raw.sum(axis=1)).ravel()
val = libs > 0
X_raw = X_raw[val]
obs_ts = obs_ts.iloc[val].reset_index(drop=True)
libs = libs[val]
X_norm = (sp.diags(10000.0 / libs) @ X_raw).tocsc()
X_norm.data = np.log1p(X_norm.data)

g2c = {}
for idx_g, gn in enumerate(raw_var_names):
    s = str(gn).strip()
    if s: g2c.setdefault(s, []).append(idx_g)

X_aligned = np.zeros((X_norm.shape[0], len(genes_3804)), dtype=np.float32)
matched = 0
for j, g in enumerate(genes_3804):
    cols = g2c.get(g)
    if cols:
        matched += 1
        X_aligned[:, j] = X_norm[:, cols[0]].toarray().ravel() if len(cols) == 1 else np.asarray(X_norm[:, cols].sum(axis=1)).ravel()

np.save("./work/benchmark/inputs/X_ts_3804.npy", X_aligned)
obs_ts.to_csv("./work/benchmark/inputs/obs_ts_93195.csv.gz", index=False, compression="gzip")
print(f"Tabula Sapiens extraction time: {time.time()-t0:.1f}s. shape={X_aligned.shape}, matched={matched}/{len(genes_3804)}")

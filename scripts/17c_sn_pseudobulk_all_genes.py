#!/usr/bin/env python3
# 17c_sn_pseudobulk_all_genes.py | Per-donor pseudobulk counts of ALL genes in one cell-type file of the Reichart et al. atlas
# Part of the re-check analysis of the manuscript (December 2026). Provenance: new script (same reader as script 17a, written for the
# full gene set so that the mean-variance trend of limma-voom is estimated from the whole transcriptome and not from the 56 DLRGs).
# Inputs: one h5ad file (CELLxGENE Discover, see script 05 for the download links)
# Output: one csv with one row per donor (donor, disease, n_nuclei, lib_size, then one column per gene)
# Usage: python scripts/17c_sn_pseudobulk_all_genes.py <cell_type>.h5ad <output.csv.gz>
import sys, h5py, numpy as np, pandas as pd, time
src, out = sys.argv[1], sys.argv[2]
def cat(g):
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]; o = np.empty(len(codes), dtype=object); o[:] = None
        ok = codes >= 0; o[ok] = c[codes[ok]]; return o
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g[:]], dtype=object)
t0 = time.time(); f = h5py.File(src, "r")
X = f["raw/X"] if "raw" in f.keys() else f["X"]; VB = f["raw/var"] if "raw" in f.keys() else f["var"]
feat = cat(VB["feature_name"]).astype(str); G = len(feat)
donor = cat(f["obs/donor_id"]); disease = cat(f["obs/disease"])
donors = sorted(set(donor.tolist())); di = {d: i for i, d in enumerate(donors)}
cell_d = np.array([di[d] for d in donor], dtype=np.int64); n = len(cell_d); D = len(donors)
S = np.zeros(D * G); L = np.zeros(D); indptr = X["indptr"][:]; B = 3000
for s in range(0, n, B):
    e = min(n, s + B); a, b = int(indptr[s]), int(indptr[e])
    data = X["data"][a:b].astype(np.float64); idx = X["indices"][a:b].astype(np.int64)
    cell = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
    np.add.at(L, cell_d[s:e], np.bincount(cell - s, weights=data, minlength=e - s))
    S += np.bincount(cell_d[cell] * G + idx, weights=data, minlength=D * G)
_, first = np.unique(cell_d, return_index=True)
M = S.reshape(D, G)
keep = M.sum(0) > 0; print("genes with counts:", int(keep.sum()), "of", G, flush=True)
df = pd.DataFrame(M[:, keep], columns=[g for g, k in zip(feat, keep) if k])
df.insert(0, "disease", disease[first]); df.insert(0, "donor", donors)
df.insert(2, "n_nuclei", np.bincount(cell_d, minlength=D)); df.insert(3, "lib_size", np.round(L).astype(np.int64))
df.to_csv(out, index=False, compression="gzip")
print("donors", D, "nuclei", n, "sec", round(time.time() - t0), flush=True)

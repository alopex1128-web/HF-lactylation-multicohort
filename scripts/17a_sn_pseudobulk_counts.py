#!/usr/bin/env python3
# 17a_sn_pseudobulk_counts.py | Per-donor pseudobulk counts of the 56 DLRGs in each cell-type file of the Reichart et al. atlas
# Part of the re-check analysis of the manuscript (December 2026). Provenance: new script (equivalent to the reader of script 05, written in Python/h5py).
# [v2, 11 December 2026] Nuclei whose cell type, donor or disease label is "unknown" are excluded, as in script 05 (v1 did not exclude them).
# Inputs: data/singlecell/<cell_type>.h5ad (CELLxGENE Discover, see script 05 for the download links; the mural file is needed here), inputs/DLRG list
# Outputs: <output folder>/<cell_type>_pseudobulk_counts.csv. Requires h5py and pandas (python3 -m pip install h5py pandas).
# Usage (the input used for the article is the 56 DLRGs): python scripts/17a_sn_pseudobulk_counts.py inputs/dlrg56_symbols.txt data/singlecell outputs/single_nucleus/pseudobulk cardiomyocytes,fibroblasts,endothelial,macrophages,lymphocytes,neuronal,adipocytes,mural
#   (the first argument is any file with one gene symbol per line; one row per donor that keeps at least one nucleus)
import sys, h5py, numpy as np, pandas as pd, time
def cat(g):
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]; out = np.empty(len(codes), dtype=object); out[:] = None
        ok = codes >= 0; out[ok] = c[codes[ok]]; return out
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g[:]], dtype=object)
gene_file, src, out = sys.argv[1], sys.argv[2], sys.argv[3]
types = sys.argv[4].split(",")
genes = sorted({g.strip().upper() for g in open(gene_file) if g.strip()})
for ct in types:
    t0 = time.time(); f = h5py.File(f"{src}/{ct}.h5ad", "r")
    use_raw = "raw" in f.keys(); XB = f["raw/X"] if use_raw else f["X"]; VB = f["raw/var"] if use_raw else f["var"]
    feat = np.char.upper(cat(VB["feature_name"]).astype(str)); lookup = -np.ones(len(feat), dtype=np.int64)
    for j, g in enumerate(genes):
        w = np.where(feat == g)[0]
        if len(w): lookup[w[0]] = j
    present = np.where(lookup >= 0)[0]; pset = set(present.tolist())
    print(ct, "genes found:", len(present), "/", len(genes), flush=True)
    donor = cat(f["obs/donor_id"]); disease = cat(f["obs/disease"])
    ct_obs = cat(f["obs/cell_type"])
    with np.errstate(invalid="ignore"):
        kept = (ct_obs != "unknown") & (donor != "unknown") & (disease != "unknown") & (donor != None) & (disease != None)
    kept = np.array([bool(x) for x in kept])
    print(ct, "nuclei labelled unknown excluded:", int((~kept).sum()), flush=True)
    donors = sorted(set(donor[kept].tolist())); di = {d: i for i, d in enumerate(donors)}
    cell_d = np.array([di[d] if k else -1 for d, k in zip(donor, kept)], dtype=np.int64); n = len(cell_d)
    S = np.zeros((len(donors), len(genes))); L = np.zeros(len(donors)); N = np.zeros(len(donors))
    X = XB; indptr = X["indptr"][:]; B = 3000
    for s in range(0, n, B):
        e = min(n, s + B); a, b = int(indptr[s]), int(indptr[e])
        data = X["data"][a:b]; idx = X["indices"][a:b]
        cell = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
        k = kept[s:e]
        tot = np.bincount(cell - s, weights=data, minlength=e - s)
        np.add.at(L, cell_d[s:e][k], tot[k])
        m = np.isin(idx, list(pset)) & k[cell - s]
        if m.any():
            mm = np.where(m)[0]
            np.add.at(S, (cell_d[s:e][cell[mm] - s], lookup[idx[mm]]), data[mm])
    N = np.bincount(cell_d[kept], minlength=len(donors))
    first = [int(np.where(cell_d == j)[0][0]) for j in range(len(donors))]
    df = pd.DataFrame(S, columns=genes)
    df.insert(0, "disease", [disease[i] for i in first]); df.insert(0, "donor", donors)
    df.insert(2, "n_nuclei", N); df.insert(3, "lib_size", np.round(L).astype(np.int64))
    df.to_csv(f"{out}/{ct}_pseudobulk_counts.csv", index=False)
    print(ct, "donors", len(donors), "nuclei", int(kept.sum()), "sec", round(time.time() - t0), flush=True)

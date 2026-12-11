#!/usr/bin/env python3
# 19_mr_error_models.py | Mendelian randomization of the 26 testable genes under three error models, computed from the per-variant data
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. It replaces an earlier version of Table S12b that took the IVW standard errors of
# Table S11 as unscaled fixed-effect standard errors; those standard errors were already multiplied by sqrt(max(1, Q/df)).
# Inputs: inputs/S10_MR_instruments.csv (per-variant data: script 13 and the original harmonized instrument table)
# Outputs: outputs/mr_error_models/Table_S12b_MR_error_models.csv (Table S12b)
# Model definitions (all computed from the unscaled standard error SE_0 of the inverse-variance weighted estimate):
#   fixed effect:            SE = SE_0
#   conventional (multiplicative random effects): SE = SE_0 x sqrt(Q/df)
#   floored (multiplicative random effects, factor floored at 1): SE = SE_0 x sqrt(max(1, Q/df))
# Genes with one instrument: Wald ratio (the three models are identical). BH and Bonferroni correction over the 26 genes within each model.
# Runtime: a few seconds; internet access required: No
import os, numpy as np, pandas as pd
from scipy import stats
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d = pd.read_csv(os.path.join(D, "inputs/S10_MR_instruments.csv"), skiprows=3)
rows = []
for g, x in d.groupby("gene", sort=True):
    w = x.beta_e ** 2 / x.se_o ** 2
    b = float((w * x.beta_o / x.beta_e).sum() / w.sum()); se0 = float(1 / np.sqrt(w.sum())); n = len(x); df = n - 1
    Q = float((w * ((x.beta_o / x.beta_e) - b) ** 2).sum()) if n > 1 else 0.0
    conv = se0 * np.sqrt(Q / df) if n > 1 else se0
    fl = se0 * np.sqrt(max(1.0, Q / df)) if n > 1 else se0
    P = lambda se: float(2 * stats.norm.sf(abs(b / se)))
    rows.append(dict(gene=g, nsnp=n, beta=b, Cochran_Q=Q, df=df, SE_FE=se0, SE_conv_MRE=conv, SE_floor=fl,
                     CI_low_FE=b - 1.959964 * se0, CI_high_FE=b + 1.959964 * se0,
                     P_FE=P(se0), P_conv_MRE=P(conv), P_floor=P(fl)))
r = pd.DataFrame(rows); m = len(r)
for c in ["P_FE", "P_conv_MRE", "P_floor"]:
    r["q_BH26_" + c.replace("P_", "")] = stats.false_discovery_control(r[c].values)
    r["P_Bonf26_" + c.replace("P_", "")] = np.minimum(1, r[c] * m)
os.makedirs(os.path.join(D, "outputs/mr_error_models"), exist_ok=True)
r.to_csv(os.path.join(D, "outputs/mr_error_models/Table_S12b_MR_error_models.csv"), index=False, float_format="%.6g")
for c in ["P_FE", "P_conv_MRE", "P_floor"]:
    q = "q_BH26_" + c.replace("P_", "")
    print("%-10s nominal P < 0.05: %s | BH q < 0.05: %s | min q %.6f | min Bonferroni P %.6f" % (c, ", ".join(r.gene[r[c] < 0.05]), ", ".join(r.gene[r[q] < 0.05]) or "none", r[q].min(), r["P_Bonf26_" + c.replace("P_", "")].min()))

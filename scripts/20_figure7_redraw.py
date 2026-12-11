#!/usr/bin/env python3
# 20_figure7_redraw.py | Figure 7 drawn from Table S12b (fixed-effect estimates, as in Table 5)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. It only draws; the statistics come from script 19.
# Input: outputs/mr_error_models/Table_S12b_MR_error_models.csv (script 19)
# Output: figures/Figure7.png and Figure7.pdf
# Runtime: a few seconds; internet access required: No
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
df = pd.read_csv(os.path.join(D, "outputs/mr_error_models/Table_S12b_MR_error_models.csv"))
# order of Table 5: by nominal P of the primary (fixed-effect) model
df = df.sort_values(["P_FE", "gene"], ascending=[True, True]).reset_index(drop=True)
n = len(df)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.0, 0.28 * n + 1.9), gridspec_kw={"width_ratios": [1.35, 1]})
y = np.arange(n)[::-1]
lo = df.CI_low_FE; hi = df.CI_high_FE
nominal = df.P_FE < 0.05
for i in range(n):
    col = "#c0392b" if nominal.iloc[i] else "#34495e"
    ax1.plot([lo.iloc[i], hi.iloc[i]], [y[i], y[i]], color=col, lw=1.4)
    ax1.plot(df.beta.iloc[i], y[i], "o", color=col, ms=5)
ax1.axvline(0, color="black", lw=0.8, ls="--")
ax1.set_yticks(y)
ax1.set_yticklabels([f"{g} ({int(k)})" for g, k in zip(df.gene, df.nsnp)], fontsize=8)
ax1.set_xlabel("Effect of genetically predicted cis-expression on HF risk (log OR)", fontsize=9)
ax1.set_title("A", loc="left", fontweight="bold", fontsize=12)
ax1.tick_params(axis="x", labelsize=8)
ax1.set_ylim(-0.8, n - 0.2)
q = np.clip(df.q_BH26_FE, 1e-300, 1)
ax2.barh(y, -np.log10(q), color=["#c0392b" if m else "#34495e" for m in nominal], height=0.7)
ax2.axvline(-np.log10(0.05), color="black", lw=0.8, ls="--")
ax2.text(-np.log10(0.05) - 0.03, n - 0.6, "q = 0.05", fontsize=8, ha="right")
ax2.set_yticks(y); ax2.set_yticklabels(list(df.gene)); ax2.set_ylim(-0.8, n - 0.2)   # gene names repeated so that B can be read on its own
ax2.set_xlabel("−log10(BH q), 26 genes", fontsize=9); ax2.tick_params(axis="x", labelsize=8); ax2.tick_params(axis="y", labelsize=8, length=3)
ax2.set_title("B", loc="left", fontweight="bold", fontsize=12)
fig.suptitle("Red = nominal P < 0.05 (fixed-effect model). Numbers in brackets: instruments.", fontsize=8, y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.97))
out = os.path.join(D, "figures/Figure7.png"); os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out, dpi=300); fig.savefig(out.replace(".png", ".pdf"))
print("saved", os.path.basename(out), "| genes:", n, "| nominal:", int(nominal.sum()), "| min q:", float(df.q_BH26_FE.min()))
print(df.loc[df.gene.isin(["SOD1", "ACAT2", "LDHB", "H2AZ1"]), ["gene", "beta", "SE_FE", "P_FE", "q_BH26_FE", "nsnp"]].round(4).to_string(index=False))

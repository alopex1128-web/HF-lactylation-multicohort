#!/usr/bin/env python3
# 21_core_gene_effects.py | Effect sizes of the ten core replicated genes in the four contrasts (Table S15b, Figure 2C)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. It extracts the rows of the ten genes from the limma tables of the
# main pipeline and draws the forest plot; no model is refitted.
# Inputs: inputs/core_gene_limma_rows.csv (rows of the ten genes taken from GSE57338_HFvsNF_all.csv,
#         GSE5406_HFvsNF_all.csv, GSE116250_DCMvsNF_all.csv and GSE116250_ICMvsNF_all.csv of the main pipeline)
# Outputs: outputs/core_gene_effects/Table_S15b_core_gene_effects.csv; figures/Figure2C_forest.png
# Runtime: a few seconds; internet access required: No
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
d = pd.read_csv(os.path.join(D, "inputs/core_gene_limma_rows.csv"))
GENES = ["HMGN2", "LSP1", "HMGN1", "NCDN", "EIF4G1", "H2AZ1", "JPT1", "PPM1G", "PRDX1", "TKT"]
COH = [("Discovery", "GSE57338", "GSE57338 (HF vs non-failing, 177 vs 136)"), ("GSE5406", "GSE5406", "GSE5406 (194 vs 16)"),
       ("DCM", "GSE116250_DCM", "GSE116250 DCM (37 vs 14)"), ("ICM", "GSE116250_ICM", "GSE116250 ICM (13 vs 14)")]
d["SE"] = d.logFC / d.t
d["CI_low"] = d.logFC - 1.959964 * d.SE; d["CI_high"] = d.logFC + 1.959964 * d.SE
ref = d[d.cohort == "GSE57338"].set_index("gene").logFC
d["same_direction_as_discovery"] = [np.sign(a) == np.sign(ref[g]) for a, g in zip(d.logFC, d.gene)]
d["FDR_below_0_05"] = d["FDR"] < 0.05
os.makedirs(os.path.join(D, "outputs/core_gene_effects"), exist_ok=True)
d.to_csv(os.path.join(D, "outputs/core_gene_effects/Table_S15b_core_gene_effects.csv"), index=False, float_format="%.6g")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 4, figsize=(13.5, 5.2), sharey=True)
lab = {"Discovery": "GSE57338\nHF vs non-failing (177 vs 136)", "GSE5406": "GSE5406\nHF vs non-failing (194 vs 16)",
       "DCM": "GSE116250, DCM\nvs non-failing (37 vs 14)", "ICM": "GSE116250, ICM\nvs non-failing (13 vs 14)"}
y = np.arange(len(GENES))[::-1]
for ax, (k, c, _) in zip(axes, COH):
    x = d[d.cohort == c].set_index("gene").loc[GENES]
    for i, g in enumerate(GENES):
        r = x.loc[g]; sig = bool(r.FDR_below_0_05); same = bool(r.same_direction_as_discovery)
        col = "#b2182b" if r.logFC > 0 else "#2166ac"
        ax.plot([r.CI_low, r.CI_high], [y[i], y[i]], color=col, lw=1.3, alpha=0.9 if sig else 0.45)
        ax.plot(r.logFC, y[i], "o", color=col, ms=5.5 if (sig and same) else 5, mfc=col if (sig and same) else "white", mew=1.1)
        if not sig: ax.text(0.0, y[i] + 0.33, "n.s.", ha="center", va="bottom", fontsize=6.5, color="#666666")
    ax.axvline(0, color="black", lw=0.7, ls="--")
    ax.set_title(lab[k], fontsize=8.5)
    ax.set_xlabel("log2 fold change (95% CI)", fontsize=8.5)
axes[0].set_yticks(y); axes[0].set_yticklabels(GENES, fontsize=9.5); axes[0].set_ylim(-0.7, len(GENES) - 0.3)
fig.text(0.012, 0.985, "C", fontsize=16, fontweight="bold", va="top")
fig.text(0.5, 0.015, "Filled: FDR < 0.05 and same direction as the discovery cohort.  Open: FDR >= 0.05.  Red: higher in HF; blue: lower in HF.", ha="center", fontsize=7.5)
fig.subplots_adjust(left=0.07, right=0.99, top=0.9, bottom=0.13, wspace=0.1)
fig.savefig(os.path.join(D, "figures/Figure2C_forest.png"), dpi=400)
print(d.groupby("cohort").apply(lambda x: (x.FDR_below_0_05 & x.same_direction_as_discovery).sum(), include_groups=False).to_dict())

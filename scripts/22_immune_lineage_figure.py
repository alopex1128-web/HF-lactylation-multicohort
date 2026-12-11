#!/usr/bin/env python3
# 22_immune_lineage_figure.py | Figure 6: immune and stromal populations in the discovery cohort (MCP-counter and EPIC)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. Panel A recomputes the Wilcoxon tests of Table S6b from the
# MCP-counter scores; panel B draws the medians and q values of Table S6c; panel C tabulates directions.
# Inputs: inputs/MCPcounter_scores.csv, inputs/GSE57338_sample_groups.csv, inputs/Table_S6c_EPIC_summary.csv
# Outputs: outputs/immune_lineage/Table_S6b_MCPcounter_recomputed.csv; figures/Figure6_lineage.png
# Runtime: a few seconds; internet access required: No
import os, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sc = pd.read_csv(os.path.join(D, "inputs/MCPcounter_scores.csv"), index_col=0)
gr = pd.read_csv(os.path.join(D, "inputs/GSE57338_sample_groups.csv")).set_index("sample")["group"]
ep = pd.read_csv(os.path.join(D, "inputs/Table_S6c_EPIC_summary.csv"))
hf, nf = gr[gr == "HF"].index, gr[gr == "NF"].index
P = {c: stats.mannwhitneyu(sc.loc[c, hf], sc.loc[c, nf]).pvalue for c in sc.index}
q = pd.Series(stats.false_discovery_control(list(P.values())), index=list(P.keys()))
os.makedirs(os.path.join(D, "outputs/immune_lineage"), exist_ok=True)
pd.DataFrame({"median_HF": sc[hf].median(axis=1), "median_NF": sc[nf].median(axis=1), "P": P, "q": q}).to_csv(os.path.join(D, "outputs/immune_lineage/Table_S6b_MCPcounter_recomputed.csv"), float_format="%.6g")
order = q.sort_values().index.tolist()
NAME = {"Cytotoxic lymphocytes": "Cytotoxic lymphocytes", "Monocytic lineage": "Monocytic lineage", "Myeloid dendritic cells": "Myeloid dendritic cells", "B lineage": "B lineage", "CD8 T cells": "CD8 T cells"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(15, 5.6)); gs = fig.add_gridspec(1, 3, width_ratios=[1.75, 1, 1.05], wspace=0.38)
# A: MCP-counter scores
ax = fig.add_subplot(gs[0]); x = np.arange(len(order))
for i, c in enumerate(order):
    for off, idx, col in [(-0.19, nf, "#4d4d4d"), (0.19, hf, "#c0392b")]:
        v = sc.loc[c, idx].values.astype(float)
        ax.boxplot(v, positions=[i + off], widths=0.32, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=0.9), boxprops=dict(facecolor=col, alpha=0.55 if off < 0 else 0.9, lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    ax.text(i, ax.get_ylim()[1] if False else sc.loc[c].max() * 1.03, ("q = %.1e" % q[c]) if q[c] < 0.001 else ("q = %.3f" % q[c]), ha="center", va="bottom", fontsize=6.6, color="black" if q[c] < 0.05 else "#777777")
ax.set_xticks(x); ax.set_xticklabels([NAME.get(c, c) for c in order], rotation=35, ha="right"); ax.set_ylabel("MCP-counter abundance score (log2 units)")
ax.set_ylim(sc.values.min() - (sc.values.max() - sc.values.min()) * 0.05, sc.values.max() * 1.09)
ax.plot([], [], color="#4d4d4d", lw=6, alpha=0.6, label="non-failing (n = 136)"); ax.plot([], [], color="#c0392b", lw=6, alpha=0.9, label="HF (n = 177)"); ax.legend(frameon=False, fontsize=7.5, loc="upper right")
# B: EPIC medians
ax = fig.add_subplot(gs[1]); e = ep.copy(); e["qv"] = pd.to_numeric(e["P_BH"], errors="coerce"); e = e.sort_values("qv")
x = np.arange(len(e)); w = 0.36
ax.bar(x - w / 2, pd.to_numeric(e["median_NF"]), w, color="#4d4d4d", alpha=0.6, label="non-failing")
ax.bar(x + w / 2, pd.to_numeric(e["median_HF"]), w, color="#c0392b", alpha=0.9, label="HF")
lab = {"CAFs": "Fibroblasts (CAFs)", "CD4_Tcells": "CD4+ T cells", "CD8_Tcells": "CD8+ T cells", "Bcells": "B cells", "otherCells": "Other cells"}
for i, (_, r) in enumerate(e.iterrows()):
    ax.text(i, max(float(r["median_HF"]), float(r["median_NF"])) + 0.012, ("***" if (isinstance(r["P_BH"], str) or r["qv"] < 0.001) else ("*" if r["qv"] < 0.05 else "n.s.")), ha="center", fontsize=7.5, color="black" if (isinstance(r["P_BH"], str) or r["qv"] < 0.05) else "#777777")
ax.set_xticks(x); ax.set_xticklabels([lab.get(c, c) for c in e.cell], rotation=35, ha="right"); ax.set_ylabel("EPIC fraction (median)")
ax.text(0.02, 0.96, "n.s. = q \u2265 0.05; otherwise q < 0.05", transform=ax.transAxes, fontsize=7, va="top", color="#444444")
# C: direction table for lineages (triangles: higher or lower in HF; coloured = q < 0.05, grey = not significant)
rows = [("Fibroblasts", "Fibroblasts", "CAFs", None), ("T cells", "T cells", "CD4_Tcells", ("up", "naive T")),
        ("B cells", "B lineage", "Bcells", ("up", "naive B")), ("Macrophages / monocytes", "Monocytic lineage", "Macrophages", None),
        ("Neutrophils", "Neutrophils", None, ("down", "neutrophils")), ("Endothelial cells", "Endothelial cells", "Endothelial", None), ("NK cells", "NK cells", "NKcells", None)]
mcp_dir = {c: ("+" if sc.loc[c, hf].median() > sc.loc[c, nf].median() else "-") for c in sc.index}
ep_dir = {r["cell"]: ("+" if float(r["median_HF"]) > float(r["median_NF"]) else "-") for _, r in ep.iterrows()}
ax = fig.add_subplot(gs[2]); ax.set_xlim(0, 1); ax.set_ylim(-0.8, len(rows) + 0.3); ax.axis("off")
def ep_q(r):
    v = r["P_BH"]; return 0.0 if isinstance(v, str) else float(v)
for xx, t in [(0.52, "MCP-counter"), (0.70, "EPIC"), (0.88, "CIBERSORT")]:
    ax.text(xx, len(rows) + 0.05, t, ha="center", va="bottom", fontsize=7.5, fontweight="bold")
for i, (name, m, e_, c) in enumerate(rows):
    yy = len(rows) - 1 - i
    ax.text(0.02, yy, name, ha="left", va="center", fontsize=8)
    for xx, d, qv in [(0.52, mcp_dir[m], q[m]), (0.70, ep_dir.get(e_) if e_ else None, None)]:
        if d is None: ax.text(xx, yy, "\u2013", ha="center", va="center", fontsize=9, color="#999999"); continue
        qe = [ep_q(r) for _, r in ep.iterrows() if r["cell"] == e_][0] if e_ else qv
        ax.text(xx, yy, "\u25b2" if d == "+" else "\u25bc", ha="center", va="center", fontsize=11, color=("#b2182b" if d == "+" else "#2166ac") if qe < 0.05 else "#999999")
    if c is None: ax.text(0.88, yy, "\u2013", ha="center", va="center", fontsize=9, color="#999999")
    else: ax.text(0.86, yy, ("\u25b2" if c[0] == "up" else "\u25bc") + "  " + c[1], ha="center", va="center", fontsize=7.2, color="#777777")
ax.text(0.56, -0.7, "\u25b2 higher in HF   \u25bc lower in HF", ha="center", va="center", fontsize=7, color="#333333")
ax.text(0.56, -1.2, "coloured: q < 0.05; grey: not significant; \u2013: not quantified", ha="center", va="center", fontsize=6.6, color="#333333")
ax.text(0.56, -1.7, "CIBERSORT: exploratory subset fractions (Supplementary Table S6a)", ha="center", va="center", fontsize=6.6, color="#444444")
ax.set_ylim(-2.0, len(rows) + 0.3)
for xx, t in [(0.0, "A   MCP-counter"), (0.375, "B   EPIC"), (0.745, "C   Direction of the difference")]:
    fig.text(xx, 0.955, t, fontsize=11, fontweight="bold", ha="left", va="center")
fig.subplots_adjust(left=0.06, right=0.99, top=0.86, bottom=0.2)
fig.savefig(os.path.join(D, "figures/Figure6_lineage.png"), dpi=400)
print("MCP-counter q:", {c: float("%.3g" % v) for c, v in q.items()})

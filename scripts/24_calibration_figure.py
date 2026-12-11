#!/usr/bin/env python3
# 24_calibration_figure.py | Calibration of the 13-gene score in the discovery cohort and the two validation cohorts (Table S17e, Figure 3C)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check; it only summarizes existing predictions and scores. No model is refitted.
#   Discovery cohort: pooled out-of-fold predicted probabilities of the fully nested cross-validation (script 12, Table S19a;
#   the column pred is already on the probability scale and is used as saved).
#   Validation cohorts: model scores of the original pipeline (score_raw = intercept + sum of coefficient x expression),
#   converted to probabilities by the logistic function; score_z = score standardized within the cohort.
# Inputs: outputs/nested_cross_validation/nestedCV_exact_M1matrix_predictions.csv, inputs/model_sample_scores.csv
# Outputs: outputs/calibration/Table_S17e_calibration.csv; figures/Figure3CD_calibration.png
# Runtime: a few seconds; internet access required: No
import os, numpy as np, pandas as pd, statsmodels.api as sm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(os.path.join(D, "outputs/calibration"), exist_ok=True)
p = pd.read_csv(os.path.join(D, "outputs/nested_cross_validation/nestedCV_exact_M1matrix_predictions.csv"))
s = pd.read_csv(os.path.join(D, "inputs/model_sample_scores.csv"))
logit = lambda x: np.log(np.clip(np.asarray(x, float), 1e-9, 1 - 1e-9) / (1 - np.clip(np.asarray(x, float), 1e-9, 1 - 1e-9)))
def recal(y, lp):
    r = sm.GLM(np.asarray(y, float), sm.add_constant(np.asarray(lp, float)), family=sm.families.Binomial()).fit()
    return r.params[1], r.bse[1], r.params[0], r.bse[0]
coh = [("GSE57338 (out-of-fold, n = 313)", p.y.values, p.pred.values, 10, "GSE57338"),
       ("GSE5406 (n = 210)", (s[s.cohort == "GSE5406"].group != "NF").astype(int).values, 1 / (1 + np.exp(-s[s.cohort == "GSE5406"].score_raw.values)), 5, "GSE5406"),
       ("GSE116250 (n = 64)", (s[s.cohort == "GSE116250"].group != "NF").astype(int).values, 1 / (1 + np.exp(-s[s.cohort == "GSE116250"].score_raw.values)), 4, "GSE116250")]
cols = ["#1a1a1a", "#d95f02", "#7570b3"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.4))
rows = []
for (name, y, pr, nb, short), col in zip(coh, cols):
    slope, se, icpt, icpt_se = recal(y, logit(pr)); q = pd.qcut(pr, nb, labels=False, duplicates="drop")
    b = pd.DataFrame({"pred": pr, "obs": y, "q": q}).groupby("q").agg(pred=("pred", "mean"), obs=("obs", "mean"), n=("obs", "size"), events=("obs", "sum")).reset_index()
    for r in b.itertuples(): rows.append(dict(cohort=short, scale="model probability", bin=r.q + 1, n=int(r.n), events=int(r.events), mean_predicted=r.pred, observed_proportion=r.obs))
    rows.append(dict(cohort=short, scale="model probability", bin="calibration slope", n=len(y), events=int(np.sum(y)), mean_predicted=np.nan, observed_proportion=slope))
    rows.append(dict(cohort=short, scale="model probability", bin="calibration intercept", n=len(y), events=int(np.sum(y)), mean_predicted=np.nan, observed_proportion=icpt))


    a1.scatter(logit(b["pred"]), b["obs"], s=b["n"] * 0.6, color=col, edgecolor="black", linewidth=0.4, zorder=3)
    z = s[s.cohort == short].score_z.values if short != "GSE57338" else np.nan
    if short != "GSE57338":
        zs, zse, zi, zise = recal(y, z); q = pd.qcut(z, nb, labels=False, duplicates="drop")
        bz = pd.DataFrame({"z": z, "obs": y, "q": q}).groupby("q").agg(z=("z", "mean"), obs=("obs", "mean"), n=("obs", "size")).reset_index()
        for r in bz.itertuples(): rows.append(dict(cohort=short, scale="within-cohort z-score", bin=r.q + 1, n=int(r.n), events=np.nan, mean_predicted=r.z, observed_proportion=r.obs))
        rows += [dict(cohort=short, scale="within-cohort z-score", bin="calibration slope", n=len(y), events=int(np.sum(y)), mean_predicted=np.nan, observed_proportion=zs),
                 dict(cohort=short, scale="within-cohort z-score", bin="calibration intercept", n=len(y), events=int(np.sum(y)), mean_predicted=np.nan, observed_proportion=zi)]
        a2.scatter(bz["z"], bz["obs"], s=bz["n"] * 0.6, color=col, edgecolor="black", linewidth=0.4, zorder=3)
pd.DataFrame(rows).to_csv(os.path.join(D, "outputs/calibration/Table_S17e_calibration.csv"), index=False, float_format="%.4g")
for a, xl, t in [(a1, "Predicted probability of HF (model scale, logit axis)", "C   Probabilities as given by the model"), (a2, "Score after within-cohort standardization (z-score)", "D   Score after within-cohort standardization (validation cohorts)")]:
    if a is a1: a.plot(np.linspace(-9, 7.5, 200), 1 / (1 + np.exp(-np.linspace(-9, 7.5, 200))), color="#bbbbbb", lw=0.8, ls="--", zorder=1)
    a.set_ylim(-0.03, 1.03); a.set_xlabel(xl); a.set_ylabel("Observed proportion of HF samples"); a.set_title(t, loc="left", fontweight="bold", fontsize=10)
ticks = [0.001, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]
a1.set_xticks([np.log(t / (1 - t)) for t in ticks]); a1.set_xticklabels(["0.001", "0.01", "0.1", "0.3", "0.5", "0.7", "0.9", "0.99"]); a1.set_xlim(-9.5, 7.5)
for a in (a1, a2):
    for (name, *_), col in zip(coh, cols):
        if a is a2 and name.startswith("GSE57338"): continue
        a.plot([], [], color=col, lw=1.8, label=name)
    a.legend(frameon=False, fontsize=7.5, loc="upper left" if a is a2 else "lower right")
a2.set_xlim(-7.5, 5.5)
a2.text(0.985, 0.04, "no reference line: the z-score has no probability scale", transform=a2.transAxes, ha="right", va="bottom", fontsize=7, color="#444444")
fig.tight_layout(); fig.savefig(os.path.join(D, "figures/Figure3CD_calibration.png"), dpi=400)
print(pd.DataFrame(rows).query("bin in ['calibration slope','calibration intercept']").to_string(index=False))

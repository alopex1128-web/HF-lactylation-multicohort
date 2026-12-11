#!/usr/bin/env Rscript
# 25_figure_panels.R | Six panels of Figures 2, 3 and 6 redrawn with base graphics (Figure 2C, 3C, 3D, 6A, 6B, 6C)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. It is an R version of the plotting part of scripts 21, 22 and 24
# (Python) and uses the same input tables. Panel 6A recomputes the Wilcoxon tests of Table S6b; no other model is refitted.
#   The out-of-fold predictions of the discovery cohort (nestedCV_exact_M1matrix_predictions.csv, column pred) are
#   already on the probability scale. score_raw in model_sample_scores.csv is a linear predictor and is converted
#   with the logistic function; score_z is the score standardized within the cohort.
# Base R only; no package is required.
# Inputs (folder "inputs/panel_redraw"): core_gene_limma_rows.csv, MCPcounter_scores.csv,
#         GSE57338_sample_groups.csv, Table_S6c_EPIC_summary.csv, model_sample_scores.csv,
#         nestedCV_exact_M1matrix_predictions.csv
# Outputs (folder "figures", and two tables in the working directory): Figure2C_forest.png, Figure3C_calibration_probability.png, Figure3D_calibration_zscore.png,
#         Figure6A_MCP_counter.png, Figure6B_EPIC.png, Figure6C_direction.png, Table_S17e_calibration.csv,
#         Table_S6b_MCPcounter_recomputed.csv
# Runtime: a few seconds; internet access required: No
# Run from the repository root:  Rscript scripts/25_figure_panels.R   (base R only; R 4.6.1)

# Paths are relative to the repository root; run the script from there.
cat("25_figure_panels.R, version 3 (2026-12-11): Figure 2C titles on three lines, tick labels rewritten, wider right margin\n")
D <- "inputs/panel_redraw"; O <- "figures"; T <- "outputs"
dir.create(O, showWarnings = FALSE)
RED <- "#b2182b"; BLUE <- "#2166ac"; GREY <- "#4d4d4d"; HFcol <- "#c0392b"
save_panel <- function(file, width, height, expr, res = 400) {
  png(file.path(O, file), width = width, height = height, units = "in", res = res, type = get_png_type())
  on.exit(dev.off())
  expr
}
get_png_type <- function() if (.Platform$OS.type == "windows") "windows" else "cairo"

# ---- Figure 2C: effect sizes of the ten core genes in four contrasts -----------------------------
d <- read.csv(file.path(D, "core_gene_limma_rows.csv"), stringsAsFactors = FALSE)
GENES <- c("HMGN2", "LSP1", "HMGN1", "NCDN", "EIF4G1", "H2AZ1", "JPT1", "PPM1G", "PRDX1", "TKT")
COH <- c("GSE57338", "GSE5406", "GSE116250_DCM", "GSE116250_ICM")
LAB <- c("GSE57338\nHF vs non-failing\n(177 vs 136)", "GSE5406\nHF vs non-failing\n(194 vs 16)",
         "GSE116250, DCM\nvs non-failing\n(37 vs 14)", "GSE116250, ICM\nvs non-failing\n(13 vs 14)")
d$SE <- d$logFC / d$t
d$CI_low <- d$logFC - 1.959964 * d$SE; d$CI_high <- d$logFC + 1.959964 * d$SE
ref <- setNames(d$logFC[d$cohort == "GSE57338"], d$gene[d$cohort == "GSE57338"])
d$same <- sign(d$logFC) == sign(ref[d$gene]); d$sig <- d$FDR < 0.05
save_panel("Figure2C_forest.png", 14.5, 5.4, {
  par(mfrow = c(1, 4), mar = c(4.0, 9.5, 3.8, 1.6), oma = c(1.4, 0.2, 0, 0.2), mgp = c(2.6, 0.6, 0), cex = 1, family = "sans")
  y <- rev(seq_along(GENES))
  for (k in seq_along(COH)) {
    x <- d[d$cohort == COH[k], ]; rownames(x) <- x$gene; x <- x[GENES, ]
    xr <- range(c(d$CI_low, d$CI_high)); xr <- xr + c(-1, 1) * 0.08 * diff(xr)
    plot(NA, xlim = xr, ylim = c(-0.7, length(GENES) - 0.3), axes = FALSE, xlab = "", ylab = "")
    abline(v = 0, lty = 2, lwd = 0.7); abline(h = 0, col = "black")
    at <- pretty(xr, n = 4); axis(1, at = at, labels = FALSE, cex.axis = 0.8)
    for (a in at) mtext(format(a), side = 1, line = 0.7, at = a, cex = 0.8)
    box(bty = "l")
    for (i in seq_along(GENES)) {
      r <- x[i, ]; col <- if (r$logFC > 0) RED else BLUE
      segments(r$CI_low, y[i], r$CI_high, y[i], col = col, lwd = 1.3)
      filled <- r$sig && r$same
      points(r$logFC, y[i], pch = 21, bg = if (filled) col else "white", col = col, cex = 1.1)
      if (!r$sig) text(0, y[i] + 0.33, "n.s.", cex = 0.6, col = "#666666")
    }
    mtext(LAB[k], side = 3, line = 0.4, cex = 0.78, font = 1)
    mtext("log2 fold change (95% CI)", side = 1, line = 2.4, cex = 0.78)
    if (k == 1) axis(2, at = y, labels = GENES, las = 1, cex.axis = 0.95, tick = FALSE)
  }
  mtext("Filled: FDR < 0.05 and same direction as the discovery cohort.  Open: FDR >= 0.05.  Red: higher in HF; blue: lower in HF.",
        side = 1, outer = TRUE, line = 0.3, cex = 0.72)
})
cat("Figure 2C, filled points per contrast:\n"); print(tapply(d$sig & d$same, d$cohort, sum))

# ---- Figures 3C and 3D: calibration of the model score ----------------------------------------
p <- read.csv(file.path(D, "nestedCV_exact_M1matrix_predictions.csv"))
s <- read.csv(file.path(D, "model_sample_scores.csv"), stringsAsFactors = FALSE)
logit <- function(x) log(pmin(pmax(x, 1e-9), 1 - 1e-9) / (1 - pmin(pmax(x, 1e-9), 1 - 1e-9)))
recal <- function(y, lp) { f <- glm(y ~ lp, family = binomial()); c(slope = unname(coef(f)[2]), intercept = unname(coef(f)[1])) }
groups <- function(v, nb) as.integer(cut(v, breaks = unique(as.numeric(quantile(v, probs = seq(0, 1, length.out = nb + 1)))), include.lowest = TRUE))
coh <- list(list(name = "GSE57338 (out-of-fold, n = 313)", y = p$y, pr = p$pred, z = NULL, nb = 10, col = "#1a1a1a"),
            list(name = "GSE5406 (n = 210)", y = as.integer(s$group[s$cohort == "GSE5406"] != "NF"), pr = plogis(s$score_raw[s$cohort == "GSE5406"]),
                 z = s$score_z[s$cohort == "GSE5406"], nb = 5, col = "#d95f02"),
            list(name = "GSE116250 (n = 64)", y = as.integer(s$group[s$cohort == "GSE116250"] != "NF"), pr = plogis(s$score_raw[s$cohort == "GSE116250"]),
                 z = s$score_z[s$cohort == "GSE116250"], nb = 4, col = "#7570b3"))
rows <- list()
for (ci in seq_along(coh)) { cf <- coh[[ci]]
  nm <- sub(" \\(.*", "", cf$name)
  g <- groups(cf$pr, cf$nb); b <- data.frame(cohort = nm, scale = "model probability", bin = g, y = cf$y, pr = cf$pr)
  ag <- aggregate(cbind(pr, y) ~ bin, data = b, FUN = mean); ag$n <- as.vector(table(g)); ag$events <- as.vector(tapply(cf$y, g, sum))
  for (i in seq_len(nrow(ag))) rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "model probability", bin = ag$bin[i], n = ag$n[i], events = ag$events[i], mean_predicted = ag$pr[i], observed_proportion = ag$y[i])
  rc <- recal(cf$y, logit(cf$pr))
  rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "model probability", bin = "calibration slope", n = length(cf$y), events = sum(cf$y), mean_predicted = NA, observed_proportion = rc["slope"])
  rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "model probability", bin = "calibration intercept", n = length(cf$y), events = sum(cf$y), mean_predicted = NA, observed_proportion = rc["intercept"])
  cf$bins <- ag
  if (!is.null(cf$z)) {
    gz <- groups(cf$z, cf$nb); bz <- data.frame(z = cf$z, y = cf$y, g = gz)
    az <- aggregate(cbind(z, y) ~ g, data = bz, FUN = mean); cf$zbins <- az
    rz <- recal(cf$y, cf$z)
    for (i in seq_len(nrow(az))) rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "within-cohort z-score", bin = az$g[i], n = sum(gz == az$g[i]), events = NA, mean_predicted = az$z[i], observed_proportion = az$y[i])
    rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "within-cohort z-score", bin = "calibration slope", n = length(cf$y), events = sum(cf$y), mean_predicted = NA, observed_proportion = rz["slope"])
    rows[[length(rows) + 1]] <- data.frame(cohort = nm, scale = "within-cohort z-score", bin = "calibration intercept", n = length(cf$y), events = sum(cf$y), mean_predicted = NA, observed_proportion = rz["intercept"])
  }
  coh[[ci]] <- cf
}
S17e <- do.call(rbind, rows); rownames(S17e) <- NULL
S17e$bin <- as.character(S17e$bin)
write.csv(S17e, file.path(T, "Table_S17e_calibration.csv"), row.names = FALSE)
print(S17e[S17e$bin %in% c("calibration slope", "calibration intercept"), c("cohort", "scale", "bin", "observed_proportion")], digits = 4)

ticks <- c(0.001, 0.01, 0.1, 0.3, 0.6, 0.9, 0.99)
save_panel("Figure3C_calibration_probability.png", 7.0, 5.2, {
  par(mar = c(4.4, 4.4, 3, 1), mgp = c(2.6, 0.6, 0), cex = 1)
  plot(NA, xlim = c(-9.5, 7.5), ylim = c(-0.03, 1.03), xlab = "", ylab = "", axes = FALSE)
  curve(plogis(x), from = -9.5, to = 7.5, add = TRUE, lty = 2, col = "#bbbbbb", lwd = 0.8)
  for (cf in coh) { b <- cf$bins; points(logit(b$pr), b$y, pch = 21, bg = cf$col, col = "black", cex = sqrt(as.numeric(b$n)) * 0.16, lwd = 0.5) }
  axis(2, las = 1); axis(1, at = logit(ticks), labels = c("0.001", "0.01", "0.1", "0.3", "0.6", "0.9", "0.99"), cex.axis = 0.85)
  box(bty = "l"); title(xlab = "Predicted probability of HF (model scale, logit axis)", ylab = "Observed proportion of HF samples", cex.lab = 0.95)
  legend("bottomright", legend = sapply(coh, `[[`, "name"), col = sapply(coh, `[[`, "col"), lwd = 1.8, bty = "n", cex = 0.75)
})
save_panel("Figure3D_calibration_zscore.png", 6.4, 5.2, {
  par(mar = c(4.4, 4.4, 3, 1), mgp = c(2.6, 0.6, 0), cex = 1)
  plot(NA, xlim = c(-7.5, 5.5), ylim = c(-0.03, 1.03), xlab = "", ylab = "", axes = FALSE)
  for (cf in coh[-1]) { b <- cf$zbins; points(b$z, b$y, pch = 21, bg = cf$col, col = "black", cex = sqrt(as.numeric(b$n)) * 0.16, lwd = 0.5) }
  axis(1); axis(2, las = 1); box(bty = "l")
  title(xlab = "Score after within-cohort standardization (z-score)", ylab = "Observed proportion of HF samples", cex.lab = 0.95)
  legend("topleft", legend = sapply(coh[-1], `[[`, "name"), col = sapply(coh[-1], `[[`, "col"), lwd = 1.8, bty = "n", cex = 0.75)
  text(5.3, 0.04, "no reference line: the z-score has no probability scale", adj = c(1, 0), cex = 0.68, col = "#444444")
})

# ---- Figures 6A to 6C: immune and stromal populations (MCP-counter and EPIC) --------------------
sc <- as.matrix(read.csv(file.path(D, "MCPcounter_scores.csv"), row.names = 1, check.names = FALSE))
gr <- read.csv(file.path(D, "GSE57338_sample_groups.csv"), stringsAsFactors = FALSE)
hf <- gr$sample[gr$group == "HF"]; nf <- gr$sample[gr$group == "NF"]
Pv <- apply(sc, 1, function(v) wilcox.test(v[hf], v[nf])$p.value)
qv <- p.adjust(Pv, method = "BH")
S6b <- data.frame(population = names(Pv), median_HF = apply(sc[, hf], 1, median), median_NF = apply(sc[, nf], 1, median), P = Pv, q = qv)
write.csv(S6b, file.path(T, "Table_S6b_MCPcounter_recomputed.csv"), row.names = FALSE)
cat("MCP-counter q values:\n"); print(signif(qv[order(qv)], 3))
ep <- read.csv(file.path(D, "Table_S6c_EPIC_summary.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
ep$qv <- suppressWarnings(as.numeric(ep$P_BH)); ep$qv[is.na(ep$qv) & grepl("<", ep$P_BH)] <- 0
ep <- ep[order(ep$qv), ]
NAME <- c("Cytotoxic lymphocytes", "Monocytic lineage", "Myeloid dendritic cells", "B lineage", "CD8 T cells")
save_panel("Figure6A_MCP_counter.png", 6.4, 5.6, {
  par(mar = c(7.6, 5.0, 2.6, 1), mgp = c(2.6, 0.6, 0), cex = 1)
  ord <- names(sort(qv)); x <- seq_along(ord); ymax <- max(sc, na.rm = TRUE)
  plot(NA, xlim = c(0.5, length(ord) + 0.5), ylim = c(min(sc, na.rm = TRUE) - diff(range(sc, na.rm = TRUE)) * 0.05, ymax * 1.09), axes = FALSE, xlab = "", ylab = "")
  for (i in x) {
    col <- if (ord[i] %in% NAME) "black" else "#8c8c8c"
    boxplot(sc[ord[i], nf], at = i - 0.19, width = 0.32, add = TRUE, axes = FALSE, outline = FALSE, col = adjustcolor(GREY, 0.55), border = GREY, medlwd = 0.9, staplewex = 0)
    boxplot(sc[ord[i], hf], at = i + 0.19, width = 0.32, add = TRUE, axes = FALSE, outline = FALSE, col = adjustcolor(HFcol, 0.9), border = HFcol, medlwd = 0.9, staplewex = 0)
    qt <- if (qv[ord[i]] < 0.001) sprintf("q = %.1e", qv[ord[i]]) else sprintf("q = %.3f", qv[ord[i]])
    text(i, max(sc[ord[i], ], na.rm = TRUE) * 1.03, qt, cex = 0.68, col = if (qv[ord[i]] < 0.05) "black" else "#777777")
  }
  axis(1, at = x, labels = FALSE, cex.axis = 0.8)
  for (i in x) mtext(ord[i], side = 1, line = 0.9, at = i, las = 2, cex = 0.7, col = if (ord[i] %in% NAME) "black" else "#8c8c8c")
  axis(2, las = 1); box(bty = "l")
  title(ylab = "MCP-counter abundance score (log2 units)", cex.lab = 0.9)
  legend("topleft", legend = c("non-failing (n = 136)", "HF (n = 177)"), fill = c(adjustcolor(GREY, 0.6), adjustcolor(HFcol, 0.9)), border = c(GREY, HFcol), bty = "n", cex = 0.75)
})
save_panel("Figure6B_EPIC.png", 3.6, 5.2, {
  par(mar = c(6.5, 4.6, 2.6, 1), mgp = c(2.6, 0.6, 0), cex = 1)
  lab <- c(CAFs = "Fibroblasts (CAFs)", CD4_Tcells = "CD4+ T cells", CD8_Tcells = "CD8+ T cells", Bcells = "B cells", otherCells = "Other cells")
  mH <- ep$median_HF; mN <- ep$median_NF; x <- seq_len(nrow(ep)); w <- 0.36
  plot(NA, xlim = c(0.5, nrow(ep) + 0.5), ylim = c(0, max(mH, mN) * 1.14), axes = FALSE, xlab = "", ylab = "")
  rect(x - w, 0, x, mN, col = adjustcolor(GREY, 0.6), border = GREY); rect(x, 0, x + w, mH, col = adjustcolor(HFcol, 0.9), border = HFcol)
  st <- ifelse(grepl("<", ep$P_BH), "***", ifelse(ep$qv < 0.001, "***", ifelse(ep$qv < 0.05, "*", "n.s.")))
  text(x + w / 2, pmax(mH, mN) + max(mH, mN) * 0.012, st, cex = 0.75)
  axis(1, at = x + w / 2, labels = ifelse(ep$cell %in% names(lab), lab[ep$cell], ep$cell), las = 2, cex.axis = 0.8)
  axis(2, las = 1); box(bty = "l"); title(ylab = "EPIC fraction (median)", cex.lab = 0.9)
  legend("topright", legend = c("non-failing", "HF"), fill = c(adjustcolor(GREY, 0.6), adjustcolor(HFcol, 0.9)), border = c(GREY, HFcol), bty = "n", cex = 0.75)
  text(0.6, 0.50, "n.s. = q >= 0.05; otherwise q < 0.05", adj = c(0, 0.5), cex = 0.7, col = "#444444")
})
mcp_dir <- ifelse(apply(sc[, hf], 1, median, na.rm = TRUE) > apply(sc[, nf], 1, median, na.rm = TRUE), "+", "-")
ep_dir <- setNames(ifelse(ep$median_HF > ep$median_NF, "+", "-"), ep$cell); ep_q <- setNames(ep$qv, ep$cell)
rowsC <- list(c("Fibroblasts", "Fibroblasts", "CAFs", NA), c("T cells", "T cells", "CD4_Tcells", "up|naive T"), c("B cells", "B lineage", "Bcells", "up|naive B"),
              c("Macrophages / monocytes", "Monocytic lineage", "Macrophages", NA), c("Neutrophils", "Neutrophils", NA, "down|neutrophils"),
              c("Endothelial cells", "Endothelial cells", "Endothelial", NA), c("NK cells", "NK cells", "NKcells", NA))
save_panel("Figure6C_direction.png", 3.9, 5.2, {
  par(mar = c(4.6, 0.5, 2.6, 0.5), xpd = NA, cex = 1)
  n <- length(rowsC); plot(NA, xlim = c(0, 1), ylim = c(-2.0, n + 0.3), axes = FALSE, xlab = "", ylab = "")
  text(c(0.52, 0.71, 0.905), n + 0.05, c("MCP-counter", "EPIC", "CIBERSORT"), font = 2, cex = 0.8)
  tri <- function(x, y, up, col, sx = 0.011, sy = 0.26) { ys <- if (up) c(y - sy, y + sy, y - sy) else c(y + sy, y - sy, y + sy); polygon(c(x - sx, x, x + sx), ys, col = col, border = col) }
  for (i in seq_len(n)) {
    r <- rowsC[[i]]; yy <- n - i
    text(0.02, yy, r[1], adj = c(0, 0.5), cex = 0.85)
    qm <- qv[[r[2]]]; tri(0.56, yy, mcp_dir[[r[2]]] == "+", if (qm < 0.05) (if (mcp_dir[[r[2]]] == "+") RED else BLUE) else "#999999")
    if (is.na(r[3])) text(0.72, yy, "-", cex = 1.0, col = "#999999")
    else tri(0.72, yy, ep_dir[[r[3]]] == "+", if (ep_q[[r[3]]] < 0.05) (if (ep_dir[[r[3]]] == "+") RED else BLUE) else "#999999")
    if (is.na(r[4])) text(0.90, yy, "-", cex = 1.0, col = "#999999")
    else { cb <- strsplit(r[4], "|", fixed = TRUE)[[1]]; tri(0.868, yy, cb[1] == "up", "#777777", sx = 0.008, sy = 0.17); text(0.882, yy, cb[2], adj = c(0, 0.5), cex = 0.72, col = "#777777") }
  }
  tri(0.36, -0.7, TRUE, "#333333", sx = 0.008, sy = 0.15); tri(0.62, -0.7, FALSE, "#333333", sx = 0.008, sy = 0.15)
  text(0.378, -0.7, "higher in HF", adj = c(0, 0.5), cex = 0.7); text(0.638, -0.7, "lower in HF", adj = c(0, 0.5), cex = 0.7)
  text(0.52, -1.2, "coloured: q < 0.05; grey: not significant; - : not quantified", cex = 0.62)
  text(0.52, -1.7, "CIBERSORT: exploratory subset fractions (Supplementary Table S6a)", cex = 0.62, col = "#444444")
})
cat("done: panels written to", normalizePath(O), "\n")

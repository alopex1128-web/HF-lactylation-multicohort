# 18_bulk_adjusted_sensitivity.R | Etiology-specific nested cross-validation; donor-inflammation and immune-composition sensitivity of the 56 DLRGs
# Part of the re-check analysis of the manuscript (December 2026). Provenance: new script; nested cross-validation identical to script 12.
# Inputs: GEO_data/output/GSE57338_processed.rds (script 01), inputs/lrg_list_Li332.txt, output/fullcohort_dlrg_exact.txt (script 12),
#        output/donor_inflammation_scores.csv (script 04), inputs/cibersort_fractions_S2a.csv (CIBERSORT fractions of Table S2a, script of the original pipeline),
#        output/P4_sc_hf_vs_nf.csv (script 05)
# Outputs: output/etiology_specific_nested_cv.csv (Table S26a), output/dlrg_adjusted_de_vs_single_nucleus.csv (Table S26b)
# Runtime: about 3 minutes; internet access required: No
# Re-check analyses requested in the fifth review round: etiology-specific nested CV, and donor-inflammation- and
# composition-adjusted differential expression of the 56 DLRGs, compared with the cardiomyocyte single-nucleus estimates.
suppressPackageStartupMessages({library(limma); library(glmnet); library(pROC)})
dir.create("output", showWarnings = FALSE)
x <- readRDS("GEO_data/output/GSE57338_processed.rds"); mat <- as.matrix(x$expr); rownames(mat) <- toupper(rownames(mat)); g <- rownames(mat)
y <- as.integer(x$group == "HF"); et <- x$etiology
lrg <- unique(toupper(trimws(readLines("inputs/lrg_list_Li332.txt", warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
dlrg <- readLines("output/fullcohort_dlrg_exact.txt"); dlrg <- toupper(dlrg[nzchar(dlrg)])
cat("DLRGs:", length(dlrg), "| etiology:", paste(names(table(et)), table(et), collapse = ", "), "\n")
# ---- 1. etiology-specific nested CV (same design as script 12) ----
fit_lasso <- function(xx, yy, seed) { set.seed(seed); cvfit <- cv.glmnet(xx, yy, family = "binomial", alpha = 1, nfolds = 10, type.measure = "auc")
  s <- cvfit$lambda.1se; co <- as.matrix(coef(cvfit, s = s)); if (sum(co[, 1] != 0) - 1 == 0) { s <- cvfit$lambda.min; co <- as.matrix(coef(cvfit, s = s)) }; list(cvfit = cvfit, s = s) }
ncv <- function(idx) { yy <- y[idx]; mm <- mat[, idx]; set.seed(42); folds <- sample(rep(1:10, length.out = length(idx))); pred <- rep(NA_real_, length(idx)); nd <- integer(10)
  for (k in 1:10) { tr <- folds != k; yk <- yy[tr]; fit <- eBayes(lmFit(mm[, tr, drop = FALSE], model.matrix(~ yk))); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    d <- g[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.2 & g %in% lrg]; nd[k] <- length(d); if (length(d) < 2) next
    fk <- fit_lasso(t(mm[d, tr, drop = FALSE]), yk, 2000 + k); pred[!tr] <- as.numeric(predict(fk$cvfit, newx = t(mm[d, !tr, drop = FALSE]), s = fk$s, type = "response")) }
  data.frame(n_cases = sum(yy == 1), n_controls = sum(yy == 0), pooled_auc = as.numeric(auc(yy, pred, quiet = TRUE)), ci = paste(round(as.numeric(ci.auc(yy, pred, method = "delong"))[c(1, 3)], 3), collapse = "-"), dlrg_min = min(nd), dlrg_max = max(nd)) }
res <- rbind(all_HF_vs_NF = ncv(seq_along(y)), DCM_only_vs_NF = ncv(which(et != "ischemic")), ICM_only_vs_NF = ncv(which(et != "idiopathic dilated CMP")))
print(res, digits = 4); write.csv(res, "output/etiology_specific_nested_cv.csv")
# ---- 2. adjusted differential expression ----
# The inflammatory score exists for the 136 donor hearts only, so the inflammation sensitivity is a comparison of HF
# against low-inflammation and against high-inflammation donors (median split), not a continuous covariate.
infl <- read.csv("output/donor_inflammation_scores.csv")
stopifnot(all(colnames(mat)[y == 0] %in% infl$sample), all(colnames(mat)[y == 1] %in% colnames(mat))); inf <- infl$inflammatory_score[match(colnames(mat), infl$sample)]
cib <- read.csv("inputs/cibersort_fractions_S2a.csv", check.names = FALSE)
cib <- cib[match(colnames(mat), cib$sample), ]; cm <- as.matrix(cib[, -1]); stopifnot(!anyNA(cm))
comp <- cbind(T = rowSums(cm[, c("T cells CD8", "T cells CD4 naive", "T cells CD4 memory resting", "T cells CD4 memory activated", "T cells follicular helper", "T cells regulatory (Tregs)", "T cells gamma delta")]),
              B_plasma = rowSums(cm[, c("B cells naive", "B cells memory", "Plasma cells")]), NK = cm[, "NK cells resting"] + cm[, "NK cells activated"],
              Myeloid = rowSums(cm[, c("Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2", "Dendritic cells resting", "Dendritic cells activated")]),
              Granulocytes = rowSums(cm[, c("Mast cells resting", "Mast cells activated", "Eosinophils", "Neutrophils")]))
comp <- comp[, setdiff(colnames(comp), "Granulocytes")]   # the five sums add to one; one is dropped for estimability
cat("CIBERSORT lineage sums, median:", round(apply(comp, 2, median), 3), "\n")
getfc <- function(idx, cov = NULL) { design <- if (is.null(cov)) model.matrix(~ y[idx]) else model.matrix(~ y[idx] + cov); fit <- eBayes(lmFit(mat[, idx, drop = FALSE], design)); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none"); tt[match(dlrg, rownames(tt)), c("logFC", "adj.P.Val")] }
u <- getfc(seq_along(y)); a_comp <- getfc(seq_along(y), comp)
lo <- which(y == 1 | (y == 0 & inf <= median(inf[!is.na(inf)]))); hi <- which(y == 1 | (y == 0 & inf > median(inf[!is.na(inf)])))
a_lo <- getfc(lo); a_hi <- getfc(hi)
sc <- read.csv("output/P4_sc_hf_vs_nf.csv"); scm <- sc[sc$cell_type == "Cardiomyocytes", ]; scm <- scm[match(dlrg, toupper(scm$gene)), ]
out <- data.frame(gene = dlrg, bulk_logFC = u$logFC, bulk_FDR = u$adj.P.Val, comp_adj_logFC = a_comp$logFC, comp_adj_FDR = a_comp$adj.P.Val,
                  vs_low_infl_logFC = a_lo$logFC, vs_low_infl_FDR = a_lo$adj.P.Val, vs_high_infl_logFC = a_hi$logFC, vs_high_infl_FDR = a_hi$adj.P.Val,
                  snRNA_CM_logFC = scm$log2FC_HF_vs_NF, snRNA_CM_FDR = scm$padj_BH)
out$snRNA_CM_testable <- !is.na(out$snRNA_CM_logFC)
n_t <- sum(out$snRNA_CM_testable)
cat(sprintf("\nConcordance of direction with the cardiomyocyte single-nucleus estimate (n = %d testable genes):\n", n_t))
for (m in c("bulk_logFC", "comp_adj_logFC", "vs_low_infl_logFC", "vs_high_infl_logFC")) cat(sprintf("  %-20s %d/%d (%.0f%%)\n", m, sum(sign(out[[m]][out$snRNA_CM_testable]) == sign(out$snRNA_CM_logFC[out$snRNA_CM_testable])), n_t, 100 * mean(sign(out[[m]][out$snRNA_CM_testable]) == sign(out$snRNA_CM_logFC[out$snRNA_CM_testable]))))
cat(sprintf("Of the %d DLRGs: significant (FDR < 0.05) unadjusted %d, after adjustment for immune composition %d, HF vs low-inflammation donors %d, HF vs high-inflammation donors %d\n", nrow(out), sum(out$bulk_FDR < 0.05), sum(out$comp_adj_FDR < 0.05), sum(out$vs_low_infl_FDR < 0.05), sum(out$vs_high_infl_FDR < 0.05)))
write.csv(out, "output/dlrg_adjusted_de_vs_single_nucleus.csv", row.names = FALSE); writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt"); cat("DONE\n")
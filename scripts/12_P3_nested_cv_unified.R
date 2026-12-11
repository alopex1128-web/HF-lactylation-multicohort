# ==============================================================================
# 12_P3_nested_cv_unified.R | Fully nested cross-validation of the model (differential-expression screening repeated within every training fold)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check; same design as the earlier nested cross-validation script of the authors' supplementary package, run on the matrix exported by script 11. The run reported in the manuscript used LIST_MODE = "exact" and the matrix of script 11 (output tag nestedCV_exact_M1matrix; pooled out-of-fold AUC 0.970).
# Inputs: data/gse57338_expr_sym_M1.csv.gz (script 11), data/group.txt, data/samples_order.txt, data/lrg_list_Li332.txt (all in inputs/)
# Outputs: output/: nestedCV_exact_M1matrix_predictions.csv, nestedCV_exact_M1matrix_fold_counts.csv (Table S19a, S19b), nestedCV_exact_M1matrix_bootstrap.csv (conditional bootstrap), per-fold gene lists
# Runtime: 10-20 min; internet access required: No
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# ==============================================================================
# ==============================================================================
# P3_nested_cv_unified.R: fully nested cross-validation with harmonized gene symbols
# ------------------------------------------------------------------------------
# Same design as the archived fully nested cross-validation (10 folds, seed 42, limma re-screening within the training folds,
# cv.glmnet with lambda.1se, AUC of the pooled held-out predictions), with two changes:
#   1. The gene list is output/lrg332_harmonized_union.txt (script 10) instead of the 300 exactly matched symbols.
#   2. The matrix data/gse57338_expr_sym.csv.gz is read directly.
# The script is run once with LIST_MODE = "exact" and once with "union"; both sets of results are kept.
# Script 10 is run first.
#
# Input (relative to the project folder set by DIR):
#   data/gse57338_expr_sym.csv.gz          expression matrix, 20254 genes x 313 samples
#   data/group.txt                         1 = HF, 0 = NF
#   data/samples_order.txt                 GSM identifiers (written to the prediction table)
#   data/lrg_list_Li332.txt                used with LIST_MODE = "exact"
#   output/lrg332_harmonized_union.txt     used with LIST_MODE = "union" (script 10)
# Requires: limma, glmnet, data.table, pROC
# Output: output/nestedCV_<mode>_predictions.csv, nestedCV_<mode>_fold_counts.csv, fold_<mode>_<k>_genes.txt
# ==============================================================================
suppressPackageStartupMessages({ library(limma); library(glmnet); library(data.table); library(pROC) })
DIR <- "."; OUT <- file.path(DIR, "output"); dir.create(OUT, showWarnings = FALSE)

LIST_MODE <- "exact"   # "exact" or "union"
# Matrix file: the archived matrix by default; after script 11 it can be set to "data/gse57338_expr_sym_M1.csv.gz"
MATRIX_FILE <- "data/gse57338_expr_sym_M1.csv.gz"
lfc_cut <- 0.2
set.seed(42)

if (!file.exists(file.path(DIR, MATRIX_FILE))) {
  cat(sprintf("%s not found; the archived matrix data/gse57338_expr_sym.csv.gz is used\n", MATRIX_FILE))
  MATRIX_FILE <- "data/gse57338_expr_sym.csv.gz"
}
d <- data.table::fread(file.path(DIR, MATRIX_FILE))
cat(sprintf("Matrix: %s\n", MATRIX_FILE))
y <- as.integer(readLines(file.path(DIR, "data/group.txt")))
gsm <- readLines(file.path(DIR, "data/samples_order.txt")); gsm <- gsm[nzchar(gsm)]
stopifnot(ncol(d) == 314, nrow(d) > 1000, length(y) == 313, length(gsm) == 313)
TAG <- paste0(LIST_MODE, ifelse(grepl("_M1", MATRIX_FILE), "_M1matrix", "_archive"))   # tag of the output file names
mat <- as.matrix(d[, -1]); rownames(mat) <- toupper(as.character(d[[1]])); colnames(mat) <- gsm

list_file <- if (LIST_MODE == "exact") file.path(DIR, "data/lrg_list_Li332.txt") else
                                   file.path(DIR, "output/lrg332_harmonized_union.txt")
if (!file.exists(list_file)) stop("Run script 10 first to generate the union list")
lrg <- unique(toupper(trimws(readLines(list_file, warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
cat(sprintf("List mode %s: %d symbols, %d matched in the matrix\n", LIST_MODE, length(lrg), sum(lrg %in% rownames(mat))))

folds <- sample(rep(1:10, length.out = 313))

fit_lasso <- function(x, yy, seed) {
  set.seed(seed)
  cvfit <- cv.glmnet(x, yy, family = "binomial", alpha = 1, nfolds = 10, type.measure = "auc")
  s <- cvfit$lambda.1se; co <- as.matrix(coef(cvfit, s = s))
  if (sum(co[, 1] != 0) - 1 == 0) { s <- cvfit$lambda.min; co <- as.matrix(coef(cvfit, s = s)) }
  list(cvfit = cvfit, s = s, co = co)
}

pred <- rep(NA_real_, 313); fold_genes <- list(); n_model <- integer(10); n_test <- integer(10)
for (k in 1:10) {
  tr <- folds != k; yk <- y[tr]
  fit <- limma::eBayes(limma::lmFit(mat[, tr, drop = FALSE], model.matrix(~ yk)))
  tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
  g <- rownames(mat)
  dlrg <- g[tt$adj.P.Val < 0.05 & abs(tt$logFC) > lfc_cut & g %in% lrg]
  fold_genes[[k]] <- dlrg
  fk <- fit_lasso(t(mat[dlrg, tr, drop = FALSE]), yk, 2000 + k)
  pred[!tr] <- as.numeric(predict(fk$cvfit, newx = t(mat[dlrg, !tr, drop = FALSE]), s = fk$s, type = "response"))
  n_model[k] <- sum(fk$co[, 1] != 0) - 1; n_test[k] <- sum(!tr)
  writeLines(dlrg, file.path(OUT, sprintf("fold_%s_%d_genes.txt", TAG, k)))
  cat(sprintf("fold %2d: DLRGs in the training folds = %2d | genes in the model = %2d | held-out samples = %d\n", k, length(dlrg), n_model[k], sum(!tr)))
}
auc <- as.numeric(pROC::auc(y, pred))
cat(sprintf("\nAUC of the pooled held-out predictions (fully nested, %s) = %.6f\n", TAG, auc))

# DLRGs screened on the full cohort (not within folds), for comparison with Table S1b
fit_full <- limma::eBayes(limma::lmFit(mat, model.matrix(~ y)))
tt_full <- limma::topTable(fit_full, coef = 2, number = Inf, sort.by = "none")
dlrg_full <- rownames(mat)[tt_full$adj.P.Val < 0.05 & abs(tt_full$logFC) > lfc_cut & rownames(mat) %in% lrg]
cat(sprintf("DLRGs screened on the full cohort (without sva, %s) = %d\n", TAG, length(dlrg_full)))
writeLines(dlrg_full, file.path(OUT, sprintf("fullcohort_dlrg_%s.txt", TAG)))

data.table::fwrite(data.table(gsm_id = gsm, fold = folds, y = y, pred = round(pred, 6)),
                   file.path(OUT, sprintf("nestedCV_%s_predictions.csv", TAG)))
data.table::fwrite(data.table(fold = 1:10, n_dlrg_screened = sapply(fold_genes, length),
                              n_model_genes = n_model, n_test = n_test),
                   file.path(OUT, sprintf("nestedCV_%s_fold_counts.csv", TAG)))
writeLines(c(sprintf("list_mode=%s", LIST_MODE), sprintf("pooled_auc=%.6f", auc),
             sprintf("fullcohort_dlrg=%d", length(dlrg_full)),
             capture.output(sessionInfo())),
           file.path(OUT, sprintf("nestedCV_%s_runlog.txt", TAG)))

# Conditional bootstrap of the pooled out-of-fold predictions: patients are resampled with replacement and the AUC is recomputed
# from the frozen predictions; no model is refitted (2,000 resamples, percentile interval).
set.seed(20261209)
pdat <- data.table::fread(file.path(OUT, sprintf("nestedCV_%s_predictions.csv", TAG)))
n <- nrow(pdat); b <- replicate(2000, { idx <- sample(n, replace = TRUE); if (length(unique(pdat$y[idx])) < 2) NA_real_ else as.numeric(auc(pdat$y[idx], pdat$pred[idx], quiet = TRUE)) })
bci <- quantile(b, c(0.025, 0.975), na.rm = TRUE)
cat(sprintf("bootstrap of frozen out-of-fold predictions (2000 patient resamples, percentile interval): %.4f to %.4f (%d valid resamples)\n", bci[1], bci[2], sum(!is.na(b))))
data.table::fwrite(data.frame(resample = 1:2000, auc = as.numeric(b)), file.path(OUT, sprintf("nestedCV_%s_bootstrap.csv", TAG)))
# 注：部分内容可能由AI生成

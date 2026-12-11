# ==============================================================================
# 23_sva_sensitivity.R | Sensitivity of the discovery-cohort results to adjustment for surrogate variables
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. The surrogate-variable procedure is the one of script 01 (v2.1):
# surrogate variables are estimated on the residuals of the group model and added to the design matrix. The nested
# cross-validation follows the design of script 12 (10 folds of seed 42; inner cross-validation seeds 2001 to 2010;
# screening and LASSO fit repeated inside every training fold); the surrogate variables enter only the screening step.
# Inputs (relative to the working directory set by DIR):
#   data/gse57338_expr_sym_M1.csv.gz   discovery matrix written by script 11 (preferred; the matrix of the primary analysis)
#   data/gse57338_expr_sym.csv.gz      archived matrix, used when the first file is absent
#   output/lrg332_harmonized_union.txt harmonized list (script 10; also searched in data/); data/lrg_list_Li332.txt is used when both are absent
#   data/group.txt, data/samples_order.txt
# Requires: limma, sva, glmnet, pROC, data.table
# Output: outputs/sva_sensitivity/ (Table S27, fold tables, run log)
# Runtime: about 10 to 30 minutes; internet access required: No
# ==============================================================================
DIR <- "."
OUT <- file.path(DIR, "outputs", "sva_sensitivity"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LFC <- 0.2
suppressPackageStartupMessages({ library(limma); library(sva); library(glmnet); library(pROC); library(data.table) })
M1 <- "data/gse57338_expr_sym_M1.csv.gz"; AR <- "data/gse57338_expr_sym.csv.gz"
MATRIX_FILE <- if (file.exists(file.path(DIR, M1))) M1 else AR
cat(sprintf("Matrix: %s%s\n", MATRIX_FILE, if (MATRIX_FILE == AR) "  (archived matrix; symbols matched through the harmonized union list)" else ""))
d <- fread(file.path(DIR, MATRIX_FILE))
y <- as.integer(readLines(file.path(DIR, "data/group.txt"))); gsm <- readLines(file.path(DIR, "data/samples_order.txt")); gsm <- gsm[nzchar(gsm)]
stopifnot(ncol(d) == 314, length(y) == 313, length(gsm) == 313)
mat <- as.matrix(d[, -1]); rownames(mat) <- toupper(as.character(d[[1]])); colnames(mat) <- gsm
lf <- file.path(DIR, "output/lrg332_harmonized_union.txt")
lf2 <- file.path(DIR, "data/lrg332_harmonized_union.txt"); lf3 <- file.path(DIR, "data/lrg_list_Li332.txt")
list_file <- if (file.exists(lf)) lf else if (file.exists(lf2)) lf2 else lf3
cat(sprintf("List file: %s\n", list_file))
lrg <- unique(toupper(trimws(readLines(list_file, warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
cat(sprintf("List symbols matched in the matrix: %d\n", sum(lrg %in% rownames(mat))))

# ---- 1. Surrogate variables of the full cohort -----------------------------------------------------
set.seed(2026)
design0 <- model.matrix(~ factor(ifelse(y == 1, "HF", "NF"), levels = c("NF", "HF")))
colnames(design0) <- c("NF", "HF")
fit0 <- lmFit(mat, design0); resid <- residuals(fit0, mat)
n.sv <- num.sv(resid, design0, method = "be"); n.sv <- min(n.sv, 15)
sv <- sva(resid, design0, n.sv = n.sv)$sv
sv_assoc <- data.table(SV = paste0("SV", 1:n.sv),
                       variance_explained_by_group = apply(sv, 2, function(v) summary(lm(v ~ factor(y)))$r.squared))
cat(sprintf("Surrogate variables estimated (method of Buja and Eyuboglu, at most 15): %d\n", n.sv))
print(sv_assoc)

screen <- function(expr, yy, use_sv) {
  design <- model.matrix(~ yy)
  if (use_sv) {
    f0 <- lmFit(expr, model.matrix(~ factor(ifelse(yy == 1, "HF", "NF"), levels = c("NF", "HF"))))
    r0 <- residuals(f0, expr); des0 <- model.matrix(~ factor(ifelse(yy == 1, "HF", "NF"), levels = c("NF", "HF")))
    k <- tryCatch(min(num.sv(r0, des0, method = "be"), 15), error = function(e) NA)
    s <- if (!is.na(k) && k >= 1) tryCatch(sva(r0, des0, n.sv = k)$sv, error = function(e) NULL) else NULL
    if (!is.null(s)) { colnames(s) <- paste0("SV", seq_len(ncol(s))); design <- cbind(design, s); attr(design, "n_sv") <- ncol(s) } else attr(design, "n_sv") <- 0L
  } else attr(design, "n_sv") <- 0L
  colnames(design)[2] <- "group"
  fit <- eBayes(lmFit(expr, design))
  tt <- topTable(fit, coef = "group", number = Inf, sort.by = "none")
  list(tt = tt, n_sv = attr(design, "n_sv"))
}
dlrg_of <- function(tt, genes) genes[tt$adj.P.Val < 0.05 & abs(tt$logFC) > LFC & genes %in% lrg]

r0 <- screen(mat, y, FALSE); r1 <- screen(mat, y, TRUE)
g <- rownames(mat)
b0 <- dlrg_of(r0$tt, g); b1 <- dlrg_of(r1$tt, g)
cat(sprintf("Full cohort, without surrogate variables: %d DLRGs\n", length(b0)))
cat(sprintf("Full cohort, with %d surrogate variables: %d DLRGs; shared %d; same direction among shared %.1f%%\n", r1$n_sv, length(b1),
            length(intersect(b0, b1)), 100 * mean(sign(r0$tt[intersect(b0, b1), "logFC"]) == sign(r1$tt[intersect(b0, b1), "logFC"]))))
tab <- data.table(gene = g[g %in% lrg], logFC_noSV = r0$tt$logFC[match(g[g %in% lrg], g)], FDR_noSV = r0$tt$adj.P.Val[match(g[g %in% lrg], g)],
                  logFC_withSV = r1$tt$logFC[match(g[g %in% lrg], g)], FDR_withSV = r1$tt$adj.P.Val[match(g[g %in% lrg], g)])
tab[, DLRG_noSV := !is.na(FDR_noSV) & FDR_noSV < 0.05 & abs(logFC_noSV) > LFC]
tab[, DLRG_withSV := !is.na(FDR_withSV) & FDR_withSV < 0.05 & abs(logFC_withSV) > LFC]
tab[, panel13 := gene %in% c("ARGLU1", "DDX17", "EIF4G1", "H2AZ1", "HLTF", "HMGN1", "HMGN2", "JMJD1C", "LSP1", "MBD2", "PPP1CC", "TPR", "WIZ")]
fwrite(tab, file.path(OUT, "Table_S27a_list_genes_with_and_without_SV.csv"))
fwrite(sv_assoc, file.path(OUT, "Table_S27b_surrogate_variables.csv"))
print(tab[panel13 == TRUE][order(-DLRG_withSV, FDR_withSV)][, .(gene, logFC_noSV = round(logFC_noSV, 3), FDR_noSV = signif(FDR_noSV, 2), logFC_withSV = round(logFC_withSV, 3), FDR_withSV = signif(FDR_withSV, 2))])

# ---- 2. Nested cross-validation: screening without and with surrogate variables ---------------------
set.seed(42); folds <- sample(rep(1:10, length.out = 313))
fit_lasso <- function(x, yy, seed) {
  set.seed(seed)
  cvfit <- cv.glmnet(x, yy, family = "binomial", alpha = 1, nfolds = 10, type.measure = "auc")
  s <- cvfit$lambda.1se; co <- as.matrix(coef(cvfit, s = s))
  if (sum(co[, 1] != 0) - 1 == 0) { s <- cvfit$lambda.min; co <- as.matrix(coef(cvfit, s = s)) }
  list(cvfit = cvfit, s = s, n = sum(co[, 1] != 0) - 1)
}
run_cv <- function(use_sv) {
  pred <- rep(NA_real_, 313); n_dl <- integer(10); n_m <- integer(10); n_sv_fold <- integer(10); genes <- list()
  for (k in 1:10) {
    tr <- folds != k; yk <- y[tr]
    sc <- screen(mat[, tr, drop = FALSE], yk, use_sv)
    dl <- dlrg_of(sc$tt, g); genes[[k]] <- dl; n_dl[k] <- length(dl); n_sv_fold[k] <- sc$n_sv
    f <- fit_lasso(t(mat[dl, tr, drop = FALSE]), yk, 2000 + k)
    pred[!tr] <- as.numeric(predict(f$cvfit, newx = t(mat[dl, !tr, drop = FALSE]), s = f$s, type = "response"))
    n_m[k] <- f$n
    cat(sprintf("  fold %2d: surrogate variables %2d | DLRGs screened %2d | genes in the model %2d\n", k, sc$n_sv, n_dl[k], n_m[k]))
  }
  list(auc = as.numeric(auc(y, pred, quiet = TRUE)), pred = pred, n_dl = n_dl, n_m = n_m, n_sv = n_sv_fold, genes = genes)
}
cat("\nNested cross-validation without surrogate variables\n"); c0 <- run_cv(FALSE)
cat("\nNested cross-validation with surrogate variables in the screening step\n"); c1 <- run_cv(TRUE)
cat(sprintf("\nPooled held-out AUC: without surrogate variables %.4f; with surrogate variables %.4f\n", c0$auc, c1$auc))
boots <- replicate(2000, { i <- sample(313, replace = TRUE); if (length(unique(y[i])) < 2) NA_real_ else as.numeric(auc(y[i], c1$pred[i], quiet = TRUE)) })
cat(sprintf("Bootstrap interval of the AUC with surrogate variables (2000 resamples of held-out predictions): %.4f to %.4f\n", quantile(boots, 0.025, na.rm = TRUE), quantile(boots, 0.975, na.rm = TRUE)))
sel <- table(factor(unlist(c1$genes), levels = g[g %in% lrg]))
fwrite(data.table(gene = names(sel), folds_screened_withSV = as.integer(sel), folds_screened_noSV = as.integer(table(factor(unlist(c0$genes), levels = g[g %in% lrg]))))[order(-folds_screened_withSV, gene)],
       file.path(OUT, "Table_S27d_gene_selection_per_fold.csv"))
fwrite(data.table(fold = 1:10, n_surrogate_variables = c1$n_sv, n_dlrg_screened_withSV = c1$n_dl, n_model_genes_withSV = c1$n_m,
                  n_dlrg_screened_noSV = c0$n_dl, n_model_genes_noSV = c0$n_m), file.path(OUT, "Table_S27c_nested_cv_folds.csv"))
fwrite(data.table(gsm_id = gsm, y = y, fold = folds, pred_noSV = round(c0$pred, 6), pred_withSV = round(c1$pred, 6)), file.path(OUT, "nested_cv_sva_predictions.csv"))
writeLines(c(sprintf("matrix=%s", MATRIX_FILE), sprintf("n_sv_full=%d", r1$n_sv), sprintf("dlrg_noSV=%d", length(b0)), sprintf("dlrg_withSV=%d", length(b1)),
             sprintf("auc_noSV=%.4f", c0$auc), sprintf("auc_withSV=%.4f", c1$auc), capture.output(sessionInfo())), file.path(OUT, "sva_sensitivity_runlog.txt"))
cat("done\n")

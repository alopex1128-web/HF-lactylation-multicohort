# =============================================================================
# 14_repeated_nested_cv.R | Fully nested cross-validation repeated with ten fold partitions
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check; same design as script 12, run for seeds 42 and 1 to 9.
# Inputs: GEO_data/output/GSE57338_processed.rds (script 01), inputs/lrg_list_Li332.txt
# Outputs: output/: repeated_nested_cv_summary.csv, _predictions.csv, _gene_frequency.csv, _fold_assignment.csv, _fold_genes.csv (Tables S19c to S19f), _bootstrap.csv (seed-42 conditional bootstrap)
# Runtime: about 5 minutes; internet access required: No
# Inline comments are in English; run log of 9 December 2026 in run_logs/.
# =============================================================================
# Repeated fully nested cross-validation (same design as script 12, 10 outer folds, limma re-screening in training folds,
# cv.glmnet lambda.1se with lambda.min fallback). Seeds: 42 (the run reported in the manuscript) and 1-9 (repeats).
suppressPackageStartupLibrary <- suppressPackageStartupMessages
suppressPackageStartupLibrary({library(limma); library(glmnet); library(pROC)})
dir.create("output", showWarnings = FALSE)
x <- readRDS("GEO_data/output/GSE57338_processed.rds")              # output of script 01
mat <- as.matrix(x$expr); rownames(mat) <- toupper(rownames(mat)); y <- as.integer(x$group == "HF")
lrg <- unique(toupper(trimws(readLines(if (file.exists("data/lrg_list_Li332.txt")) "data/lrg_list_Li332.txt" else "inputs/lrg_list_Li332.txt", warn = FALSE))))
lrg <- lrg[nzchar(lrg)]; g <- rownames(mat); lfc_cut <- 0.2
fit_lasso <- function(xx, yy, seed) { set.seed(seed)
  cvfit <- cv.glmnet(xx, yy, family = "binomial", alpha = 1, nfolds = 10, type.measure = "auc")
  s <- cvfit$lambda.1se; co <- as.matrix(coef(cvfit, s = s))
  if (sum(co[, 1] != 0) - 1 == 0) { s <- cvfit$lambda.min; co <- as.matrix(coef(cvfit, s = s)) }
  list(cvfit = cvfit, s = s, co = co) }
ncase_of <- function(sd, k) ncase_all[[paste(sd, k)]]; nctrl_of <- function(sd, k) nctrl_all[[paste(sd, k)]]
ncase_all <- list(); nctrl_all <- list()
res <- list(); foldmats <- list(); allpred <- matrix(NA_real_, 313, 10, dimnames = list(colnames(mat), paste0("seed", c(42, 1:9))))
sel <- list()
for (i in 1:10) { seed <- c(42, 1:9)[i]; set.seed(seed); folds <- sample(rep(1:10, length.out = 313))
  pred <- rep(NA_real_, 313); nd <- integer(10); nm <- integer(10); pa <- numeric(10); ncase <- integer(10); nctrl <- integer(10); foldid <- integer(313); foldid[] <- folds
  for (k in 1:10) { tr <- folds != k; yk <- y[tr]
    fit <- eBayes(lmFit(mat[, tr, drop = FALSE], model.matrix(~ yk))); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    dlrg <- g[tt$adj.P.Val < 0.05 & abs(tt$logFC) > lfc_cut & g %in% lrg]; nd[k] <- length(dlrg)
    fk <- fit_lasso(t(mat[dlrg, tr, drop = FALSE]), yk, seed * 1000 + k); nm[k] <- sum(fk$co[, 1] != 0) - 1
    pred[!tr] <- as.numeric(predict(fk$cvfit, newx = t(mat[dlrg, !tr, drop = FALSE]), s = fk$s, type = "response"))
    pa[k] <- as.numeric(auc(y[!tr], pred[!tr], quiet = TRUE)); ncase[k] <- sum(y[!tr]); nctrl[k] <- sum(!y[!tr])
    sel[[paste(seed, k)]] <- rownames(fk$co)[fk$co[, 1] != 0][-1] }
  for (k in 1:10) { ncase_all[[paste(seed, k)]] <- ncase[k]; nctrl_all[[paste(seed, k)]] <- nctrl[k] }
  allpred[, i] <- pred; foldmats[[i]] <- foldid; ci <- as.numeric(ci.auc(y, pred, method = "delong"))
  res[[i]] <- data.frame(seed = seed, min_case_per_fold = min(ncase), max_case_per_fold = max(ncase), min_control_per_fold = min(nctrl), max_control_per_fold = max(nctrl), pooled_auc = as.numeric(auc(y, pred, quiet = TRUE)), delong_lo = ci[1], delong_hi = ci[3],
                         min_fold_auc = min(pa), max_fold_auc = max(pa), dlrg_min = min(nd), dlrg_max = max(nd), model_min = min(nm), model_max = max(nm))
  cat(sprintf("seed %2d: pooled AUC %.4f (DeLong %.3f-%.3f) | fold AUC %.3f-%.3f | DLRG %d-%d | model genes %d-%d | %s\n",
      seed, res[[i]]$pooled_auc, ci[1], ci[3], min(pa), max(pa), min(nd), max(nd), min(nm), max(nm), format(Sys.time()))) }
out <- do.call(rbind, res); print(out, digits = 4)
# Conditional bootstrap of the seed-42 predictions: patients are resampled with replacement and the AUC is recomputed from the
# frozen out-of-fold predictions; no model is refitted.
set.seed(20261209); b <- replicate(2000, { idx <- sample(length(y), replace = TRUE); if (length(unique(y[idx])) < 2) NA_real_ else as.numeric(auc(y[idx], allpred[idx, 1], quiet = TRUE)) })
bci <- quantile(b, c(0.025, 0.975), na.rm = TRUE); out$bootstrap_lo <- NA_real_; out$bootstrap_hi <- NA_real_; out$bootstrap_lo[1] <- bci[1]; out$bootstrap_hi[1] <- bci[2]
cat(sprintf("bootstrap of frozen seed-42 predictions (2000 patient resamples, percentile interval): %.3f to %.3f (%d valid resamples)\n", bci[1], bci[2], sum(!is.na(b))))
write.csv(data.frame(resample = 1:2000, auc = as.numeric(b)), "output/repeated_nested_cv_bootstrap.csv", row.names = FALSE)
cat(sprintf("\nacross 10 partitionings: pooled AUC mean %.4f, SD %.4f, range %.4f-%.4f\n", mean(out$pooled_auc), sd(out$pooled_auc), min(out$pooled_auc), max(out$pooled_auc)))
tab <- tab <- table(unlist(sel)); freq <- data.frame(gene = names(tab), selection_frequency = as.numeric(tab) / 100); freq <- freq[order(-freq$selection_frequency, freq$gene), ]
cat("genes selected in at least 50% of the 100 training folds:\n"); print(freq[freq$selection_frequency >= 0.5, ], row.names = FALSE)
write.csv(out[, c("seed", "pooled_auc", "delong_lo", "delong_hi", "min_fold_auc", "max_fold_auc", "dlrg_min", "dlrg_max", "model_min", "model_max", "min_case_per_fold", "max_case_per_fold", "min_control_per_fold", "max_control_per_fold", "bootstrap_lo", "bootstrap_hi")], "output/repeated_nested_cv_summary.csv", row.names = FALSE)
write.csv(freq, "output/repeated_nested_cv_gene_frequency.csv", row.names = FALSE)
cat("\n"); cat(capture.output(sessionInfo()), sep = "\n")
write.csv(data.frame(gsm_id = rownames(allpred), allpred), "output/repeated_nested_cv_predictions.csv")
fm <- do.call(cbind, lapply(1:10, function(i) data.frame(fold = foldmats[[i]]))); names(fm) <- paste0("fold_seed", c(42, 1:9))
write.csv(data.frame(gsm_id = rownames(allpred), y = y, fm), "output/repeated_nested_cv_fold_assignment.csv", row.names = FALSE)
fl <- do.call(rbind, lapply(names(sel), function(k) { sp <- strsplit(k, " ")[[1]]; data.frame(seed = as.integer(sp[1]), fold = as.integer(sp[2]), n_case = ncase_of(as.integer(sp[1]), as.integer(sp[2])), n_control = nctrl_of(as.integer(sp[1]), as.integer(sp[2])), genes = paste(sel[[k]], collapse = ";")) }))
write.csv(fl, "output/repeated_nested_cv_fold_genes.csv", row.names = FALSE)
cat("DONE\n")

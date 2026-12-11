# 16_random_list_control.R | Random-list control of the nested cross-validation, matched design
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check (replaces the first version of 9 December 2026, which drew 332 genes from the whole matrix).
# Design: same as script 13 (10 outer folds, limma re-screening inside training folds, cv.glmnet lambda.1se with lambda.min fallback).
# Run 0 = the curated list (308 symbols present in the matrix); run 0.5 = the same with outer folds stratified by outcome;
# runs 1 to 40 = lists of 308 genes drawn without replacement from the matrix genes that are not in the curated list (seeds 5001 to 5040).
# Inputs: GEO_data/output/GSE57338_processed.rds (script 01), inputs/lrg_list_Li332.txt
# Outputs: output/random_list_control_matched.csv (Table S24), output/random_list_control_members.csv (Table S24b), console log
# Runtime: about 16 minutes; internet access required: No
# ==============================================================================
# Random-list control, matched design: lists of 308 genes (the number of curated symbols present in the matrix) drawn without
# replacement from the matrix genes that are NOT in the curated list; same outer folds and inner seeds as the curated run.
suppressPackageStartupMessages({library(limma); library(glmnet); library(pROC)})
dir.create("output", showWarnings = FALSE)
x <- readRDS("GEO_data/output/GSE57338_processed.rds"); mat <- as.matrix(x$expr); rownames(mat) <- toupper(rownames(mat)); y <- as.integer(x$group == "HF"); g <- rownames(mat)
lrg <- unique(toupper(trimws(readLines("inputs/lrg_list_Li332.txt", warn = FALSE)))); lrg <- lrg[nzchar(lrg)]; ml <- intersect(g, lrg); pool <- setdiff(g, ml)
cat("file rows:", length(readLines("inputs/lrg_list_Li332.txt")), "| unique symbols:", length(lrg), "| measurable:", length(ml), "| pool:", length(pool), "\n")
fit_lasso <- function(xx, yy, seed) { set.seed(seed); cvfit <- cv.glmnet(xx, yy, family = "binomial", alpha = 1, nfolds = 10, type.measure = "auc")
  s <- cvfit$lambda.1se; co <- as.matrix(coef(cvfit, s = s)); if (sum(co[, 1] != 0) - 1 == 0) { s <- cvfit$lambda.min; co <- as.matrix(coef(cvfit, s = s)) }; list(cvfit = cvfit, s = s) }
run <- function(listg, seed0 = 42, strat = FALSE) { set.seed(seed0)
  if (strat) { folds <- integer(313); for (v in 0:1) { i <- which(y == v); folds[i] <- sample(rep(1:10, length.out = length(i))) } } else folds <- sample(rep(1:10, length.out = 313))
  pred <- rep(NA_real_, 313); nd <- integer(10); fa <- numeric(10)
  for (k in 1:10) { tr <- folds != k; yk <- y[tr]; fit <- eBayes(lmFit(mat[, tr, drop = FALSE], model.matrix(~ yk))); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    d <- g[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.2 & g %in% listg]; nd[k] <- length(d)
    if (length(d) < 2) { pred[!tr] <- mean(yk); fa[k] <- 0.5; next }
    fk <- fit_lasso(t(mat[d, tr, drop = FALSE]), yk, seed0 * 1000 + k); pred[!tr] <- as.numeric(predict(fk$cvfit, newx = t(mat[d, !tr, drop = FALSE]), s = fk$s, type = "response"))
    fa[k] <- as.numeric(auc(y[!tr], pred[!tr], quiet = TRUE)) }
  data.frame(pooled_auc = as.numeric(auc(y, pred, quiet = TRUE)), dlrg_min = min(nd), dlrg_max = max(nd), fold_auc_min = min(fa), fold_auc_max = max(fa)) }
r0 <- run(ml); cat("curated list (measurable symbols):\n"); print(r0)
rs <- run(ml, strat = TRUE); cat("curated, outcome-stratified outer folds:\n"); print(rs)
res <- list(); mem <- list()
for (i in 1:40) { set.seed(5000 + i); rl <- sample(pool, length(ml)); r <- run(rl); res[[i]] <- cbind(run = i, n_list = length(rl), overlap_with_LRG = length(intersect(rl, lrg)), r); mem[[i]] <- data.frame(run = i, gene = rl)
  cat(sprintf("random list %2d: AUC %.4f | screened %d-%d | fold AUC %.3f-%.3f | %s\n", i, r$pooled_auc, r$dlrg_min, r$dlrg_max, r$fold_auc_min, r$fold_auc_max, format(Sys.time()))) }
out <- do.call(rbind, res); d <- out$pooled_auc - r0$pooled_auc
cat(sprintf("\n40 random lists of 308 non-LRG genes: AUC mean %.4f, SD %.4f, range %.4f-%.4f | lists with AUC >= curated: %d/40 | paired difference mean %.4f (range %.4f to %.4f)\n", mean(out$pooled_auc), sd(out$pooled_auc), min(out$pooled_auc), max(out$pooled_auc), sum(out$pooled_auc >= r0$pooled_auc), mean(d), min(d), max(d)))
dir.create("output", showWarnings = FALSE)
write.csv(rbind(cbind(run = 0, n_list = length(ml), overlap_with_LRG = length(ml), r0), cbind(run = 0.5, n_list = length(ml), overlap_with_LRG = length(ml), rs), out), "output/random_list_control_matched.csv", row.names = FALSE)
write.csv(do.call(rbind, mem), "output/random_list_control_members.csv", row.names = FALSE); cat("DONE\n"); writeLines(capture.output(sessionInfo()), "output/random_list_control_sessionInfo.txt")

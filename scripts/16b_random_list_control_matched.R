# 16b_random_list_control_matched.R | Random-list control of the nested cross-validation matched for mean expression and variance
# Part of the re-check analysis of the manuscript (December 2026). Second control of script 16.
# Provenance: New script; same design as script 16 (seed 42 outer folds, inner seeds 42,001 to 42,010). Run 0 = the curated list,
# runs 1 to 200 = lists of 308 genes drawn without replacement from the same quintile strata of mean expression and variance as
# the curated genes (seeds 5001 to 5200). Each run is saved to output/partial_results.csv and output/partial_members.csv as soon
# as it finishes, so interrupted runs keep their results; the delivered table merges the runs of the two halves (1 to 100 and
# 101 to 200). For each list, the same screening-and-fitting step is also fitted on the full discovery cohort and scored in
# GSE5406 and in GSE116250 (dilated cardiomyopathy versus non-failing) with the list genes present in both cohorts.
# Inputs: GEO_data/output/GSE57338_processed.rds (script 01), the two validation rds, inputs/lrg_list_Li332.txt
# Outputs: output/partial_results.csv (Table S24c), output/partial_members.csv (Table S24d), console log
# Runtime: about 3 to 4 hours on two cores; internet access required: No
# ==============================================================================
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
lrg <- unique(toupper(trimws(readLines("inputs/lrg_list_Li332.txt", warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
ml <- intersect(g, lrg); pool <- setdiff(g, lrg); lfc_cut <- 0.2
mu <- rowMeans(mat); va <- apply(mat, 1, var)
br <- function(x, b) pmin(pmax(floor(rank(x, ties.method = "first") / length(x) * 5) + 1, 1), 5)
bm <- br(mu, 5); bv <- br(va, 5); bin <- paste0(bm, bv)
tb <- table(bin[g %in% ml]); cat("curated genes per mean x variance bin:
"); print(tb)
cat("pool genes per bin:
"); print(table(bin[g %in% pool]))
draw <- function(i) { set.seed(5000 + i); out <- character(0)
  for (b in names(tb)) { k <- tb[[b]]; cand <- g[g %in% pool & bin == b]; out <- c(out, if (length(cand) >= k) sample(cand, k) else cand) }
  if (length(out) < length(ml)) { left <- setdiff(g[g %in% pool], out); set.seed(7000 + i); out <- c(out, sample(left, length(ml) - length(out))) }
  out }
res <- list(); mem <- list(); dir.create("output", showWarnings = FALSE); dirout <- "output"; r0 <- run(ml)
# external validation: the same screening-and-fitting step is applied to the full discovery cohort, and the fitted model scores
# the validation cohort with the list genes present in both cohorts
d06 <- readRDS("GEO_data/output/GSE5406_processed.rds"); d62 <- readRDS("GEO_data/output/GSE116250_processed.rds")
ALIAS_TO_CURRENT <- c(H2AFZ = "H2AZ1", H2AZ = "H2AZ1", HIST1H1C = "H1-2", H1F2 = "H1-2", HIST1H2BD = "H2BC5", H2BFB = "H2BC5", HN1 = "JPT1", C16orf34 = "JPT2", HN1L = "JPT2", KIAA1426 = "JPT2", DDX39 = "DDX39A")
for (dd in list(d06, d62)) { rn <- toupper(rownames(dd$expr)); hit <- match(rn, toupper(names(ALIAS_TO_CURRENT))); rn[!is.na(hit)] <- unname(ALIAS_TO_CURRENT)[hit[!is.na(hit)]]; rownames(dd$expr) <- rn }
y06 <- as.integer(d06$group == "HF"); keep62 <- d62$group %in% c("DCM", "NF"); y62 <- as.integer(d62$group[keep62] == "DCM")
fit_full <- eBayes(lmFit(mat, model.matrix(~ y))); tt_full <- topTable(fit_full, coef = 2, number = Inf, sort.by = "none")
ext <- function(listg) { d <- g[tt_full$adj.P.Val < 0.05 & abs(tt_full$logFC) > lfc_cut & g %in% listg]
  sc <- function(expr) { h <- intersect(d, rownames(expr)); if (length(h) < 2) return(NA_real_)
    fk <- fit_lasso(t(mat[h, , drop = FALSE]), y, 2000); as.numeric(predict(fk$cvfit, newx = t(expr[h, , drop = FALSE]), s = fk$s, type = "response")) }
  c(as.numeric(auc(y06, sc(d06$expr), quiet = TRUE)), as.numeric(auc(y62, sc(d62$expr[, keep62, drop = FALSE]), quiet = TRUE)), length(d)) }
e0 <- ext(ml); cat(sprintf("curated: nested CV AUC %.4f | GSE5406 AUC %.4f | GSE116250 (DCM vs NF) AUC %.4f | screened %d\n", r0$pooled_auc, e0[1], e0[2], e0[3]))
for (i in 1:200) { rl <- draw(i); r <- run(rl); e <- ext(rl)
  res[[i]] <- cbind(run = i, n_list = length(rl), overlap_with_LRG = length(intersect(rl, lrg)), r, auc_GSE5406 = e[1], auc_GSE116250_DCM = e[2], screened_full = e[3]); mem[[i]] <- data.frame(run = i, gene = rl, bin = bin[match(rl, g)]); write.csv(do.call(rbind, res), file.path(dirout, "partial_results.csv"), row.names = FALSE); write.csv(do.call(rbind, mem), file.path(dirout, "partial_members.csv"), row.names = FALSE)
  if (i <= 3 || i %% 10 == 0) cat(sprintf("matched list %3d: nested AUC %.4f | GSE5406 %.4f | GSE116250 %.4f | %s\n", i, r$pooled_auc, e[1], e[2], format(Sys.time()))) }
out <- do.call(rbind, res)
summ <- function(v, c0) sprintf("mean %.4f, SD %.4f, range %.4f-%.4f, lists >= curated %.0f/N, paired diff mean %.4f (range %.4f to %.4f)", mean(v, na.rm = TRUE), sd(v, na.rm = TRUE), min(v, na.rm = TRUE), max(v, na.rm = TRUE), sum(v >= c0, na.rm = TRUE), mean(v - c0, na.rm = TRUE), min(v - c0, na.rm = TRUE), max(v - c0, na.rm = TRUE))
cat("\n200 expression- and variance-matched random lists\n  nested CV AUC:        ", summ(out$pooled_auc, r0$pooled_auc), "\n  GSE5406 AUC:         ", summ(out$auc_GSE5406, e0[1]), "\n  GSE116250 DCM AUC:   ", summ(out$auc_GSE116250_DCM, e0[2]), "\n", sep = "")
cat("NA external AUCs (fewer than two list genes shared):", sum(is.na(out$auc_GSE5406)), sum(is.na(out$auc_GSE116250_DCM)), "\n")
write.csv(rbind(cbind(run = 0, n_list = length(ml), overlap_with_LRG = length(ml), r0, auc_GSE5406 = e0[1], auc_GSE116250_DCM = e0[2], screened_full = e0[3]), out), file.path(dirout, "random_list_control_matched.csv"), row.names = FALSE)
write.csv(do.call(rbind, mem), file.path(dirout, "random_list_control_members.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(dirout, "random_list_control_matched_sessionInfo.txt")); cat("DONE\n")

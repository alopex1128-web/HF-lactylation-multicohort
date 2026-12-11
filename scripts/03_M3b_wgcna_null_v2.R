# ==============================================================================
# 03_M3b_wgcna_null_v2.R | Co-expression module enrichment of DLRGs against random and expression-matched nulls
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: New script written for the re-check. The input gene list of the null networks is de-duplicated, random nulls were increased from 20 to 60 re-runs, and a second null with genes matched to the added DLRGs in mean expression and variance was added.
# Inputs: output/ of script 01, lrg332.txt
# Outputs: output/: null distributions, DLRGs by stratum and module
# Runtime: 1-3 h; internet access required: No
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# M3b: module enrichment of DLRGs against nulls that respect how genes entered the network
# Run after M3 (needs module_assignment_all_genes.csv and the 01 v2 outputs). Part 1 takes seconds;
# Part 2 rebuilds the network B_RANDOM + B_MATCHED times (3-6 min each; 120 runs = overnight).
# Data loading and network parameters are copied unchanged from M3_wgcna_module_enrichment.R.
# ==============================================================================
rm(list = ls())
suppressPackageStartupMessages(library(WGCNA))
DIR <- "./GEO_data"                       # same as in M3
OUT <- file.path(DIR, "output")
RUN_FULL <- TRUE                          # FALSE = Part 1 only
B_RANDOM  <- 60                           # [v2] network re-runs with random non-DLRG genes (was 20; minimum attainable P = 1/(B+1))
B_MATCHED <- 60                           # [v2] network re-runs with expression/variance-matched non-DE genes
set.seed(2026)

need <- c(file.path(OUT, "GSE57338_processed.rds"), file.path(OUT, "GSE57338_HFvsNF_all.csv"),
          file.path(OUT, "LASSO_coefficients.csv"), file.path(DIR, "lrg332.txt"),
          file.path(OUT, "module_assignment_all_genes.csv"))
missf <- need[!file.exists(need)]
if (length(missf) > 0) stop("file(s) not found: ", paste(basename(missf), collapse = ", "))

d38  <- readRDS(need[1]); tt38 <- read.csv(need[2], check.names = FALSE)
co   <- read.csv(need[3]); sel <- as.character(co$gene)
lrg  <- unique(toupper(trimws(readLines(need[4], warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
gidcol <- if (".gid" %in% names(tt38)) ".gid" else names(tt38)[ncol(tt38)]
sig38 <- subset(tt38, adj.P.Val < 0.05 & abs(logFC) > 0.2)
genes56 <- as.character(sig38[[gidcol]]); genes56 <- genes56[toupper(genes56) %in% lrg]
mods <- read.csv(need[5], stringsAsFactors = FALSE)
moduleColors <- setNames(mods$module, mods$gene)

expr <- d38$expr; expr[expr < 1e-3 & expr > -1e-3] <- 0
madv <- apply(expr, 1, mad)
top5k <- names(sort(madv, decreasing = TRUE))[1:min(5000, nrow(expr))]
top5k <- intersect(top5k, names(moduleColors))        # genes removed by goodSamplesGenes are dropped

natural <- intersect(genes56, top5k)                  # DLRGs among the 5000 most variable genes
forced  <- setdiff(intersect(genes56, names(moduleColors)), top5k)   # DLRGs added by forced inclusion
poolNat <- setdiff(top5k, genes56)                    # like-for-like pool for the natural DLRGs
poolFor <- setdiff(setdiff(rownames(expr), top5k), genes56)         # eligible for forced inclusion
# [v2] matched pool: genes outside the top-5000 that are not differentially expressed (FDR >= 0.05) and are in the network;
# for each forced DLRG the 50 pool genes closest in mean expression and SD are the candidates (expression/variance matching).
gcol <- if (".gid" %in% names(tt38)) ".gid" else names(tt38)[ncol(tt38)]
de_genes <- as.character(tt38[[gcol]][tt38$adj.P.Val < 0.05])
# [v2.1] the network file only holds the top-5000 plus the forced DLRGs, so requiring "in the network" left this pool
# empty (the first matched run then failed). Candidates are all other genes of the expression matrix that are not
# differentially expressed.
poolMatch <- setdiff(setdiff(setdiff(rownames(expr), top5k), genes56), de_genes)
if (length(poolMatch) < 50) stop(sprintf("matched pool too small (%d genes)", length(poolMatch)))
mu <- rowMeans(expr); sdv <- apply(expr, 1, sd)
dmat <- outer(log1p(sdv[forced]), log1p(sdv[poolMatch]), "-")^2 + outer(log1p(mu[forced]), log1p(mu[poolMatch]), "-")^2
match_cands <- lapply(seq_len(nrow(dmat)), function(i) poolMatch[order(dmat[i, ])[1:min(50, length(poolMatch))]])
cat(sprintf("matched pool: %d non-DE genes outside the top-5000\n", length(poolMatch)))
cat(sprintf("DLRGs: %d natural, %d forced | pools: %d natural, %d forced-eligible\n",
            length(natural), length(forced), length(poolNat), length(poolFor)))

# ---- Part 1: stratum split and like-for-like null for the natural DLRGs -------------------------
strat <- as.data.frame(table(stratum = c(rep("natural", length(natural)), rep("forced", length(forced))),
                             module = c(moduleColors[natural], moduleColors[forced])))
write.csv(strat, file.path(OUT, "M3b_DLRG_by_stratum_and_module.csv"), row.names = FALSE)
print(table(stratum = c(rep("natural", length(natural)), rep("forced", length(forced))),
            green = c(moduleColors[natural], moduleColors[forced]) == "green"))

B <- 10000
cnt <- function(genes, m) sum(moduleColors[genes] == m)
null_counts <- function(pool, n, target_genes) {      # target_genes: modules whose counts are recorded
  tg <- unique(moduleColors[target_genes]); tg <- tg[tg != "grey"]
  out <- matrix(0L, B, length(tg), dimnames = list(NULL, tg))
  for (b in 1:B) { g <- sample(pool, n); out[b, ] <- vapply(tg, function(m) sum(moduleColors[g] == m), 0L) }
  list(mat = out, obs = vapply(tg, function(m) cnt(target_genes, m), 0L))
}
resN <- null_counts(poolNat, length(natural), natural)
empP <- function(v, obs) (1 + sum(v >= obs)) / (1 + length(v))
p1 <- data.frame(stratum = "natural", module = colnames(resN$mat), n_stratum = length(natural),
                 observed = resN$obs, null_mean = round(colMeans(resN$mat), 2),
                 null_sd = round(apply(resN$mat, 2, sd), 2),
                 empirical_P = vapply(seq_along(resN$obs), function(j) empP(resN$mat[, j], resN$obs[j]), 1))
# Fisher test restricted to the natural DLRGs (universe = top-5000 network genes)
fisherRow <- function(m) {
  a <- cnt(natural, m); b <- length(natural) - a
  c2 <- sum(moduleColors[top5k] == m) - a; d <- length(top5k) - a - b - c2
  ft <- fisher.test(matrix(c(a, b, c2, d), 2, 2), alternative = "greater")
  c(fisher_OR = unname(ft$estimate), fisher_P = ft$p.value)
}
f1 <- t(vapply(as.character(p1$module), function(m) fisherRow(m), numeric(2)))
p1 <- cbind(p1, round(f1, 4))
print(p1)
write.csv(p1, file.path(OUT, "M3b_part1_natural_null.csv"), row.names = FALSE)

# ---- Part 2: matched null for forced inclusion ----------------------------------------------------
# Each run replaces the forced DLRGs by the same number of random non-DLRG genes from outside the
# top-5000, rebuilds the network with the M3 parameters, and counts where those genes land.
if (RUN_FULL) {
  datExpr0 <- t(expr[unique(c(top5k, natural, forced)), ])   # [v2] unique(): the natural DLRGs are already in top5k
  sft <- pickSoftThreshold(datExpr0, powerVector = 1:20, networkType = "signed", verbose = 0)
  pt <- sft$fitIndices; ok <- pt$SFT.R.sq >= 0.85
  softPower <- if (any(ok)) pt$Power[which(ok)[1]] else 6
  cat(sprintf("soft threshold power = %d (as in M3)\n", softPower))
  anchor <- function(orig_module) {          # genes of an original module among the top-5000
    g <- names(moduleColors)[moduleColors == orig_module]; intersect(g, top5k) }
  anchors <- list(green = anchor("green"), blue = anchor("blue"))
  out <- data.frame(null_type = rep(c("random", "matched"), c(B_RANDOM, B_MATCHED)), run = seq_len(B_RANDOM + B_MATCHED),
                    power = integer(B_RANDOM + B_MATCHED), n_modules = integer(B_RANDOM + B_MATCHED),
                    forced_in_green = integer(B_RANDOM + B_MATCHED), forced_in_blue = integer(B_RANDOM + B_MATCHED),
                    forced_in_grey = integer(B_RANDOM + B_MATCHED), anchor_green_found = logical(B_RANDOM + B_MATCHED),
                    anchor_blue_found = logical(B_RANDOM + B_MATCHED))
  # [v2.1] resume: finished runs are saved after every run, so an interrupted or failed job continues where it stopped
  RUNS_FILE <- file.path(OUT, "M3b_part2_forced_null_runs.csv"); start_b <- 1
  if (file.exists(RUNS_FILE)) {
    done <- read.csv(RUNS_FILE, stringsAsFactors = FALSE)
    # [v3] repair a runs file written by v2: in those rows the first value is the run number instead of the
    # null type (null_type = run, run = power, power = n_modules, n_modules = green, green = blue, blue = grey,
    # forced_in_grey = anchor green found, anchor_green_found = anchor blue found).
    num <- suppressWarnings(as.integer(done$null_type)); sh <- !is.na(num)
    if (any(sh)) {
      x <- done[sh, ]
      rep <- list(null_type = ifelse(num[sh] <= B_RANDOM, "random", "matched"), run = num[sh], power = as.integer(x$run),
                  n_modules = as.integer(x$power), forced_in_green = as.integer(x$n_modules),
                  forced_in_blue = as.integer(x$forced_in_green), forced_in_grey = as.integer(x$forced_in_blue),
                  anchor_green_found = as.logical(x$forced_in_grey), anchor_blue_found = as.logical(x$anchor_green_found))
      for (j in names(done)) done[sh, j] <- rep[[j]]          # column by column: the mixed old file has inconsistent column types
      done$null_type <- as.character(done$null_type)
      cat(sprintf("repaired %d shifted rows of a v2 runs file\n", sum(sh)))
      write.csv(done, RUNS_FILE, row.names = FALSE)
    }
    done <- done[!is.na(done$power), ]
    n_done <- nrow(done)
    if (n_done > 0) { out[seq_len(n_done), names(done)] <- done; start_b <- n_done + 1
      for (j in grep("_found$", names(out))) out[[j]] <- as.logical(out[[j]])   # [v3] old files may store these columns as 0/1
      cat(sprintf("resuming after %d finished runs\n", n_done)) }
  }
  if (start_b > nrow(out)) cat("all network re-runs were already finished; only the summary is rebuilt\n") else   # [v3] avoids 121:120 running twice
  for (b in start_b:nrow(out)) {
    if (out$null_type[b] == "random") rf <- sample(poolFor, length(forced)) else
      rf <- vapply(match_cands, function(cand) cand[sample.int(length(cand), 1)], character(1))   # one matched gene per forced DLRG
    rf <- unique(rf)
    de <- t(expr[unique(c(top5k, natural, rf)), ])        # [v2] unique() (the old code entered the 25 natural DLRGs twice)
    gsg <- goodSamplesGenes(de, verbose = 0); if (!gsg$allOK) de <- de[gsg$goodSamples, gsg$goodGenes]
    net <- blockwiseModules(de, power = softPower, networkType = "signed", TOMType = "signed", corType = "bicor",
                            maxBlockSize = 6000, minModuleSize = 30, mergeCutHeight = 0.25, deepSplit = 2,
                            numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 0)
    mc <- labels2colors(net$colors); names(mc) <- colnames(de)
    pick <- function(a) { tb <- table(mc[intersect(a, names(mc))]); tb <- tb[names(tb) != "grey"]
      if (length(tb) == 0) NA_character_ else names(tb)[which.max(tb)] }
    mg <- pick(anchors$green); mb <- pick(anchors$blue)
    rf2 <- intersect(rf, names(mc))
    # [v3] values are assigned by column name. v2 wrote them without the first column (null_type), so that every
    # value of a run landed one column to the left (null_type = run number, run = power, ...) and the summary
    # counted no finished run. The runs themselves are unaffected; 03b repairs an existing runs file.
    out[b, names(out)] <- list(out$null_type[b], b, as.integer(softPower), length(unique(mc)),
                               sum(mc[rf2] == mg), sum(mc[rf2] == mb), sum(mc[rf2] == "grey"), !is.na(mg), !is.na(mb))
    cat(sprintf("run %d/%d (%s): modules %d | added genes in green %d, blue %d, grey %d\n",
                b, nrow(out), out$null_type[b], out$n_modules[b], out$forced_in_green[b], out$forced_in_blue[b], out$forced_in_grey[b]))
    write.csv(out[seq_len(b), ], RUNS_FILE, row.names = FALSE)   # [v2.1] saved after every run
  }
  write.csv(out, file.path(OUT, "M3b_part2_forced_null_runs.csv"), row.names = FALSE)
  # [v2] the two nulls are reported separately; BH is applied across the two modules within each null type
  p2 <- do.call(rbind, lapply(c("random", "matched"), function(nt) { o <- out[out$null_type == nt, ]
    data.frame(null_type = nt, module = c("green", "blue"), n_runs = nrow(o),
               observed_forced_DLRGs = c(cnt(forced, "green"), cnt(forced, "blue")),
               null_mean = c(mean(o$forced_in_green), mean(o$forced_in_blue)), null_sd = c(sd(o$forced_in_green), sd(o$forced_in_blue)),
               null_max = c(max(o$forced_in_green), max(o$forced_in_blue)),
               empirical_P = c(empP(o$forced_in_green, cnt(forced, "green")), empP(o$forced_in_blue, cnt(forced, "blue")))) }))
  p2$empirical_P_BH2 <- ave(p2$empirical_P, p2$null_type, FUN = function(p) p.adjust(p, "BH"))
  print(p2); write.csv(p2, file.path(OUT, "M3b_part2_forced_null.csv"), row.names = FALSE)
}
cat("M3b done\n")

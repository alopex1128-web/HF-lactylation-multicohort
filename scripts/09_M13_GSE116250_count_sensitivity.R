# ==============================================================================
# 09_M13_GSE116250_count_sensitivity.R | GSE116250 re-analysed from gene counts (recount3) instead of RPKM
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: New script written for the re-check; repeats differential expression, DLRG replication and model discrimination in GSE116250 from gene counts and compares the two routes. Version of 9 December 2026: base-pair coverage counts are converted to estimated read counts with compute_read_counts before limma-voom, and the overlap of differentially expressed genes uses the FDR on both sides.
# Inputs: output/ of scripts 01 and 02
# Outputs: output/: Table S23a-c
# Runtime: 5-10 min; internet access required: Yes (duffel.rail.bio)
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# M13_GSE116250_count_sensitivity.R | GSE116250 re-analysed from gene counts instead of RPKM
# ------------------------------------------------------------------------------
# Why: GSE116250 was analysed in the main pipeline from the log2 RPKM table of GEO with limma-trend, because the
#   GEO series matrix of this study carries no expression values (0 data rows) and the only processed file is
#   GSE116250_rpkm.txt.gz. A count-based pipeline (TMM + limma-voom) is the more standard route for RNA-seq, so this
#   script repeats the three GSE116250 analyses from raw gene counts and compares the two routes:
#     (1) differential expression, dilated (DCM) and ischemic (ICM) cardiomyopathy versus non-failing (NF);
#     (2) replication of the 56 discovery DLRGs in GSE116250;
#     (3) discrimination of the frozen 13-gene model in GSE116250.
#   The counts come from recount3, which re-processed the raw reads of SRA study SRP151309 (the same 64 samples)
#   uniformly with STAR and GENCODE v26; nothing is re-aligned here.
# Inputs: output/GSE116250_DCMvsNF_all.csv and output/GSE116250_ICMvsNF_all.csv (01, RPKM-based, for comparison),
#         output/GSE57338_DLRGs.csv (01), output/LASSO_coefficients.csv (02), lrg332.txt (DIR)
# Output: output/M13_GSE116250_count_summary.csv, M13_GSE116250_count_DLRG_replication.csv,
#         M13_GSE116250_count_model_AUC.csv, M13_GSE116250_count_DE_full.csv
# Runtime: 5-10 min; needs internet access to duffel.rail.bio (about 15 MB) and the packages
#          recount3, SummarizedExperiment, edgeR, limma, org.Hs.eg.db, pROC
#          (BiocManager::install(c("recount3", "edgeR")); install.packages("pROC"))
# Run the whole file (Source), not a selection.
# ==============================================================================
suppressPackageStartupMessages({ library(recount3); library(SummarizedExperiment); library(edgeR); library(limma); library(org.Hs.eg.db); library(pROC) })
DIR <- "./GEO_data"; OUT <- file.path(DIR, "output")
options(recount3_url = "https://duffel.rail.bio/recount3", timeout = 600)
need <- file.path(OUT, c("GSE116250_DCMvsNF_all.csv", "GSE116250_ICMvsNF_all.csv", "GSE57338_DLRGs.csv", "LASSO_coefficients.csv"))
missf <- need[!file.exists(need)]; if (length(missf)) stop("file(s) not found: ", paste(basename(missf), collapse = ", "))

# ---- 1. What GEO provides for GSE116250 (documentation of why the main pipeline used RPKM) -------------------
sm <- Sys.glob(file.path(DIR, "*GSE116250*series_matrix*"))
if (length(sm)) {
  l <- readLines(sm[1], warn = FALSE); beg <- grep("^!series_matrix_table_begin", l); end <- grep("^!series_matrix_table_end", l)
  cat(sprintf("GEO series matrix: %d data table(s); rows of data in the first table: %d (no expression values in the series matrix)\n",
              length(beg), if (length(beg)) max(0, end[1] - beg[1] - 1) else 0))
}

# ---- 2. Gene counts from recount3  [v2, 2026-12-09: compute_read_counts applied; overlap uses FDR on both sides] --------------------------------------------------------------------------
# The download is cached in the folder of the R session, so a second run does not download again.
ok <- tryCatch({
  rse <<- recount3::create_rse_manual(project = "SRP151309", project_home = "data_sources/sra", organism = "human"); TRUE
}, error = function(e) { cat("\nrecount3 download failed:", conditionMessage(e), "\nCheck the internet connection (duffel.rail.bio) and try again.\n"); FALSE })
if (!ok) {
  cat("Nothing else was changed; the RPKM-based results of the main pipeline are unaffected.\n")
} else {
cnt_bp <- assay(rse, "raw_counts")            # base-pair coverage sums (recount3), not read counts
cnt <- recount3::compute_read_counts(rse)       # [v2] estimated read counts: coverage / average read length (paired-end counted per read)
cat("library sizes before compute_read_counts (million):", paste(round(summary(colSums(cnt_bp)) / 1e6), collapse = " / "), "\n")
cat("library sizes after compute_read_counts (million reads):", paste(round(summary(colSums(cnt)) / 1e6), collapse = " / "), "\n")
title <- sub("[0-9]+$", "", as.character(colData(rse)$sra.sample_title))
group <- factor(ifelse(grepl("^NF", title), "NF", ifelse(grepl("^DCM", title), "DCM", ifelse(grepl("^ICM", title), "ICM", NA))), levels = c("NF", "DCM", "ICM"))
stopifnot(!anyNA(group))
cat("recount3 counts:", nrow(cnt), "genes x", ncol(cnt), "samples |", paste(names(table(group)), table(group), collapse = ", "), "\n")


# ---- 3. Ensembl to symbol; one row per gene (highest mean) ------------------------------------------------
ens <- sub("\\..*$", "", rownames(cnt))
map <- suppressWarnings(AnnotationDbi::select(org.Hs.eg.db, keys = unique(ens), keytype = "ENSEMBL", columns = "SYMBOL"))
map <- unique(map[!is.na(map$SYMBOL), ]); sym <- unname(map$SYMBOL)[match(ens, map$ENSEMBL)]
keep <- !is.na(sym); cnt <- cnt[keep, ]; sym <- sym[keep]
gm <- rowMeans(cnt); o <- order(-gm); cnt <- cnt[o, ]; sym <- sym[o]; dup <- duplicated(sym)
cnt <- cnt[!dup, ]; rownames(cnt) <- sym[!dup]
cat("genes with a gene symbol:", nrow(cnt), "\n")

# ---- 4. Count-based differential expression (TMM + limma-voom) -------------------------------------------
dge <- DGEList(counts = round(cnt)); keep <- filterByExpr(dge, group = group); dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
v <- voom(dge, model.matrix(~ group), plot = FALSE)
lcpm <- v$E                                   # log2 counts per million, TMM-normalized, on the tested genes
run_de <- function(case) {
  sel <- group %in% c("NF", case); g <- droplevels(group[sel])
  fit <- eBayes(lmFit(v[, sel], model.matrix(~ g)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none"); tt$gene <- rownames(tt); tt
}
deD <- run_de("DCM"); deI <- run_de("ICM")
write.csv(rbind(cbind(contrast = "DCM_vs_NF", deD), cbind(contrast = "ICM_vs_NF", deI)), file.path(OUT, "M13_GSE116250_count_DE_full.csv"), row.names = FALSE)
is_de <- function(p, lfc) p < 0.05 & abs(lfc) > 0.2

# ---- 5a. Differential expression: RPKM (main pipeline) versus counts --------------------------------------
gcol <- function(x) if (".gid" %in% names(x)) ".gid" else names(x)[ncol(x)]
rpkmD <- read.csv(need[1], check.names = FALSE); rpkmI <- read.csv(need[2], check.names = FALSE)
# The GSE116250 table of 01 carries the symbols of the array-free annotation as GEO provides them (previous HGNC symbols
# for some genes); the same symbol harmonisation as in 02 is applied so that every DLRG is found in both tables.
ALIAS_TO_CURRENT <- c(H2AFZ = "H2AZ1", H2AZ = "H2AZ1", HIST1H1C = "H1-2", H1F2 = "H1-2", HIST1H2BD = "H2BC5", H2BFB = "H2BC5",
                      HN1 = "JPT1", C16orf34 = "JPT2", HN1L = "JPT2", KIAA1426 = "JPT2", DDX39 = "DDX39A")
cur <- function(x) { x <- toupper(trimws(as.character(x))); hit <- x %in% names(ALIAS_TO_CURRENT); x[hit] <- unname(ALIAS_TO_CURRENT[x[hit]]); x }
rpkmD[[gcol(rpkmD)]] <- cur(rpkmD[[gcol(rpkmD)]]); rpkmI[[gcol(rpkmI)]] <- cur(rpkmI[[gcol(rpkmI)]])
rpkmD <- rpkmD[!duplicated(rpkmD[[gcol(rpkmD)]]), ]; rpkmI <- rpkmI[!duplicated(rpkmI[[gcol(rpkmI)]]), ]
cmp <- function(rp, dc, tag) {
  rp <- rp[!duplicated(rp[[gcol(rp)]]), ]; rownames(rp) <- toupper(rp[[gcol(rp)]])
  cn <- dc[match(rownames(rp), toupper(dc$gene)), ]
  common <- !is.na(cn$gene)
  data.frame(contrast = tag, genes_tested_RPKM = nrow(rp), genes_tested_counts = nrow(dc), genes_in_both = sum(common),
             DE_RPKM_limma_trend = sum(is_de(rp$adj.P.Val, rp$logFC)), DE_counts_limma_voom = sum(is_de(dc$adj.P.Val, dc$logFC)),
             DE_both = sum(common & is_de(rp$adj.P.Val, rp$logFC) & is_de(cn$adj.P.Val, cn$logFC), na.rm = TRUE),   # [v2] FDR on both sides
             DE_only_RPKM = sum(common & is_de(rp$adj.P.Val, rp$logFC) & !is_de(cn$adj.P.Val, cn$logFC), na.rm = TRUE),
             DE_only_counts = sum(common & !is_de(rp$adj.P.Val, rp$logFC) & is_de(cn$adj.P.Val, cn$logFC), na.rm = TRUE),
             same_direction_among_DE_both = round(mean(sign(rp$logFC[common & is_de(rp$adj.P.Val, rp$logFC) & is_de(cn$adj.P.Val, cn$logFC)]) ==
                                                    sign(cn$logFC[common & is_de(rp$adj.P.Val, rp$logFC) & is_de(cn$adj.P.Val, cn$logFC)]), na.rm = TRUE), 3),
             spearman_logFC_all_genes = round(cor(rp$logFC[common], cn$logFC[common], method = "spearman", use = "complete.obs"), 3))
}
cmpD <- cmp(rpkmD, deD, "DCM_vs_NF"); cmpI <- cmp(rpkmI, deI, "ICM_vs_NF")
print(rbind(cmpD, cmpI))

# ---- 5b. Replication of the 56 discovery DLRGs ------------------------------------------------------------
dl <- read.csv(need[3], check.names = FALSE)
disc_lfc <- setNames(dl$logFC, toupper(trimws(as.character(dl[[gcol(dl)]]))))      # discovery logFC by current symbol
genes56 <- names(disc_lfc)
disc_dir <- sign(disc_lfc[genes56])
rpD <- rpkmD; rpD$gene <- toupper(rpD[[gcol(rpkmD)]]); rpI <- rpkmI; rpI$gene <- toupper(rpI[[gcol(rpkmI)]])
rep_tab <- data.frame(gene = genes56, discovery_logFC = as.numeric(disc_lfc[genes56]))
for (x in c("DCM", "ICM")) {
  rp <- if (x == "DCM") rpD else rpI; dc <- if (x == "DCM") deD else deI
  rep_tab[[paste0("RPKM_", x, "_logFC")]]   <- rp$logFC[match(genes56, rp$gene)]
  rep_tab[[paste0("RPKM_", x, "_FDR")]]     <- rp$adj.P.Val[match(genes56, rp$gene)]
  rep_tab[[paste0("counts_", x, "_logFC")]] <- dc$logFC[match(genes56, toupper(dc$gene))]
  rep_tab[[paste0("counts_", x, "_FDR")]]   <- dc$adj.P.Val[match(genes56, toupper(dc$gene))]
}
# Replication as defined in 01: FDR < 0.05, |log2FC| > 0.2 and the same direction as in the discovery cohort.
# The columns ending in _sig_only drop the fold-change threshold and keep significance and direction.
rep <- function(fdr, lfc) !is.na(fdr) & fdr < 0.05 & abs(lfc) > 0.2 & sign(lfc) == disc_dir
rep_s <- function(fdr, lfc) !is.na(fdr) & fdr < 0.05 & sign(lfc) == disc_dir
for (x in c("DCM", "ICM")) for (m in c("RPKM", "counts")) {
  rep_tab[[paste0(m, "_", x, "_replicated")]] <- rep(rep_tab[[paste0(m, "_", x, "_FDR")]], rep_tab[[paste0(m, "_", x, "_logFC")]])
  rep_tab[[paste0(m, "_", x, "_sig_only")]]   <- rep_s(rep_tab[[paste0(m, "_", x, "_FDR")]], rep_tab[[paste0(m, "_", x, "_logFC")]])
}
write.csv(rep_tab, file.path(OUT, "M13_GSE116250_count_DLRG_replication.csv"), row.names = FALSE)

# ---- 5c. Frozen 13-gene model: score and AUC ---------------------------------------------------------------
co <- read.csv(need[4]); coefm <- setNames(co$coefficient, toupper(as.character(co$gene)))
hit <- intersect(names(coefm), rownames(lcpm)); stopifnot(length(hit) == nrow(co))
score <- as.numeric(colSums(lcpm[hit, , drop = FALSE] * coefm[hit]))
# the main pipeline scored the 13 genes as given (log2 scale); the same is done here on log2 CPM, and in addition on
# within-cohort standardized values, as a sensitivity scheme (the model itself was trained on log2 expression)
z <- t(scale(t(lcpm[hit, , drop = FALSE]))); score_z <- as.numeric(colSums(z * coefm[hit]))
is_case <- list(DCM = group == "DCM", ICM = group == "ICM", HF = group != "NF")
auc <- function(s, case) { cs <- is_case[[case]]; sel <- cs | group == "NF"
  as.numeric(pROC::auc(response = as.integer(cs[sel]), predictor = s[sel], quiet = TRUE, levels = c(0, 1), direction = "<")) }
auc_tab <- data.frame(cohort = "GSE116250", contrast = c("DCM_vs_NF", "ICM_vs_NF", "HF_vs_NF"),
  n_case = c(sum(is_case$DCM), sum(is_case$ICM), sum(is_case$HF)), n_NF = sum(group == "NF"),
  AUC_counts_log2CPM = c(auc(score, "DCM"), auc(score, "ICM"), auc(score, "HF")),
  AUC_counts_zscored = c(auc(score_z, "DCM"), auc(score_z, "ICM"), auc(score_z, "HF")))
auc_tab$AUC_RPKM_main_pipeline <- c(0.971, 0.901, 0.953)      # Table S17a / Figure 3B
print(auc_tab); write.csv(auc_tab, file.path(OUT, "M13_GSE116250_count_model_AUC.csv"), row.names = FALSE)

# ---- 6. Summary ------------------------------------------------------------------------------------------------
summ <- rbind(
  data.frame(item = "DE genes DCM vs NF (FDR < 0.05, |log2FC| > 0.2)", RPKM_limma_trend = cmpD$DE_RPKM_limma_trend, counts_limma_voom = cmpD$DE_counts_limma_voom),
  data.frame(item = "DE genes ICM vs NF", RPKM_limma_trend = cmpI$DE_RPKM_limma_trend, counts_limma_voom = cmpI$DE_counts_limma_voom),
  data.frame(item = "DLRGs replicating in DCM", RPKM_limma_trend = sum(rep_tab$RPKM_DCM_replicated), counts_limma_voom = sum(rep_tab$counts_DCM_replicated)),
  data.frame(item = "DLRGs replicating in ICM", RPKM_limma_trend = sum(rep_tab$RPKM_ICM_replicated), counts_limma_voom = sum(rep_tab$counts_ICM_replicated)),
  data.frame(item = "AUC DCM vs NF", RPKM_limma_trend = 0.971, counts_limma_voom = round(auc_tab$AUC_counts_log2CPM[1], 3)),
  data.frame(item = "AUC ICM vs NF", RPKM_limma_trend = 0.901, counts_limma_voom = round(auc_tab$AUC_counts_log2CPM[2], 3)),
  data.frame(item = "AUC HF vs NF", RPKM_limma_trend = 0.953, counts_limma_voom = round(auc_tab$AUC_counts_log2CPM[3], 3)))
print(summ); write.csv(summ, file.path(OUT, "M13_GSE116250_count_summary.csv"), row.names = FALSE)
cat("M13 done\n")
}

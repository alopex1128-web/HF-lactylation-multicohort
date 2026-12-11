# ==============================================================================
# 04_M12_donor_inflammation_v2.R | Donor inflammatory score and immune comparison against low-inflammation donors
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: Revised version of M12 of the main pipeline; the score initialisation that prevented the original script from producing results was corrected.
# Inputs: output/ of scripts 01 and of the immune scripts (CIBERSORT fractions, MCP-counter, EPIC), MCPcounter_genes.txt
# Outputs: output/: donor scores, Table S9, Figure S1
# Runtime: 1 min; internet access required: No
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# M12_donor_inflammation_v2.R | donor-inflammation sensitivity of the MCP-counter lineage scores
# ------------------------------------------------------------------------------
# Same design as the original M12 (v9.2, response R3): the 136 non-failing donors of GSE57338 are
# split at the median of a composite inflammatory score (mean of within-donor z-scores of IL1B, TNF, NFKB1)
# into high- and low-inflammation groups (68 each); (i) high vs low; (ii) HF vs low-inflammation donors.
# [v3] the scores are recomputed without the MCP-counter package (no internet access needed)
# [Fix in v2] the published copy of M12 initialized the score with NA and could not run; this version
#   starts from 0, writes the per-donor scores and the group membership, and redraws Figure S1.
# Inputs (from the 01 v2 and M5 outputs, same folder GEO_data/output):
#   GSE57338_processed.rds                      (01 v2: expr = genes x samples, group = HF/NF)
#   TableB_MCPcounter_10pop_scores.csv         (M5: MCP-counter 10 lineage scores, genes = lineages)
#   or mcp_lineage_scores.csv (same layout) if the file was renamed
# Outputs: S9_donor_inflammation.csv, donor_inflammation_scores.csv, FigureS1_donor_inflammation.png
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
# [v3.2] ggplot2 was never loaded (the original script stopped before the plotting block, so this was not visible)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("package 'ggplot2' is required for Figure S1: install.packages(\"ggplot2\")")
suppressPackageStartupMessages(library(ggplot2))
DIR <- "./GEO_data"; OUT <- file.path(DIR, "output")
d <- readRDS(file.path(OUT, "GSE57338_processed.rds"))
mcp_file <- file.path(OUT, "TableB_MCPcounter_10pop_scores.csv")
if (!file.exists(mcp_file)) mcp_file <- file.path(OUT, "mcp_lineage_scores.csv")
if (!file.exists(mcp_file)) {
  # [v3] No MCP-counter package and no internet access are needed. The published marker list of MCP-counter
  # (ebecht/MCPcounter, Signatures/genes.txt: 111 markers for 10 cell populations) is shipped next to this script
  # as MCPcounter_genes.txt, and the score is computed exactly as MCPcounter.estimate() does for HUGO symbols:
  # for every population, the mean of the log2 expression over its marker genes that are present in the matrix.
  sig_file <- c(file.path(dirname(DIR), "MCPcounter_genes.txt"), file.path(OUT, "MCPcounter_genes.txt"),
                file.path(getwd(), "MCPcounter_genes.txt"))
  sig_file <- sig_file[file.exists(sig_file)][1]
  if (is.na(sig_file)) stop("MCPcounter_genes.txt not found: put it in the same folder as this script (next to the GEO_data folder)")
  cat("MCP-counter score file not found -> computing the 10 lineage scores from GSE57338_processed.rds\n")
  sig <- fread(sig_file, header = FALSE, skip = 1, col.names = c("symbol", "population", "entrez", "ensembl"))
  mat0 <- as.matrix(d$expr)
  if (max(mat0, na.rm = TRUE) > 100) stop("the expression matrix does not look log2-transformed; MCP-counter needs log2 values")
  sc <- t(sapply(unique(sig$population), function(pop) {
    mk <- intersect(unique(sig$symbol[sig$population == pop]), rownames(mat0))
    if (length(mk) == 0) stop(sprintf("no marker gene of population '%s' found in the matrix", pop))
    colMeans(mat0[mk, , drop = FALSE], na.rm = TRUE)
  }))
  rownames(sc) <- unique(sig$population)
  mcp <- data.table(lineage = rownames(sc), as.data.table(sc))
  fwrite(mcp, file.path(OUT, "TableB_MCPcounter_10pop_scores.csv"))
  cat(sprintf("marker genes found: %d of %d\n", sum(sig$symbol %in% rownames(mat0)), nrow(sig)))
}
mcp <- fread(mcp_file)
mcpM <- as.matrix(mcp[, -1]); rownames(mcpM) <- mcp[[1]]
mat <- as.matrix(d$expr); grp <- d$group   # named vector: names = sample IDs (as saved by 01)
stopifnot(identical(names(grp), colnames(mat)))
stopifnot(all(colnames(mcpM) %in% names(grp)), sum(grp == "HF") == 177, sum(grp == "NF") == 136)

# ---- composite inflammatory score of the non-failing donors (mean of within-donor z-scores) ----
# [v2] infl starts at 0 (the published copy used NA and produced NA for every donor)
nf_cols <- names(grp)[grp == "NF"]
zscore <- function(x) (x - mean(x)) / sd(x)
infl <- setNames(rep(0, length(nf_cols)), nf_cols)
for (g in c("IL1B", "TNF", "NFKB1")) {
  if (!g %in% rownames(mat)) stop(sprintf("gene %s not in the expression matrix", g))
  infl <- infl + zscore(as.numeric(mat[g, nf_cols]))
}
infl <- infl / 3
med <- median(infl); hi <- names(infl)[infl > med]; lo <- names(infl)[infl <= med]
cat(sprintf("NF donors: %d high, %d low inflammation (median score %.3f)\n", length(hi), length(lo), med))
stopifnot(length(hi) + length(lo) == 136)
write.csv(data.frame(sample = nf_cols, group = d$group[nf_cols], inflammatory_score = as.numeric(infl),
                     split = ifelse(nf_cols %in% hi, "high", "low")),
          file.path(OUT, "donor_inflammation_scores.csv"), row.names = FALSE)

hf_names <- names(grp)[grp == "HF"]
p_hi_lo <- apply(mcpM, 1, function(r) wilcox.test(r[hi], r[lo])$p.value)
q_hi_lo <- p.adjust(p_hi_lo, "BH")
p_hf_lo <- apply(mcpM, 1, function(r) wilcox.test(r[hf_names], r[lo])$p.value)
q_hf_lo <- p.adjust(p_hf_lo, "BH")
out <- data.frame(lineage = rownames(mcpM),
                  median_lo = apply(mcpM[, lo], 1, median),
                  median_hi = apply(mcpM[, hi], 1, median),
                  median_HF = apply(mcpM[, hf_names], 1, median),
                  P_hi_vs_lo = p_hi_lo, q_hi_vs_lo = q_hi_lo,
                  P_HF_vs_lo = p_hf_lo, q_HF_vs_lo = q_hf_lo,
                  delta_HF_vs_allNF = apply(mcpM[, hf_names], 1, median) - apply(mcpM[, nf_cols], 1, median),
                  delta_HF_vs_lowNF = apply(mcpM[, hf_names], 1, median) - apply(mcpM[, lo], 1, median))
write.csv(out, file.path(OUT, "S9_donor_inflammation.csv"), row.names = FALSE)
print(out[, c("lineage", "median_HF", "median_hi", "median_lo", "q_hi_vs_lo", "q_HF_vs_lo")], row.names = FALSE)
# cross-check: the HF medians must equal the HF medians of Table S6b (same 177 samples)
cat("\nCompare median_HF above with Table S6b (they must be identical); report any difference.\n")

# ---- Figure S1: the four lineages discussed in the text ----
# [v3.1] the 10 x n score block is stacked into one column (the previous call spread it over n sample columns)
stack <- function(cols, lab) data.table(lineage = rep(rownames(mcpM), times = length(cols)), group = lab,
                                      score = as.vector(mcpM[, cols, drop = FALSE]))
long <- rbind(stack(hi, "High inflammation"), stack(lo, "Low inflammation"), stack(hf_names, "HF"))
long <- long[long$lineage %in% c("Neutrophils", "Monocytic lineage", "T cells", "Cytotoxic lymphocytes"), ]
long[, group := factor(group, levels = c("Low inflammation", "High inflammation", "HF"))]
# [v3.3] two-line axis labels (the one-line labels overlapped in the first rendering)
xlab <- c("Low inflammation" = "Low\ninflammation", "High inflammation" = "High\ninflammation", "HF" = "HF")
p <- ggplot(long, aes(group, score, fill = group)) + geom_boxplot(outlier.size = 0.4) + scale_x_discrete(labels = xlab) +
  facet_wrap(~ lineage, scales = "free_y", nrow = 1) + theme_bw(base_size = 9) +
  scale_fill_manual(values = c("#9ecae1", "#2171b5", "#b2182b")) + labs(x = NULL, y = "MCP-counter score") +
  theme(legend.position = "none")
ggsave(file.path(OUT, "FigureS1_donor_inflammation.png"), p, width = 10, height = 3, dpi = 300)
cat("M12 v2 done\n")

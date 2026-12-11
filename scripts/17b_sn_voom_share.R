# 17b_sn_voom_share.R | Pseudobulk limma-voom sensitivity analysis and cell-type count shares (8 cell-type files)
# Part of the re-check analysis of the manuscript (December 2026). Provenance: new script.
# Inputs: outputs/single_nucleus/pseudobulk/*_pseudobulk_counts.csv (script 17a; per-donor counts of the 56 DLRGs, all files
#         carry the same 56 gene columns and zero counts for genes missing from a file), outputs/single_nucleus/P4_sc_share_by_celltype.csv
#         and P4_sc_hf_vs_nf.csv (script 05, the primary single-nucleus analysis).
# Outputs: share_5_vs_6_cell_types.csv (Table S21g).
# Note (11 December 2026): part 2 below (voom on the 56 DLRGs only) is superseded by scripts 17c and 17d, which estimate the
#   mean-variance trend from all genes; Table S21f now comes from script 17d. Part 2 is kept for transparency only.
# 1. Pooled counts in non-failing hearts (donors with at least 20 nuclei). The published shares use the five files with the
#    full gene set (script 05); the mural-cell file covers 19 of the 56 DLRGs and is added only as a sensitivity analysis.
# 2. For each cell type with complete gene coverage, donor-level pseudobulk counts are analysed with limma-voom and, for comparison,
#    with a Wilcoxon test on log2(CPM + 1). The voom analysis is a sensitivity analysis of the primary Wilcoxon-based result.
suppressPackageStartupMessages({library(limma); library(edgeR)})
pb <- "outputs/single_nucleus/pseudobulk/"; dir.create("outputs/single_nucleus", showWarnings = FALSE)
cts <- c("Cardiomyocytes", "Fibroblasts", "Endothelial cells", "Macrophages", "Lymphocytes", "Neuronal cells", "Adipocytes", "Mural cells")
files <- c(Cardiomyocytes = "cardiomyocytes", Fibroblasts = "fibroblasts", `Endothelial cells` = "endothelial", Macrophages = "macrophages", Lymphocytes = "lymphocytes", `Neuronal cells` = "neuronal", Adipocytes = "adipocytes", `Mural cells` = "mural")
P <- lapply(files, function(f) read.csv(paste0(pb, f, "_pseudobulk_counts.csv"), check.names = FALSE))
panel13 <- c("ARGLU1", "DDX17", "EIF4G1", "H2AZ1", "HLTF", "HMGN1", "HMGN2", "JMJD1C", "LSP1", "MBD2", "PPP1CC", "TPR", "WIZ")
old <- read.csv("outputs/single_nucleus/P4_sc_share_by_celltype.csv")
pub <- read.csv("outputs/single_nucleus/P4_sc_hf_vs_nf.csv")
covered <- sapply(P, function(d) colSums(d[, -(1:4)]) > 0)           # genes with counts in a file
cat("DLRGs with counts per file:\n"); print(colSums(covered))
# ---- 1. pooled counts in non-failing hearts (donors with at least 20 nuclei) ----
nf <- lapply(P, function(d) d[d$disease == "normal" & d$n_nuclei >= 20, ])
cnt <- sapply(nf, function(d) colSums(d[, -(1:4)])); cnt[is.na(cnt)] <- 0
genes <- rownames(cnt); cat("genes:", length(genes), "| NF donors per type:", sapply(nf, nrow), "\n")
full <- c("Cardiomyocytes", "Fibroblasts", "Endothelial cells", "Lymphocytes", "Adipocytes")   # files with the full gene set
sh5 <- sweep(cnt[, full], 1, rowSums(cnt[, full]), "/")
sh6 <- sweep(cnt[, c(full, "Mural cells")], 1, rowSums(cnt[, c(full, "Mural cells")]), "/")   # mural file added (19 of the 56 DLRGs)
genes <- rownames(cnt)
o <- old[old$gene %in% genes, ]
m <- cbind(o, new5 = sh5[cbind(match(o$gene, genes), match(o$cell_type, full))])
cat(sprintf("Published shares recomputed from the pseudobulk counts (five files with the full gene set): max abs difference %.4f (gene %s, cell type %s), mean %.5f\n", max(abs(m$share - m$new5)), m$gene[which.max(abs(m$share - m$new5))], m$cell_type[which.max(abs(m$share - m$new5))], mean(abs(m$share - m$new5))))
long <- function(x) data.frame(gene = rep(rownames(x), ncol(x)), cell_type = rep(colnames(x), each = nrow(x)), share = as.vector(x))
l5 <- long(sh5); l6 <- long(sh6)
sh <- data.frame(gene = l5$gene, cell_type = l5$cell_type, share_5_complete_types = l5$share, share_6_with_mural = l6$share[match(paste(l5$gene, l5$cell_type), paste(l6$gene, l6$cell_type))], mural_gene_present = l5$gene %in% rownames(covered)[covered[, "Mural cells"]])
write.csv(sh, "outputs/single_nucleus/share_5_vs_6_cell_types.csv", row.names = FALSE)
cp <- sh[sh$cell_type == "Cardiomyocytes" & sh$gene %in% panel13, ]
cat(sprintf("Panel genes with a cardiomyocyte share of at least 50%%: five complete types %d/13 (range %.2f-%.2f), mural file added %d/13\n", sum(cp$share_5_complete_types >= 0.5), min(cp$share_5_complete_types), max(cp$share_5_complete_types), sum(cp$share_6_with_mural >= 0.5)))
cp2 <- cp[cp$mural_gene_present, ]; cat(sprintf("Cardiomyocyte share with the mural file added, panel genes with counts in that file: %s\n", paste(sprintf("%s %.2f -> %.2f", cp2$gene, cp2$share_5_complete_types, cp2$share_6_with_mural), collapse = "; ")))
# ---- 2. pseudobulk limma-voom compared with the Wilcoxon test ----
res <- list()
for (ct in c("Cardiomyocytes", "Fibroblasts", "Endothelial cells")) {
  d <- P[[ct]]; d <- d[d$n_nuclei >= 20 & d$disease %in% c("normal", "dilated cardiomyopathy"), ]; gs <- colnames(d)[-(1:4)][colSums(d[, -(1:4)]) > 0]
  y <- as.integer(d$disease == "dilated cardiomyopathy"); cat(sprintf("\n%s: DCM %d, NF %d donors, %d genes\n", ct, sum(y == 1), sum(y == 0), length(gs)))
  cts_mat <- t(as.matrix(d[, gs])); lib <- d$lib_size
  vo <- voom(cts_mat, model.matrix(~ y), lib.size = lib); fit <- eBayes(lmFit(vo, model.matrix(~ y)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")[gs, ]
  ln <- log2(t(t(cts_mat) / pmax(lib, 1) * 1e6) + 1)                  # log2(CPM + 1), the scale of script 05
  pv <- apply(ln, 1, function(v) suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value))
  pp <- pub[pub$cell_type == ct, ]; pp <- pp[match(gs, toupper(pp$gene)), ]
  o <- data.frame(gene = gs, cell_type = ct, logFC_voom = tt$logFC, P_BH_voom = tt$adj.P.Val, mean_diff_log2CPM = rowMeans(ln[, y == 1]) - rowMeans(ln[, y == 0]), P_BH_wilcox_recalc = p.adjust(pv, "BH"), P_BH_wilcox_published = pp$padj_BH, difference_published = pp$log2FC_HF_vs_NF)
  res[[ct]] <- o
  cat(sprintf("  DLRGs with FDR < 0.05: voom %d | Wilcoxon recomputed %d | Wilcoxon published %d | same sign voom vs Wilcoxon %d/%d | max |published - recomputed difference| %.4f\n", sum(o$P_BH_voom < 0.05), sum(o$P_BH_wilcox_recalc < 0.05), sum(o$P_BH_wilcox_published < 0.05, na.rm = TRUE), sum(sign(o$logFC_voom) == sign(o$mean_diff_log2CPM), na.rm = TRUE), sum(!is.na(o$P_BH_wilcox_published)), max(abs(o$difference_published - o$mean_diff_log2CPM), na.rm = TRUE)))   # the published column is named log2FC but holds the ln(CPM/100 + 1) difference
}
r <- do.call(rbind, res); write.csv(r, "outputs/single_nucleus/pseudobulk_voom_vs_wilcoxon.csv", row.names = FALSE)
c13 <- r[r$cell_type == "Cardiomyocytes" & r$gene %in% panel13, ]
cat(sprintf("\nCardiomyocytes, 13 panel genes: FDR < 0.05 in voom %d/13, in the published Wilcoxon test %d/13; same sign %d/13\n", sum(c13$P_BH_voom < 0.05), sum(c13$P_BH_wilcox_published < 0.05, na.rm = TRUE), sum(sign(c13$logFC_voom) == sign(c13$difference_published), na.rm = TRUE)))
writeLines(capture.output(sessionInfo()), "outputs/single_nucleus/sn_voom_sessionInfo.txt"); cat("DONE\n")

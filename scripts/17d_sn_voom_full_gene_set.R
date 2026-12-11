# 17d_sn_voom_full_gene_set.R | Pseudobulk limma-voom re-analysis with the mean-variance trend estimated from all genes
# Part of the re-check analysis of the manuscript (December 2026). Provenance: new script; it replaces the targeted-panel voom of
# script 17b (part 2), whose trend was estimated from the 56 DLRGs only. Part 1 of script 17b (count shares) is unaffected.
# Inputs: outputs/single_nucleus/pseudobulk_all_genes/<cell_type>_pseudobulk_all_genes.csv.gz (script 17c; counts of all genes,
#         one row per donor), inputs/dlrg56_symbols.txt (the 56 DLRGs)
# Output: outputs/single_nucleus/pseudobulk_voom_full_gene_set.csv (Table S21f), run log written by the caller
# Analysis unit: donor. In each cell type with a complete gene set, donors with at least 20 nuclei are compared (DCM versus
# non-failing). Genes are filtered with edgeR::filterByExpr on the full gene set, normalized by TMM, and modelled with
# limma-voom; the 56 DLRGs are then extracted. A Wilcoxon test on log2(CPM + 1), with library sizes from all genes, is run for
# comparison; it uses raw library sizes without TMM factors, i.e. the scale of the primary Wilcoxon test (script 05, Table S21c).
suppressPackageStartupMessages({library(limma); library(edgeR)})
pb <- "outputs/single_nucleus/pseudobulk_all_genes"
dlrg <- toupper(readLines("inputs/dlrg56_symbols.txt"))
panel13 <- c("ARGLU1","DDX17","EIF4G1","H2AZ1","HLTF","HMGN1","HMGN2","JMJD1C","LSP1","MBD2","PPP1CC","TPR","WIZ")
res <- list()
for (ct in c("cardiomyocytes", "fibroblasts", "endothelial")) {
  d <- read.csv(file.path(pb, paste0(ct, "_pseudobulk_all_genes.csv.gz")), check.names = FALSE)
  d <- d[d$n_nuclei >= 20 & d$disease %in% c("normal", "dilated cardiomyopathy"), ]
  y <- as.integer(d$disease == "dilated cardiomyopathy"); g <- t(as.matrix(d[, -(1:4)])); storage.mode(g) <- "integer"   # genes in rows, donors in columns
  colnames(g) <- toupper(colnames(g)); g <- g[, !duplicated(colnames(g))]
  keep <- filterByExpr(g, group = y)
  cat(sprintf("\n%s: DCM %d, NF %d donors; genes %d, kept by filterByExpr %d\n", ct, sum(y == 1), sum(y == 0), nrow(g), sum(keep)))
  ge <- DGEList(counts = g[keep, , drop = FALSE], lib.size = d$lib_size); ge <- calcNormFactors(ge)
  vo <- voom(ge, model.matrix(~ y), plot = FALSE); fit <- eBayes(lmFit(vo, model.matrix(~ y)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  cpm <- cpm(ge, log = TRUE, prior.count = 1)                         # log2(CPM + 1) with all-gene library sizes
  inlist <- intersect(dlrg, rownames(tt)); notest <- setdiff(dlrg, rownames(tt))
  ln <- log2(t(t(g[inlist, , drop = FALSE]) / pmax(d$lib_size, 1) * 1e6) + 1)   # log2(CPM + 1) with raw library sizes, no TMM factors: the scale of Table S21c
  pv <- apply(ln, 1, function(v) suppressWarnings(wilcox.test(v[y == 1], v[y == 0])$p.value))
  res[[ct]] <- data.frame(cell_type = ct, gene = inlist, logFC_voom = tt[inlist, "logFC"], P_voom = tt[inlist, "P.Value"], P_BH_voom_full = tt[inlist, "adj.P.Val"],
    mean_diff_log2CPM = rowMeans(ln[, y == 1, drop = FALSE]) - rowMeans(ln[, y == 0, drop = FALSE]), P_BH_wilcox_recalc = p.adjust(pv, "BH"),
    tested_in_voom = TRUE)
  if (length(notest)) res[[ct]] <- rbind(res[[ct]], data.frame(cell_type = ct, gene = notest, logFC_voom = NA, P_voom = NA, P_BH_voom_full = NA,
    mean_diff_log2CPM = NA, P_BH_wilcox_recalc = NA, tested_in_voom = FALSE))
  o <- res[[ct]]; o <- o[o$tested_in_voom, ]
  cat(sprintf("  DLRGs tested %d of 56 (removed by the expression filter: %s)\n  FDR < 0.05: voom full gene set %d | BH over the 56 tested DLRGs only: %d | Wilcoxon (all-gene library size) %d\n",
    nrow(o), paste(notest, collapse = ", "), sum(o$P_BH_voom_full < 0.05), sum(p.adjust(o$P_voom, "BH") < 0.05), sum(o$P_BH_wilcox_recalc < 0.05)))
  cp <- o[o$gene %in% panel13, ]
  cat(sprintf("  panel genes: voom significant %d/13 (%s); same sign as the Wilcoxon difference for all tested DLRGs in %d/%d\n", sum(cp$P_BH_voom_full < 0.05), paste(cp$gene[cp$P_BH_voom_full < 0.05], collapse = ", "), sum(sign(o$logFC_voom) == sign(o$mean_diff_log2CPM)), nrow(o)))
}
r <- do.call(rbind, res); write.csv(r, "outputs/single_nucleus/pseudobulk_voom_full_gene_set.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "outputs/single_nucleus/sn_voom_full_gene_set_sessionInfo.txt"); cat("\nDONE\n")

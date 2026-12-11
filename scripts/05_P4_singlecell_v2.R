# ==============================================================================
# 05_P4_singlecell_v2.R | Single-nucleus mapping of the 13-gene panel and the 56 DLRGs (Reichart et al. atlas)
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: Revised version of P4. Each donor contributes one pseudobulk sample per cell type (at least 20 nuclei), counts are normalised to CPM within cell type and donor, and a per-donor share sensitivity analysis was added. The h5ad files are read in pure R with hdf5r.
# Inputs: data/singlecell/ (seven h5ad files from CELLxGENE Discover, not included)
# Outputs: output/: mean expression, share by cell type, DCM vs non-failing tests, cell counts, Table S21a-d
# Runtime: 20-40 min; internet access required: No (after download)
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# P4_singlecell_reichart.R (v2, 2026-12-08: equal-donor share sensitivity; donors with any nuclei and donors meeting the 20-nucleus rule reported separately; all other logic unchanged).
# ------------------------------------------------------------------------------
# Data source and approach (2026-12-07):
#   The h5ad files of the public DCM/ACM heart cell atlas are read directly in R; no other software is required.
#   
# Data: Reichart et al. 2022, Science Advances, DCM/ACM heart cell atlas
#         https://www.cellxgene.cziscience.com/ (data set "DCM/ACM heart cell atlas")
#         The atlas is split into one file per cell type; each file carries a donor identifier and a disease group for every cell.
#         Disease group "normal" = non-failing hearts, "dilated cardiomyopathy" = dilated cardiomyopathy.
#         These two groups are compared as HF versus NF; ACM and non-compaction cardiomyopathy are not compared.
# What the script does:
#   1. For each cell-type file, the raw counts of the panel genes are extracted (cells are read in chunks to limit memory use).
#   2. Counts are summed per donor into pseudobulk samples (one sample per donor and cell type) and converted to CPM,
#      so that every donor has the same weight.
#   3. Mean expression of each gene in non-failing hearts and the share of each gene's counts by cell type.
#   4. HF (DCM) versus NF within each cell type: difference in the donor-level mean of log2(CPM + 1) and a Wilcoxon test.
# Before running:
#   (1) Install the package that reads h5ad files: install.packages("hdf5r")
#   (2) Download the data files into data/singlecell/ (create the folder if needed), using the file names in DATASETS below.
#       Download links are given for each data set. The files are large.
#       By default only the 7 files with use = TRUE are needed (about 6.4 GB in total, 3.2 GB for cardiomyocytes).
# Run with the working directory set to the project folder: source("R/P4_singlecell_reichart.R")
# Requires: hdf5r, data.table, Matrix, ggplot2
# Output (in output/):
#   P4_sc_cell_counts.csv        nuclei and donors per cell type and disease group
#   P4_sc_pseudobulk_cpm.csv     donor-level pseudobulk: cell_type, donor, disease, gene, cpm, n_cells
#   P4_sc_mean_expr.csv          mean expression of each gene by cell type in non-failing hearts (mean over donors of log1p(CP10K))
#   P4_sc_share_by_celltype.csv  share of each gene's counts by cell type in non-failing hearts
#   P4_sc_hf_vs_nf.csv           within each cell type: log2(CPM + 1) difference, number of donors, P value and FDR for HF versus NF
#   P4_sc_summary.txt            summary of the results
#   P4_sc_FigA_heatmap / FigB_share / FigC_hf_vs_nf as pdf and png
# Notes:
#   - The comparison is exploratory because the number of DCM donors is limited; the FDR is used for labels in the figures only.
#   - Shares are computed from raw counts and are not corrected for differences in nuclear RNA content between cell types;
#     they indicate the cell type in which most of a gene's transcripts are counted.
#   - The mural-cell file (5.9 GB) is not analysed by default (use = FALSE).
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(ggplot2) })
DIR <- "."                                   # project folder
OUT <- file.path(DIR, "output"); dir.create(OUT, showWarnings = FALSE)
# [v2.1] the seven data files (6.4 GB) were downloaded on 7 December into the 1206 folder; this script uses that folder
# when the files are not found next to the script, so nothing has to be downloaded or copied again.
SC_CANDIDATES <- c(file.path(DIR, "data", "singlecell"),
                   "<project folder>/data/singlecell")
need_files <- c("cardiomyocytes.h5ad", "fibroblasts.h5ad", "endothelial.h5ad", "macrophages.h5ad",
               "lymphocytes.h5ad", "neuronal.h5ad", "adipocytes.h5ad")
SC_DIR <- SC_CANDIDATES[which(vapply(SC_CANDIDATES, function(d) all(file.exists(file.path(d, need_files))), logical(1)))][1]
if (is.na(SC_DIR)) SC_DIR <- SC_CANDIDATES[1]
dir.create(SC_DIR, showWarnings = FALSE)
cat("single-cell data folder:", SC_DIR, "\n")

if (!requireNamespace("hdf5r", quietly = TRUE)) {
  install.packages("hdf5r")
  if (!requireNamespace("hdf5r", quietly = TRUE))
    stop("Package hdf5r is not installed. Run install.packages('hdf5r') and try again.")
}
suppressPackageStartupMessages(library(hdf5r))

# ---- 0. Parameters ---------------------------------------------------------------------
BASE <- "https://datasets.cellxgene.cziscience.com"
DATASETS <- data.table(
  cell_type = c("Cardiomyocytes", "Fibroblasts", "Endothelial cells", "Macrophages",
                "Lymphocytes", "Neuronal cells", "Adipocytes", "Mural cells"),
  file      = c("cardiomyocytes.h5ad", "fibroblasts.h5ad", "endothelial.h5ad", "macrophages.h5ad",
                "lymphocytes.h5ad", "neuronal.h5ad", "adipocytes.h5ad", "mural.h5ad"),
  id        = c("27fdbdf9-deae-4aed-bf7f-21964ee62137", "9b7c7203-91cd-4e87-aff7-92ed572307dc",
                "7206e56c-a6f9-45c9-a992-309ce1e7a1fa", "48b2a43b-b04c-41c6-b0a7-69b44502da35",
                "18111333-e7ce-4a19-91e5-913091edfe38", "73b3b585-499e-4336-9ff8-2913d106c8b4",
                "f8a5ecd6-51ef-4b31-a1fb-f0330ef3d1bd", "20080edf-b3c5-4d14-869b-706d702331e2"),
  size_gb   = c(3.19, 0.98, 1.00, 0.95, 0.07, 0.14, 0.03, 5.85),
  use       = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
DATASETS[, url := file.path(BASE, paste0(id, ".h5ad"))]
HF_LABEL <- "dilated cardiomyopathy"; NF_LABEL <- "normal"
MIN_CELLS_PER_DONOR <- 20      # donors with fewer nuclei in a cell type are not compared in that cell type
CHUNK <- 3000                  # number of cells read per chunk

# Gene panel: the 13 panel genes and the harmonized DLRG list (fullcohort_dlrg_exact.txt from P3;
# the 56 genes of Table S1b are used if that file is absent)
GENES_13 <- c("ARGLU1","DDX17","EIF4G1","H2AZ1","HLTF","HMGN1","HMGN2","JMJD1C","LSP1","MBD2","PPP1CC","TPR","WIZ")
f_exact <- file.path(OUT, "fullcohort_dlrg_exact.txt")
# [v2.1] the reference file of the submitted version is not part of this package, so the 56 genes of Table S1b are written
# out here as the fallback (same list as S1b_DLRGs_main_as_submitted.csv / GSE57338_DLRGs.csv of the 01 v2 run)
S1B_FALLBACK <- c("ACAT2","ALDH1A1","ARGLU1","BRD4","BZW1","CACYBP","CCT5","CDV3","DDX17","DDX21","DDX39A","DDX3X","EIF4G1","ENO1","FAM50A","G6PD","GATAD2A","H1-2","H2AZ1","H2BC5","HDGF","HLTF","HMGA1","HMGN1","HMGN2","HMGN3","HNRNPF","JMJD1C","JPT1","JPT2","LCP1","LSP1","MBD2","MBP","MTA2","NCDN","NOP2","NUDT5","PES1","PFKM","PFN1","PPIL4","PPM1G","PPP1CC","PRCC","PRDX1","PTBP1","S100A11","SH3GL1","STMN1","TKT","TPM4","TPR","WIZ","XRCC4","ZYX")
GENES_56 <- if (file.exists(f_exact)) readLines(f_exact) else S1B_FALLBACK
GENES <- sort(unique(trimws(toupper(c(GENES_13, GENES_56)))))
# Gene names in the data files are current symbols; H2AZ1 is called H2AFZ in these data
ALIAS <- c(H2AZ1 = "H2AFZ")

# ---- 1. Helper functions -----------------------------------------------------------------
# Reads one column of obs or var; categorical columns (gene names, donor identifiers) are decoded
read_col <- function(parent, col) {
  g <- parent[[col]]
  if (inherits(g, "H5Group")) {                       # categorical column
    cats <- g[["categories"]]$read(); codes <- g[["codes"]]$read()
    cats[codes + 1]
  } else g$read()
}

# Reads the CSR matrix in chunks of cells and keeps the target genes; returns list(counts = sparse matrix n_cells x n_genes, lib = total counts per cell)
extract_genes <- function(h5, genes) {
  X <- if ("raw" %in% h5$ls()$name) h5[["raw"]][["X"]] else h5[["X"]]
  v <- if ("raw" %in% h5$ls()$name) h5[["raw"]][["var"]] else h5[["var"]]
  fname <- toupper(as.character(read_col(v, "feature_name")))
  # Panel symbols are searched under their current and previous names (H2AZ1 -> H2AFZ) and matched to panel indices
  al <- ALIAS[genes]; al <- al[!is.na(al)]
  cand <- data.table(name = c(genes, unname(al)), g = c(seq_along(genes), match(names(al), genes)))
  m <- match(fname, cand$name)
  gene_rows <- which(!is.na(m))
  if (length(gene_rows) == 0) stop("No panel gene was found in this file")
  col_of <- cand$g[m[gene_rows]]                                   # panel index of this row
  key <- setNames(col_of, as.character(gene_rows - 1L))          # column indices start at 0 in HDF5

  ip <- X[["indptr"]]$read(); n_cells <- length(ip) - 1L
  nnz_per_cell <- diff(ip)
  blocks <- list(); lib <- numeric(n_cells)
  for (s in seq(1L, n_cells, by = CHUNK)) {
    e <- min(s + CHUNK - 1L, n_cells)
    a <- ip[s]; b <- ip[e + 1L]
    if (b > a) {
      dat <- X[["data"]]$read(args = list((a + 1L):b))
      idx <- X[["indices"]]$read(args = list((a + 1L):b))
      row <- rep.int(s:e, nnz_per_cell[s:e])
      lib[s:e] <- as.numeric(rowsum(dat, row, reorder = FALSE)[as.character(s:e), 1])
      g <- key[as.character(idx)]
      keep <- which(!is.na(g))
      if (length(keep)) blocks[[length(blocks) + 1L]] <- data.table(i = row[keep], g = as.integer(g[keep]), x = dat[keep])
    }
    if ((s - 1L) %% 30000L == 0L) cat(sprintf("    %d / %d cells read\n", s - 1L, n_cells))
  }
  dt <- if (length(blocks)) rbindlist(blocks) else data.table(i = integer(0), g = integer(0), x = numeric(0))
  # rows with the same symbol are summed by gene
  if (nrow(dt)) dt <- dt[, .(x = sum(x)), by = .(i, g)]
  M <- sparseMatrix(i = dt$i, j = dt$g, x = dt$x, dims = c(n_cells, length(genes)),
                    dimnames = list(NULL, genes))
  list(counts = M, lib = lib, found = genes[unique(col_of)], n_genes_in_file = length(fname))
}

save_both <- function(p, name, w = 8, h = 5.5) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}

# ---- 2. Check of the data files ---------------------------------------------------------------
DATASETS[, present := file.exists(file.path(SC_DIR, file))]
miss <- DATASETS[use == TRUE & present == FALSE]
if (nrow(miss)) {
  cat("The following files are missing from data/singlecell/ and must be downloaded first:\n\n")
  for (k in seq_len(nrow(miss))) cat(sprintf("  %s  (%.2f GB)\n    %s\n", miss$file[k], miss$size_gb[k], miss$url[k]))
  cat("\nPlace the downloaded files in data/singlecell/ and run again.\n")
  stop("The data files are incomplete.", call. = FALSE)
}
use_ds <- DATASETS[use == TRUE]
cat(sprintf("Panel genes: %d (13 panel genes + %d DLRGs); cell-type files analysed: %d\n",
            length(GENES), length(GENES_56), nrow(use_ds)))

# ---- 3. Extraction by cell type and aggregation to donors ---------------------------------------------
pb_list <- list(); ct_list <- list(); info_list <- list(); found_all <- character(0)
for (k in seq_len(nrow(use_ds))) {
  ds <- use_ds[k]; path <- file.path(SC_DIR, ds$file)
  cat(sprintf("[%d/%d] %s ... \n", k, nrow(use_ds), ds$cell_type))
  h5 <- H5File$new(path, mode = "r")
  donor <- as.character(read_col(h5[["obs"]], "donor_id")); disease <- as.character(read_col(h5[["obs"]], "disease"))
  ct_obs <- as.character(read_col(h5[["obs"]], "cell_type"))
  # A few cells labelled "unknown" occur in some files and are excluded
  ok <- ct_obs != "unknown" & !is.na(donor) & donor != "unknown" & !is.na(disease)
  ex <- extract_genes(h5, GENES)
  found_all <- union(found_all, ex$found)
  h5$close_all()
  # Some files keep highly variable genes only (far fewer genes than the whole transcriptome); CPM of such files is comparable only within the cell type
  full_set <- ex$n_genes_in_file >= 20000L
  info_list[[length(info_list) + 1L]] <- data.table(cell_type = ds$cell_type, genes_in_file = ex$n_genes_in_file,
                                                     gene_set = if (full_set) "full" else "reduced")
  cat(sprintf("    nuclei %d (%d labelled unknown excluded); donors %d; genes in file %d; panel genes found %d%s\n",
              nrow(ex$counts), sum(!ok), uniqueN(donor), ex$n_genes_in_file, length(ex$found),
              if (!full_set) " (reduced gene set)" else ""))
  cnt <- ex$counts[ok, , drop = FALSE]; lib <- ex$lib[ok]; donor <- donor[ok]; disease <- disease[ok]

  n_cell <- data.table(cell_type = ds$cell_type, donor = donor, disease = disease)[, .N, by = .(cell_type, donor, disease)]
  ct_list[[length(ct_list) + 1L]] <- n_cell
  D <- sparse.model.matrix(~ factor(donor, levels = unique(donor)) + 0)        # nuclei x donors
  counts_d <- as.matrix(crossprod(cnt, D))                                       # genes x donors
  lib_d <- as.numeric(crossprod(matrix(lib, ncol = 1), D))                      # total counts per donor
  dn <- colnames(D); dn <- sub("^factor\\(donor, levels = unique\\(donor\\)\\)", "", dn)
  pb <- data.table(gene = rep(rownames(counts_d), times = ncol(counts_d)),
                   donor = rep(dn, each = nrow(counts_d)),
                   count = as.vector(counts_d), lib = rep(lib_d, each = nrow(counts_d)))
  pb <- pb[gene %in% ex$found]            # genes absent from a file get no record, so that they are not treated as zero
  pb[, cell_type := ds$cell_type]
  pb[, gene_set := if (full_set) "full" else "reduced"]
  pb[, n_cells := n_cell$N[match(paste(ds$cell_type, donor), paste(n_cell$cell_type, n_cell$donor))]]
  pb[, disease := n_cell$disease[match(paste(ds$cell_type, donor), paste(n_cell$cell_type, n_cell$donor))]]
  pb_list[[length(pb_list) + 1L]] <- pb
}
pb <- rbindlist(pb_list)
not_found <- setdiff(GENES, found_all)
if (length(not_found)) cat("Panel genes not found in the data files (absent from the result tables): ", paste(not_found, collapse = ", "), "\n")
pb[, cpm := count / lib * 1e6]
pb[, cp10k := count / lib * 1e4]
fwrite(pb, file.path(OUT, "P4_sc_pseudobulk_cpm.csv"))

# ---- 4. Non-failing hearts: mean expression and shares -------------------------------------------------
nf <- pb[disease == NF_LABEL]
# Mean expression: log1p(CP10K) is computed per donor and averaged over donors (donors with too few nuclei are excluded)
expr_dt <- nf[n_cells >= MIN_CELLS_PER_DONOR, .(mean_expr = mean(log1p(cp10k)), n_donors = .N), by = .(gene, cell_type)]
nc_dt <- nf[, .(n_cells = sum(n_cells)), by = .(gene, cell_type)]
long <- expr_dt[nc_dt, on = .(gene, cell_type)][, .(gene, cell_type, disease = NF_LABEL, n_cells, n_donors, mean_expr)]
fwrite(long, file.path(OUT, "P4_sc_mean_expr.csv"))
# Shares are computed only among cell types that keep the full gene set (counts in reduced files are too low to be included)
nf_full <- nf[gene_set == "full"]
share <- nf_full[, .(count = sum(count)), by = .(gene, cell_type)][, share := count / sum(count), by = gene][
  , .(gene, cell_type, share)]
# [v2] equal-donor sensitivity: each donor's share is computed from that donor's own counts, then averaged over donors
#   (the pooled share above is dominated by cell types with many sampled nuclei)
nf_eq <- nf_full[n_cells >= MIN_CELLS_PER_DONOR]
donor_tot <- nf_eq[, .(donor_total = sum(count)), by = .(gene, donor)]
share_eq <- nf_eq[donor_tot, on = .(gene, donor)][, .(share_equal_donor = mean(count / donor_total), n_donors = .N), by = .(gene, cell_type)]
share <- merge(share, share_eq, by = c("gene", "cell_type"), all.x = TRUE)
fwrite(share, file.path(OUT, "P4_sc_share_by_celltype.csv"))

# ---- 5. HF versus NF: donor-level comparison ---------------------------------------------------------
cmp <- pb[disease %in% c(NF_LABEL, HF_LABEL) & n_cells >= MIN_CELLS_PER_DONOR]
cmp[, l := log2(cpm + 1)]
hf <- cmp[, {
  a <- .SD[disease == HF_LABEL]$l; b <- .SD[disease == NF_LABEL]$l
  p <- if (length(a) >= 3 && length(b) >= 3) wilcox.test(a, b, exact = FALSE)$p.value else NA_real_
  .(log2FC_HF_vs_NF = if (length(a) && length(b)) mean(a) - mean(b) else NA_real_,
    n_donors_HF = length(a), n_donors_NF = length(b), p_wilcox = p)
}, by = .(gene, cell_type)]
hf[, padj_BH := p.adjust(p_wilcox, "BH"), by = cell_type]
setorder(hf, cell_type, gene)
fwrite(hf, file.path(OUT, "P4_sc_hf_vs_nf.csv"))

# ---- 6. Figures ------------------------------------------------------------------------
# Cell types with a reduced gene set have CPM values that are not comparable across cell types and do not enter FigA and FigB; FigC compares within a cell type and keeps them
cl_all <- rbindlist(ct_list)
ct_counts <- cl_all[, .(n_cells = sum(N), n_donors = uniqueN(donor)), by = .(cell_type, disease)][order(cell_type, disease)]
# [v2] donors meeting the >= MIN_CELLS_PER_DONOR rule (the ones that enter the mean / test analyses)
ct_counts[, n_donors_min20 := cl_all[N >= MIN_CELLS_PER_DONOR, .N, by = .(cell_type, disease)][ct_counts, on = .(cell_type, disease), N]]
ct_info <- rbindlist(info_list); fwrite(ct_info, file.path(OUT, "P4_sc_file_info.csv"))
reduced_types <- unique(ct_info[gene_set == "reduced"]$cell_type)
fwrite(ct_counts, file.path(OUT, "P4_sc_cell_counts.csv"))

ct_levels <- ct_counts[disease == NF_LABEL][order(-n_cells)]$cell_type
ct_levels_AB <- setdiff(ct_levels, reduced_types)
long <- long[cell_type %in% ct_levels_AB]; share <- share[cell_type %in% ct_levels_AB]
long[, cell_type := factor(cell_type, levels = ct_levels_AB)]; share[, cell_type := factor(cell_type, levels = ct_levels_AB)]
note_reduced <- if (length(reduced_types)) paste0("Excluded (reduced gene set): ", paste(reduced_types, collapse = ", ")) else NULL

# FigA  mean expression of the 13 genes by cell type in non-failing hearts (z-score across cell types for each gene)
pA_dt <- long[gene %in% GENES_13]
pA_dt[, z := (mean_expr - mean(mean_expr)) / sd(mean_expr), by = gene][, gene := factor(gene, levels = GENES_13)]
pA <- ggplot(pA_dt, aes(gene, cell_type, fill = z)) + geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "z (per gene)") +
  labs(x = NULL, y = NULL, title = "LRG panel expression across cell types (non-failing adult heart)",
       subtitle = paste(c("Donor-level mean of log1p(CP10K); z-score across cell types within each gene", note_reduced), collapse = "\n")) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_both(pA, "P4_sc_FigA_heatmap", h = 5.5 + 0.3 * length(ct_levels_AB))

# FigB  share of the 13 genes by cell type
pB_dt <- share[gene %in% GENES_13 & !is.na(share)][, gene := factor(gene, levels = GENES_13)]
pB <- ggplot(pB_dt, aes(gene, share, fill = cell_type)) + geom_col(width = 0.75) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Share of total counts", fill = NULL,
       title = "Where is each gene expressed? (cell-type share of counts, non-failing heart)",
       subtitle = note_reduced) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
save_both(pB, "P4_sc_FigB_share")

# FigC  HF versus NF: change of the 13 genes within each cell type (number of donors given on the axis label)
pC_dt <- hf[gene %in% GENES_13 & cell_type %in% ct_levels]
pC_dt[, gene := factor(gene, levels = GENES_13)]
pC_dt[, star := fifelse(!is.na(padj_BH) & padj_BH < 0.05, "*", "")]
pC_dt[, star := fifelse(is.na(log2FC_HF_vs_NF), "n/a", star)]
n_by_ct <- pC_dt[, .(n = max(n_donors_HF, na.rm = TRUE), m = max(n_donors_NF, na.rm = TRUE)), by = cell_type]
ct_lab <- setNames(sprintf("%s (%d / %d)", n_by_ct$cell_type, n_by_ct$n, n_by_ct$m), n_by_ct$cell_type)
pC_dt[, cell_type := factor(cell_type, levels = ct_levels, labels = ct_lab[ct_levels])]
pC <- ggplot(pC_dt, aes(gene, cell_type, fill = log2FC_HF_vs_NF)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = star), size = 3.6, vjust = 0.75, colour = "grey20") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "log2FC\n(HF vs NF)", na.value = "grey85") +
  labs(x = NULL, y = NULL,
       title = "DCM vs non-failing donor hearts within each cell type",
       subtitle = paste0("Donor-level log2(CPM+1) difference; * FDR < 0.05 (Wilcoxon, BH within cell type)\n",
                         "y labels: cell type (n DCM donors / n non-failing donors)")) +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_both(pC, "P4_sc_FigC_hf_vs_nf", h = 5.5 + 0.3 * length(ct_levels))

# ---- 7. Summary text ---------------------------------------------------------------------
top <- share[gene %in% GENES_13 & !is.na(share)][order(gene, -share), .SD[1], by = gene][, .(gene, main_cell_type = cell_type, share = round(share, 3))]
sum_lines <- c(
  sprintf("Data: Reichart et al. 2022 DCM/ACM heart cell atlas (CELLxGENE Discover), %d cell-type files", nrow(use_ds)),
  sprintf("Panel genes: %d (13 panel genes + %d DLRGs); found in the data files: %d%s", length(GENES), length(GENES_56),
          length(intersect(GENES, found_all)),
          if (length(not_found)) paste0(", not found: ", paste(not_found, collapse = ", ")) else ""),
  if (length(reduced_types)) paste0("Cell types with a reduced gene set (not included in the share analysis): ", paste(reduced_types, collapse = ", ")) else NULL,
  "", "Nuclei / donors per cell type:",
  capture.output(print(ct_counts[, .(cell_type, disease, n_cells, n_donors)], nrows = 200)),
  "", "Cell type with the largest share of each of the 13 panel genes in non-failing hearts (compared among cell types with the full gene set only):",
  capture.output(print(top, nrows = 50)),
  "", "Genes x cell types with FDR < 0.05 for HF (DCM) versus NF (all panel genes):",
  capture.output(print(hf[!is.na(padj_BH) & padj_BH < 0.05][, .(gene, cell_type, log2FC_HF_vs_NF = round(log2FC_HF_vs_NF, 3), padj_BH = signif(padj_BH, 3))], nrows = 200)),
  "", "Note: the number of DCM donors is limited, so these comparisons are exploratory; mural cells are not included by default.")
writeLines(sum_lines, file.path(OUT, "P4_sc_summary.txt"))
cat("\n", sum_lines, sep = "\n")
cat("\nOutput written to ", normalizePath(OUT), "\n")

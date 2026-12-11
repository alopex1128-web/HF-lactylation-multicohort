# ==============================================================================
# 08_M7b_GTEx_LV_availability_screen.R | Left-ventricle cis-eQTL availability screen for the 31 candidate genes
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: New script written for the re-check; records which of the 31 genes have at least one genome-wide-significant left-ventricular eQTL in GTEx v8.
# Inputs: GTEx v8 left-ventricle eQTL summary statistics (hits file of the GTEx Portal), provided in inputs/
# Outputs: output/: Table S22
# Runtime: 1 min; internet access required: No
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# M7b_GTEx_LV_availability_screen.R | instrument availability for all 31 candidate genes in GTEx left ventricle
# ------------------------------------------------------------------------------
# Why: the manuscript reports left-ventricle instruments for 3 of 31 genes; the review asked for the full
#   availability screen to be documented. This script counts, for every gene of the 31-gene pool, how many
#   SNP-type cis variants reach P < 5e-8 in the GTEx v8 left-ventricle eQTL file. Genes with >= 1 variant are the
#   ones that enter the M7 MR (clumping / harmonisation / MR are done by M7 as before).
# Input: inputs/hits_heart_lv.tsv (GTEx v8 left-ventricle eQTL export, 36 MB). Requires org.Hs.eg.db for symbol -> Ensembl.
# Output: output/M7b_GTEx_LV_availability.csv
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(org.Hs.eg.db))                 # [v2] the mapping object org.Hs.eg.db has to be attached
DIR <- "./GEO_data"; OUT <- file.path(DIR, "output")
# [v2] the GTEx file is the one used by the original M7 script (R3_local folder of the 6 December run).
# If it is not next to this script, it is searched in the project folder; set HITS_FILE by hand if it is elsewhere.
HITS_FILE <- ""                                   # e.g. "<project folder>/R3_local/hits_heart_lv.tsv"
if (nzchar(HITS_FILE) && !file.exists(HITS_FILE)) stop("HITS_FILE is set but the file does not exist: ", HITS_FILE)
if (nzchar(HITS_FILE)) { hits_file <- HITS_FILE } else {
  cand <- c("inputs/hits_heart_lv.tsv", file.path(DIR, "inputs", "hits_heart_lv.tsv"), "R3_local/hits_heart_lv.tsv", file.path(DIR, "hits_heart_lv.tsv"))
  root <- "<project folder>"
  if (dir.exists(root)) {
    dd <- list.dirs(root, recursive = TRUE, full.names = TRUE)
    dd <- dd[basename(dd) == "R3_local"]
    cand <- c(cand, file.path(dd, "hits_heart_lv.tsv"))
  }
  cand <- cand[file.exists(cand)]
  if (length(cand) == 0) stop("hits_heart_lv.tsv not found: it is the GTEx left-ventricle eQTL file used by the 6 December M7 run (236,063 rows). Find the folder R3_local that contains it and enter the full path of the file in HITS_FILE at the top of this script.")
  hits_file <- cand[1]
}
cat("GTEx file used:", hits_file, "\n")
hits <- fread(hits_file, select = c("gene_id", "pvalue", "type", "chromosome", "position"))
hits <- hits[type == "SNP"]
genes31 <- c("ARGLU1","DDX17","EIF4G1","H2AZ1","HLTF","HMGN1","HMGN2","JMJD1C","LSP1","MBD2","PPP1CC","TPR","WIZ",
             "BRD4","GATA2","HBB","JAK2","STAT2","STAT4","WARS2",
             "ACAT2","ALDOA","CALR","LDHB","LRPPRC","NSUN2","PFKM","RB1","SOD1","TP53","ZNFX1")
map <- suppressWarnings(AnnotationDbi::select(org.Hs.eg.db, keys = genes31, keytype = "SYMBOL", columns = "ENSEMBL"))
map <- unique(map[!is.na(map$ENSEMBL), ]); hits[, ensembl := sub("\\..*$", "", gene_id)]
res <- merge(data.table(SYMBOL = genes31), map, by = "SYMBOL", all.x = TRUE)
res[, n_variants_total := sapply(ENSEMBL, function(e) if (is.na(e)) 0L else sum(hits$ensembl == e))]
res[, n_variants_p5e8 := sapply(ENSEMBL, function(e) if (is.na(e)) 0L else sum(hits$ensembl == e & hits$pvalue < 5e-8))]
# [v2] a symbol can map to more than one Ensembl ID; counts are summed per symbol so that each gene is one row
res <- res[, .(ENSEMBL = paste(unique(ENSEMBL[!is.na(ENSEMBL)]), collapse = ";"), n_variants_total = sum(n_variants_total),
               n_variants_p5e8 = sum(n_variants_p5e8)), by = SYMBOL]
stopifnot(nrow(res) == length(genes31))
res[, instrument_available := n_variants_p5e8 >= 1]
res <- res[order(-n_variants_p5e8, SYMBOL)]
fwrite(res[, .(SYMBOL, ENSEMBL, n_variants_total, n_variants_p5e8, instrument_available)], file.path(OUT, "M7b_GTEx_LV_availability.csv"))
print(res[n_variants_p5e8 > 0, .(SYMBOL, n_variants_p5e8)])
cat(sprintf("genes with >= 1 cis instrument at P < 5e-8: %d of %d\n", sum(res$instrument_available), nrow(res)))
cat("M7b done\n")

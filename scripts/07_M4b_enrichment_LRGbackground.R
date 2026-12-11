# ==============================================================================
# 07_M4b_enrichment_LRGbackground.R | GO and KEGG enrichment of the 56 DLRGs against two backgrounds
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: New script written for the re-check. GO (BP, CC, MF) and KEGG are re-run with the same annotation against the expressed-gene universe and against the 332-gene list itself.
# Inputs: output/ of script 01, lrg332.txt
# Outputs: output/: GO and KEGG tables for both backgrounds (Table S18, S18b, S4b)
# Runtime: 5-15 min; internet access required: Yes
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# M4b_enrichment_LRGbackground.R | GO / KEGG enrichment of the 56 DLRGs against explicit backgrounds
# ------------------------------------------------------------------------------
# Why: the review asked that GO/KEGG be repeated with one annotation version and explicit universes,
#   and that the LRG list itself be offered as background (same method as the whole-transcriptome run).
# Two backgrounds are run with the same clusterProfiler/KEGG release:
#   (A) all expressed genes of the discovery cohort with Entrez mapping (as in the manuscript)
#   (B) the 330 unique symbols of the 332-gene LRG list with Entrez mapping
# Inputs: output/GSE57338_HFvsNF_all.csv (01 v2), output/GSE57338_DLRGs.csv (01 v2), lrg332.txt (DIR)
# Outputs: M4b_GO_<branch>_<background>.csv (full tested lists, BH as computed by clusterProfiler),
#          M4b_KEGG_<background>.csv, M4b_KEGG_S4_BH_recheck.csv (BH recomputed over all tested pathways)
# Runtime: 5-15 min (KEGG REST download); needs internet access for KEGG.
# ==============================================================================
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })
DIR <- "./GEO_data"; OUT <- file.path(DIR, "output")
tt <- read.csv(file.path(OUT, "GSE57338_HFvsNF_all.csv"), check.names = FALSE)
dl <- read.csv(file.path(OUT, "GSE57338_DLRGs.csv"), check.names = FALSE)
lrg <- unique(toupper(trimws(readLines(file.path(DIR, "lrg332.txt"), warn = FALSE)))); lrg <- lrg[nzchar(lrg)]
gcol <- if (".gid" %in% names(dl)) ".gid" else names(dl)[ncol(dl)]
fg_sym <- unique(toupper(as.character(dl[[gcol]])))
to_entrez <- function(syms) {
  s <- unique(toupper(syms)); m <- suppressWarnings(AnnotationDbi::select(org.Hs.eg.db, keys = s, keytype = "SYMBOL", columns = "ENTREZID"))
  unique(m$ENTREZID[!is.na(m$ENTREZID)])
}
fg <- to_entrez(fg_sym)
uni_A <- to_entrez(toupper(tt[[if (".gid" %in% names(tt)) ".gid" else names(tt)[ncol(tt)]]]))
uni_B <- to_entrez(lrg)
cat(sprintf("foreground: %d DLRGs -> %d Entrez IDs | background A (expressed): %d | background B (LRG list): %d\n",
            length(fg_sym), length(fg), length(uni_A), length(uni_B)))
stopifnot(length(fg) >= 45, length(uni_B) >= 250)

run_go <- function(ont, universe, tag) {
  ego <- enrichGO(gene = fg, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont,
                  pAdjustMethod = "BH", qvalueCutoff = 1, pvalueCutoff = 1, readable = TRUE)
  df <- as.data.frame(ego); df$background <- tag; df$n_universe <- length(universe)
  write.csv(df, file.path(OUT, sprintf("M4b_GO_%s_%s.csv", ont, tag)), row.names = FALSE)
  cat(sprintf("GO %s [%s]: %d terms tested, %d with q < 0.05\n", ont, tag, nrow(df), sum(df$p.adjust < 0.05)))
  df
}
for (ont in c("BP", "CC", "MF")) { run_go(ont, uni_A, "expressed"); run_go(ont, uni_B, "LRGlist") }

run_kegg <- function(universe, tag) {
  ek <- enrichKEGG(gene = fg, universe = universe, organism = "hsa", keyType = "kegg",
                   pAdjustMethod = "BH", qvalueCutoff = 1, pvalueCutoff = 1)
  df <- as.data.frame(ek); df$background <- tag
  # BH over all pathways that were tested (>= 1 foreground gene); identical to clusterProfiler's own column
  df$q_BH_recheck <- p.adjust(df$pvalue, "BH")
  write.csv(df, file.path(OUT, sprintf("M4b_KEGG_%s.csv", tag)), row.names = FALSE)
  cat(sprintf("KEGG [%s]: %d pathways tested, %d with q < 0.05 (max |q - q_recheck| = %.2g)\n",
              tag, nrow(df), sum(df$p.adjust < 0.05), if (nrow(df)) max(abs(df$p.adjust - df$q_BH_recheck)) else 0))
  df
}
kA <- run_kegg(uni_A, "expressed"); kB <- run_kegg(uni_B, "LRGlist")
write.csv(kA, file.path(OUT, "M4b_KEGG_S4_BH_recheck.csv"), row.names = FALSE)
cat("KEGG release used:", format(Sys.Date()), "(KEGG REST, hsa)\n")
cat("M4b done\n")

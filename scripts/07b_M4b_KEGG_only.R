# ==============================================================================
# 07b_M4b_KEGG_only.R | KEGG over-representation with clusterProfiler against two backgrounds
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: Companion of script 07 restricted to KEGG; used for the second machine run of the KEGG comparison.
# Inputs: output/ of script 01, lrg332.txt
# Outputs: output/: KEGG tables for both backgrounds
# Runtime: 2-5 min; internet access required: Yes
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# ==============================================================================
# M4b_KEGG_only.R | KEGG over-representation of the 56 DLRGs against the two backgrounds (GO is done by 07)
# ------------------------------------------------------------------------------
# Why: on 8 December 2026 the KEGG step of 07 stopped with "load(d, envir = get_cache()): empty (zero-byte)
#   input file". clusterProfiler keeps a downloaded copy of the KEGG annotation in a cache folder; when an
#   earlier download was cut off, an empty file stays there and every later run stops at the same place,
#   whatever the transfer method. This script empties that cache folder before the download, retries the
#   download with the other transfer methods of R, and runs only the KEGG step.
#   The loading part (foreground, backgrounds, Entrez mapping) is copied unchanged from 07.
# Inputs: output/GSE57338_HFvsNF_all.csv and output/GSE57338_DLRGs.csv (01 v2), lrg332.txt (DIR)
# Outputs: M4b_KEGG_expressed.csv, M4b_KEGG_LRGlist.csv, M4b_KEGG_S4_BH_recheck.csv
# Runtime: 1-5 min; needs internet access to rest.kegg.jp. Run the whole file (Source), not a selection.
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

run_kegg <- function(universe, tag, method) {
  args <- list(gene = fg, universe = universe, organism = "hsa", keyType = "kegg", pAdjustMethod = "BH", qvalueCutoff = 1, pvalueCutoff = 1)
  if ("download.method" %in% names(formals(clusterProfiler::enrichKEGG))) args$download.method <- method   # older versions have no such argument
  ek <- do.call(clusterProfiler::enrichKEGG, args)
  df <- as.data.frame(ek); df$background <- tag
  # BH over all pathways that were tested (>= 1 foreground gene); identical to clusterProfiler's own column
  df$q_BH_recheck <- p.adjust(df$pvalue, "BH")
  write.csv(df, file.path(OUT, sprintf("M4b_KEGG_%s.csv", tag)), row.names = FALSE)
  cat(sprintf("KEGG [%s]: %d pathways tested, %d with q < 0.05 (max |q - q_recheck| = %.2g)\n",
              tag, nrow(df), sum(df$p.adjust < 0.05), if (nrow(df)) max(abs(df$p.adjust - df$q_BH_recheck)) else 0))
  df
}

# [v3] the download is retried with the other transfer methods before the script gives up
clear_kegg_cache <- function() {
  # [v3.1] all files of the cache folder are removed; they are only downloaded copies and are rebuilt automatically
  cache_dir <- tryCatch(rappdirs::user_cache_dir(appname = "clusterProfiler"), error = function(e) NULL)
  if (is.null(cache_dir)) { cat("cache folder could not be located\n"); return(invisible(NULL)) }
  cat("clusterProfiler cache folder:", cache_dir, "\n")
  if (dir.exists(cache_dir)) {
    zf <- list.files(cache_dir, full.names = TRUE, recursive = TRUE)
    if (length(zf)) { unlink(zf, recursive = TRUE); cat("removed", length(zf), "cached file(s)\n") } else cat("cache folder is empty\n")
  } else cat("cache folder does not exist yet\n")
}
run_kegg_retry <- function(universe, tag) {
  clear_kegg_cache()
  methods <- c("libcurl", "wininet", "curl", "wget")
  for (m in methods) {
    r <- tryCatch(run_kegg(universe, tag, m), error = function(e) { cat(sprintf("  download with method %s failed: %s\n", m, conditionMessage(e))); NULL })
    if (!is.null(r)) { cat(sprintf("  KEGG [%s] read with method %s\n", tag, m)); return(r) }
  }
  stop("KEGG annotation could not be read. The cache folder printed above was emptied; the remaining cause is that rest.kegg.jp or the version server (raw.githubusercontent.com) is blocked on this network. Try again later or on another network.")
}
# a failed download is reported and the script skips the remaining lines (no quit(): RStudio would end the whole session)
kA <- NULL; kB <- NULL
failed <- tryCatch({ kA <<- run_kegg_retry(uni_A, "expressed"); kB <<- run_kegg_retry(uni_B, "LRGlist"); FALSE },
                   error = function(e) { cat("\nKEGG step failed:", conditionMessage(e), "\nThe GO results of 07 are unaffected.\n"); TRUE })
if (failed) {
  kA <- NULL
} else {
  write.csv(kA, file.path(OUT, "M4b_KEGG_S4_BH_recheck.csv"), row.names = FALSE)
cat("KEGG release used:", format(Sys.Date()), "(KEGG REST, hsa)\n")
cat("M4b KEGG done\n")
}

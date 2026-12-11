# ==============================================================================
# 10_P1_unify_lrg_list.R | Gene-symbol reconciliation of the 332-gene list against the discovery matrix (HGNC previous symbols)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. Maps the archived list symbols to current symbols and writes an alias table and a harmonised union list; used by script 12 when LIST_MODE = "union".
# Inputs: inputs/lrg_list_Li332.txt, the HGNC complete set (downloaded automatically from genenames.org, or placed in reference/)
# Outputs: output/: alias map, harmonised union list
# Runtime: 1 min; internet access required: Yes
# The script is written in base R; the outputs were produced by this version of the code.
# ==============================================================================
# ==============================================================================
# P1_unify_lrg_list.R: harmonization of the 332-gene list with current gene symbols (v3)
# ------------------------------------------------------------------------------
# Three steps, in base R:
#   1. A list symbol present in the matrix as is -> direct
#   2. A list symbol that is a previous symbol of a gene (HGNC prev_symbol) whose current symbol is in the matrix -> current symbol;
#      a list symbol that is a current symbol whose previous symbol is in the matrix -> previous symbol
#   3. All other symbols -> UNMATCHED (matrix symbols matched through alias_symbol are listed for inspection and are not used)
#
# Input (relative to the project folder set by DIR):
#   data/gse57338_expr_sym.csv.gz, data/lrg_list_Li332.txt
#   reference/hgnc_complete_set.txt (downloaded automatically; if the download fails, the file is placed there manually)
# Requires: data.table (reads the first column of the matrix)
# Output: output/lrg332_alias_map.csv, output/lrg332_harmonized_union.txt, output/P1_summary.txt
# ==============================================================================
DIR <- "."
OUT <- file.path(DIR, "output")
dir.create(OUT, showWarnings = FALSE)
HGNC_FILE <- file.path(DIR, "reference", "hgnc_complete_set.txt")

# ---- 1. HGNC table ---------------------------------------------------------------
if (!file.exists(HGNC_FILE)) {
  cat("Downloading the HGNC table ...\n")
  ok <- tryCatch({
    utils::download.file("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
                         HGNC_FILE, quiet = TRUE)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(HGNC_FILE) || file.size(HGNC_FILE) < 1e6) {
    if (file.exists(HGNC_FILE)) file.remove(HGNC_FILE)
    stop("The HGNC table could not be downloaded. Open https://www.genenames.org/download/archive/ in a browser, ",
         "download the complete dataset (TSV), name it hgnc_complete_set.txt, place it in reference/ and run again.")
  }
}
hgnc <- read.delim(HGNC_FILE, sep = "\t", quote = "\"", check.names = FALSE,
                   stringsAsFactors = FALSE, colClasses = "character")
for (col in c("symbol", "prev_symbol", "alias_symbol")) {
  if (!col %in% names(hgnc)) stop("The HGNC file lacks the column: ", col)
  hgnc[[col]] <- gsub("\"", "", hgnc[[col]])
}
hgnc_symbol <- toupper(trimws(hgnc$symbol))
hgnc_prev <- strsplit(toupper(hgnc$prev_symbol), "|", fixed = TRUE)
hgnc_alias <- strsplit(toupper(hgnc$alias_symbol), "|", fixed = TRUE)

# ---- 2. Matrix symbols and gene list ----------------------------------------------------------
mat_sym <- toupper(data.table::fread(file.path(DIR, "data/gse57338_expr_sym.csv.gz"), select = 1)[[1]])
lrg <- unique(toupper(trimws(readLines(file.path(DIR, "data/lrg_list_Li332.txt"), warn = FALSE))))
lrg <- lrg[nzchar(lrg)]

# ---- 3. Resolution of each symbol ----------------------------------------------------------------
n <- length(lrg)
resolution <- character(n)
final_symbol <- character(n)
note <- character(n)
for (i in seq_len(n)) {
  g <- lrg[i]
  if (g %in% mat_sym) {
    resolution[i] <- "direct"
    final_symbol[i] <- g
    next
  }
  # g is a previous symbol: find the current symbol with g as prev_symbol
  cur <- hgnc_symbol[vapply(hgnc_prev, function(p) g %in% p, logical(1))]
  cur <- unique(cur[cur %in% mat_sym])
  if (length(cur) == 1) {
    resolution[i] <- "list(old)->matrix(current)"
    final_symbol[i] <- cur
    next
  }
  # g is a current symbol: find its previous symbols that are in the matrix
  j <- which(hgnc_symbol == g)
  old <- if (length(j) > 0) unlist(hgnc_prev[j]) else character(0)
  old <- unique(old[old %in% mat_sym])
  if (length(old) >= 1) {
    resolution[i] <- "list(current)->matrix(old)"
    final_symbol[i] <- old[1]
    note[i] <- paste(old, collapse = "|")
    next
  }
  # neither applies: alias matches are recorded and not used
  k <- vapply(hgnc_alias, function(a) g %in% a, logical(1))
  al <- if (any(k)) unique(unlist(hgnc_alias[k])) else character(0)
  note[i] <- paste(al[al %in% mat_sym], collapse = "|")
  resolution[i] <- "UNMATCHED"
  final_symbol[i] <- NA_character_
}
map <- data.frame(list_symbol = lrg, resolution = resolution,
                  final_matrix_symbol = final_symbol, note = note, stringsAsFactors = FALSE)
utils::write.csv(map, file.path(OUT, "lrg332_alias_map.csv"), row.names = FALSE)

union_list <- sort(unique(c(lrg, na.omit(final_symbol))))
writeLines(union_list, file.path(OUT, "lrg332_harmonized_union.txt"))

# ---- 4. Summary ------------------------------------------------------------------------
sum_lines <- c(
  "== P1 summary of the gene list harmonization (v3) ==",
  sprintf("Unique list symbols %d; exact matches %d; additional matches through renamed symbols %d; unmatched %d; union list %d symbols",
          n, sum(resolution == "direct"), sum(!is.na(final_symbol) & resolution != "direct"),
          sum(resolution == "UNMATCHED"), length(union_list)),
  "",
  "-- Additional matches through renamed symbols --",
  if (any(resolution != "direct" & resolution != "UNMATCHED"))
    paste("  ", map$list_symbol[resolution != "direct" & resolution != "UNMATCHED"], "->",
          map$final_matrix_symbol[resolution != "direct" & resolution != "UNMATCHED"],
          "  [", map$resolution[resolution != "direct" & resolution != "UNMATCHED"], "]")
  else "  (none)",
  "",
  "-- Still unmatched (note column lists matrix symbols matched through aliases; recorded for information, not used) --",
  if (any(resolution == "UNMATCHED"))
    paste("  ", map$list_symbol[resolution == "UNMATCHED"], "  alias matches:", map$note[resolution == "UNMATCHED"])
  else "  (none)"
)
writeLines(sum_lines, file.path(OUT, "P1_summary.txt"))
cat(sum_lines, sep = "\n")

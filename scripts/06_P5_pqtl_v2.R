# ==============================================================================
# 06_P5_pqtl_v2.R | Plasma pQTL instrument screen for the 31 candidate genes
# Part of the re-check analysis of the manuscript (December 2026). Run the whole file with 'Source'.
# Provenance: Revised version of P5. The data source is the plasma proteome dataset of Sun et al. 2018 (previously mislabelled as deCODE); failed queries, proteins absent from the resource and proteins without a genome-wide significant variant are recorded separately, and excluded trans-pQTL variants are listed.
# Inputs: OpenGWAS access through ieugwasr (token set in the environment)
# Outputs: output/: per-gene status, trans variants (Table S20, S20b)
# Runtime: 5-15 min; internet access required: Yes
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# run logs in run_logs/.
# ==============================================================================
# ==============================================================================
# P5_pqtl_mr.R: Mendelian randomization with plasma protein pQTLs as exposures (v3)
# ------------------------------------------------------------------------------
# Background: the main analysis uses blood eQTLs (transcript level) and none of the 27 testable genes shows a signal after BH correction.
# A signal may be absent at the transcript level but present at the protein level, so the same gene pool is analysed with plasma protein pQTLs.
# Exposure: plasma proteome pQTLs from Sun et al. 2018 (Nature 558:73-79; OpenGWAS data sets with the prefix prot-a-).
# Outcome: HERMES heart failure GWAS (ebi-a-GCST009541), as in the main analysis.
# Methods: cis instruments with P < 5e-8 and r2 < 0.1 within 1 Mb of the gene (trans-pQTLs removed); Wald ratio for one instrument,
#       inverse-variance weighting for several instruments; with several instruments MR-Egger, weighted median, Cochran Q, Egger intercept and Steiger
#       filtering are added; F = (beta/se)^2.
# Multiple testing: BH correction over the number of genes that can be tested.
# v3: the gene-to-data-set mapping is a fixed, manually checked table (PQTL_MAP); the automatic matching of v2 produced incorrect pairs.
#   The table was compiled on 2026-12-06 from the OpenGWAS catalogue (3,282 prot-a data sets, Sun 2018) by UniProt protein name.
#   Nine proteins of the 31-gene pool have a data set in this resource; the other 22 have none (mostly nuclear or intracellular proteins).
#   This shows that the resource does not measure these proteins, not that they are absent from plasma.
#
# Before running: copy opengwas_config.R (OpenGWAS token) into the project folder.
# Input: opengwas_config.R; all other data are retrieved online.
# Output: output/P5_pqtl_instruments.csv, P5_pqtl_MR_results.csv, P5_pqtl_status.csv, P5_pqtl_summary.txt
# Running time: about 2 to 3 minutes.
# ==============================================================================
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(data.table)
})
DIR <- "."
OUT <- file.path(DIR, "output"); dir.create(OUT, showWarnings = FALSE)
OUTCOME_ID <- "ebi-a-GCST009541"

# ---- 0. token -------------------------------------------------------------------------
cfg <- c(file.path(DIR, "opengwas_config.R"), file.path(DIR, "R", "opengwas_config.R"))
cfg <- cfg[file.exists(cfg)]
if (length(cfg) == 0) stop("opengwas_config.R was not found. Copy it into the project folder and run again.")
source(cfg[1])
if (!nzchar(Sys.getenv("OPENGWAS_JWT")) || grepl("PASTE", Sys.getenv("OPENGWAS_JWT"))) {
  stop("The token in opengwas_config.R is still a placeholder. Enter the token first.")
}

# ---- 1. Gene pool (the 31 genes of the main analysis) and the checked gene-to-pQTL table ------------------------------
genes <- c(
  # 13-gene LASSO panel
  "ARGLU1","DDX17","EIF4G1","H2AZ1","HLTF","HMGN1","HMGN2","JMJD1C","LSP1","MBD2","PPP1CC","TPR","WIZ",
  # previously reported hub genes
  "BRD4","GATA2","HBB","JAK2","STAT2","STAT4","WARS2",
  # two-source consensus genes
  "ACAT2","ALDOA","CALR","LDHB","LRPPRC","NSUN2","PFKM","RB1","SOD1","TP53","ZNFX1")
PQTL_MAP <- data.table(                      # checked on 2026-12-06 against the trait names of the OpenGWAS catalogue
  gene   = c("H2AZ1","HMGN1","JAK2","ALDOA","CALR","LDHB","LRPPRC","RB1","TP53"),
  pqtl_id = c("prot-a-1304","prot-a-1357","prot-a-1598","prot-a-77","prot-a-344",
              "prot-a-1715","prot-a-1783","prot-a-2496","prot-a-3080"),
  trait  = c("Histone H2A.z","Non-histone chromosomal protein HMG-14","Tyrosine-protein kinase JAK2",
             "Fructose-bisphosphate aldolase A","Calreticulin","L-lactate dehydrogenase B chain",
             "Leucine-rich PPR motif-containing protein, mitochondrial",
             "Retinoblastoma-associated protein","Cellular tumor antigen p53"),
  note   = c("H2AZ1 and H2AZ2 share a protein name; the data set is annotated as H2AZ1 (UniProt P0C0S5) in Sun 2018",
             "HMG-14 is HMGN1", "", "", "", "", "", "", ""))
tab <- data.table(gene = genes)
tab <- merge(tab, PQTL_MAP, by = "gene", all.x = TRUE)
tab[, testable := !is.na(pqtl_id)]
setorder(tab, -testable, gene)
cat("== Gene pool and plasma pQTLs ==\n"); print(tab)

# ---- 2. Instruments, cis restriction, outcome, harmonization, MR -----------------------------------------
# OpenGWAS returns genome-wide significant, independent variants, which may include trans-pQTLs (for example, all 14 loci of LRPPRC
# lie on chromosome 3, whereas LRPPRC lies on chromosome 2). Protein MR conventionally uses cis instruments only, so
# variants within 1 Mb of the gene are kept, using the GRCh37 coordinates checked in the main analysis.
COORD <- data.table(
  gene = c("H2AZ1","HMGN1","JAK2","ALDOA","CALR","LDHB","LRPPRC","RB1","TP53"),
  chr  = c("4","21","9","16","19","12","2","13","17"),
  start = c(100869243, 40714241, 4985033, 30064411, 13049392, 21788276, 44113647, 48877887, 7565097),
  end   = c(100871545, 40721573, 5128183, 30081778, 13055303, 21910791, 44223144, 49056122, 7590856))
is_cis <- function(inst, g) {
  co <- COORD[gene == g]
  inst$chr.exposure %in% c(co$chr, paste0("chr", co$chr)) &
    !is.na(inst$pos.exposure) & inst$pos.exposure >= co$start - 1e6 & inst$pos.exposure <= co$end + 1e6
}
# [v3.4] When a protein has no variant below P < 5e-8 the OpenGWAS interface returns an empty list, and the installed
# ieugwasr version stops with "argument is of length zero" while testing that empty object. The interface request is
# therefore made here directly through the package's own request function (api_query; POST, same token), and the raw
# answer is read: status 200 with an empty answer = the query worked and the protein has no instrument.
# Any other outcome keeps the status "query_error".
api_raw <- function(id) {
  r <- ieugwasr::api_query("tophits", query = list(id = id, pval = 5e-8, preclumped = 0, clump = 1, r2 = 0.1, kb = 1000, pop = "EUR"),
                           opengwas_jwt = Sys.getenv("OPENGWAS_JWT"))
  resp <- if (is.list(r) && !is.null(r$response)) r$response else r
  status <- tryCatch(httr::status_code(resp), error = function(e) NA_integer_)
  body <- tryCatch(httr::content(resp, "text", encoding = "UTF-8"), error = function(e) NULL)
  ans <- tryCatch(jsonlite::fromJSON(body, simplifyDataFrame = TRUE), error = function(e) NULL)
  n <- if (is.null(ans) || length(ans) == 0) 0L else if (is.data.frame(ans)) nrow(ans) else if (is.list(ans) && length(ans[[1]]) > 0 && is.data.frame(ans[[1]])) nrow(ans[[1]]) else -1L
  list(status = if (length(status) == 0 || is.na(status)) "unknown" else as.character(status), n = n, body = if (is.null(body)) "" else substr(body, 1, 200))
}
run_one <- function(g, id) {
  # [v2] failed queries (network or access) and successful queries without significant variants are recorded separately
  qerr <- FALSE; errmsg <- ""
  inst <- tryCatch(TwoSampleMR::extract_instruments(id, p1 = 5e-8, r2 = 0.1, kb = 1000),
                   error = function(e) { qerr <<- TRUE; errmsg <<- conditionMessage(e); NULL })
  if (is.null(inst)) {
    if (qerr) cat("  query error:", errmsg, "\n")
    if (qerr && grepl("length zero|zero length|argument is of length zero|No instruments", errmsg, ignore.case = TRUE)) {
      raw <- tryCatch(api_raw(id), error = function(e) { cat("  direct check of the query failed:", conditionMessage(e), "\n"); NULL })
      if (!is.null(raw)) {
        cat(sprintf("  direct check: status %s, variants %d, first 200 characters of the response: %s\n", raw$status, raw$n, raw$body))
        if (raw$n == 0L && identical(raw$status, "200")) return(list(status = "no_instrument"))
        if (raw$n > 0L) cat("  Note: the query returned variants, which differs from the error above.\n")
      }
    }
    return(list(status = "query_error"))
  }
  if (nrow(inst) == 0) return(list(status = "no_instrument"))
  keep <- is_cis(inst, g)
  trans_log[[g]] <<- data.table(gene = g, n_instruments = nrow(inst), n_cis = sum(keep), n_trans_removed = sum(!keep),
                                  trans_loci = paste(unique(inst$chr.exposure[!keep]), collapse = ";"))
  cat(sprintf("  instruments %d, cis %d, trans removed %d\n", nrow(inst), sum(keep), sum(!keep)))
  inst <- inst[keep, ]
  if (nrow(inst) == 0) return(list(status = "no_cis_instrument"))
  out <- tryCatch(TwoSampleMR::extract_outcome_data(inst$SNP, OUTCOME_ID), error = function(e) NULL)
  if (is.null(out) || nrow(out) == 0) return(list(status = "no_outcome"))
  h <- tryCatch(TwoSampleMR::harmonise_data(inst, out, action = 2), error = function(e) NULL)
  if (is.null(h) || nrow(h) == 0) return(list(status = "no_harmonised"))
  h <- h[is.na(h$mr_keep) | h$mr_keep, ]
  if (nrow(h) == 0) return(list(status = "all_removed_in_harmonisation"))
  k <- nrow(h)
  res <- list()
  res$main <- as.data.table(TwoSampleMR::mr(h, method_list = if (k == 1) "mr_wald_ratio" else "mr_ivw"))[1]
  res$egger  <- if (k >= 3) as.data.table(TwoSampleMR::mr(h, method_list = "mr_egger_regression"))[1] else NULL
  res$median <- if (k >= 3) as.data.table(TwoSampleMR::mr(h, method_list = "mr_weighted_median"))[1] else NULL
  res$het    <- if (k >= 3) as.data.table(TwoSampleMR::mr_heterogeneity(h))[1] else NULL
  res$pleio  <- if (k >= 3) as.data.table(TwoSampleMR::mr_pleiotropy_test(h))[1] else NULL
  res$steiger <- tryCatch(as.data.table(TwoSampleMR::steiger_filtering(
    h, samplesize.exposure = inst$samplesize.exposure[1], samplesize.outcome = out$samplesize.outcome[1],
    units.exposure = "SD", units.outcome = "log odds", causal = "exposure -> outcome"))[1],
    error = function(e) { cat("  Steiger filtering not computed: ", conditionMessage(e), "\n"); NULL })
  list(status = "ok", h = as.data.table(h), res = res, F = (h$beta.exposure / h$se.exposure)^2)
}
results <- list(); inst_all <- list(); trans_log <- list()   # [v2] record every discarded trans instrument
tt <- tab[testable == TRUE]
status_all <- setNames(rep(NA_character_, nrow(tt)), tt$gene)
for (i in seq_len(nrow(tt))) {
  g <- tt$gene[i]; id <- tt$pqtl_id[i]
  cat(sprintf("[%d/%d] %s (%s) ...\n", i, nrow(tt), g, id))
  r <- tryCatch(run_one(g, id), error = function(e) { cat("  failed: ", conditionMessage(e), "\n"); list(status = "error") })
  cat("  ->", r$status, "\n")
  status_all[g] <- r$status
  if (identical(r$status, "ok")) { results[[g]] <- r; inst_all[[g]] <- r$h }
  Sys.sleep(1)
}
status_tab <- copy(tab)[, .(gene, pqtl_id, trait, testable)]
status_tab[testable == FALSE, status := "no_dataset_in_resource"]   # [v2] not assayed in this resource, not "absent from plasma"
status_tab[testable == TRUE, status := status_all[gene]]
status_tab[, testable := NULL]
fwrite(status_tab, file.path(OUT, "P5_pqtl_status.csv"))
if (length(trans_log)) fwrite(rbindlist(trans_log), file.path(OUT, "P5_pqtl_trans_variants.csv"))   # [v2]
if (length(results) == 0) {
  sum_lines <- c(
    "== Plasma pQTL MR (exposure: Sun 2018 plasma proteome, prot-a; outcome: HERMES heart failure) ==",
    sprintf("Genes in the pool %d; with a pQTL in the plasma proteome %d; with a cis instrument 0; MR completed 0", nrow(tab), nrow(tt)),
    "",
    "Status of each gene (no_dataset_in_resource = no data set for this protein in the resource; no_instrument = query successful without variants at P < 5e-8; query_error = query failed; no_cis_instrument = trans-pQTLs only, removed):",
    paste("  ", status_tab$gene, "-", status_tab$status))
  writeLines(sum_lines, file.path(OUT, "P5_pqtl_summary.txt"))
  cat("\n"); cat(sum_lines, sep = "\n"); cat("\nFull status table: output/P5_pqtl_status.csv\n")
  # [v3.5] this is a result and not a failure: the script ends here with a normal message instead of an error
  message("P5 v3 finished: no gene has a cis instrument, so MR was not run; the status table was written to output/P5_pqtl_status.csv")
  quit(save = "no", status = 0)
}

# ---- 3. Summary -------------------------------------------------------------------------------
summ <- rbindlist(lapply(names(results), function(g) {
  r <- results[[g]]; m <- r$res$main
  pick <- function(x, col) if (is.null(x) || !col %in% names(x)) NA_real_ else x[[col]][1]
  data.table(gene = g, pqtl_id = r$h$id.exposure[1], n_iv = nrow(r$h), method = m$method[1],
             beta = m$b[1], se = m$se[1], p = m$pval[1],
             beta_egger = pick(r$res$egger, "b"), p_egger = pick(r$res$egger, "pval"),
             beta_wm = pick(r$res$median, "b"), p_wm = pick(r$res$median, "pval"),
             p_egger_intercept = pick(r$res$pleio, "pval"), p_Q = pick(r$res$het, "Q_pval"),
             steiger_dir = pick(r$res$steiger, "steiger_dir"), steiger_p = pick(r$res$steiger, "steiger_pval"),
             min_F = min(r$F, na.rm = TRUE))
}))
summ[, q_bh := p.adjust(p, "BH")]
setorder(summ, p)
fwrite(summ, file.path(OUT, "P5_pqtl_MR_results.csv"))
fwrite(rbindlist(inst_all, idcol = "gene", fill = TRUE), file.path(OUT, "P5_pqtl_instruments.csv"))
not_in <- tab[testable == FALSE]$gene
sum_lines <- c(
  "== Plasma pQTL MR (exposure: Sun 2018 plasma proteome, prot-a; outcome: HERMES heart failure) ==",
  sprintf("Genes in the pool %d; with a pQTL in the plasma proteome %d; MR completed for %d", nrow(tab), nrow(tt), nrow(summ)),
  sprintf("Nominal P < 0.05: %s", ifelse(any(summ$p < 0.05), paste(summ[p < 0.05]$gene, collapse = ", "), "none")),
  sprintf("BH q < 0.05: %s", ifelse(any(summ$q_bh < 0.05), paste(summ[q_bh < 0.05]$gene, collapse = ", "), "none")),
  sprintf("Smallest instrument F = %.1f (should exceed 10)", min(summ$min_F)),
  "", "Genes not measured in plasma and not testable (not the same as absence of a signal):",
  paste("  ", paste(not_in, collapse = ", "))
)
writeLines(sum_lines, file.path(OUT, "P5_pqtl_summary.txt"))
cat("\n"); cat(sum_lines, sep = "\n")
cat("\n\n"); print(summ[, .(gene, n_iv, beta, se, p, q_bh, min_F)])
cat("\nFull table: output/P5_pqtl_MR_results.csv\n")

# ==============================================================================
# 11_P2b_export_discovery_matrix.R | Export of the discovery expression matrix produced by script 01, and check of the 56 DLRGs on that matrix
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: New script written for the re-check. Reads GSE57338_processed.rds, repeats the DLRG count on that matrix, and exports the matrix in the format read by script 12.
# Inputs: GEO_data/output/GSE57338_processed.rds (script 01), data/gse57338_expr_sym.csv.gz is not required for the export
# Outputs: data/gse57338_expr_sym_M1.csv.gz (used by script 12)
# Runtime: 1 min; internet access required: No
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# ==============================================================================
# ==============================================================================
# P2b_check_M1_matrix.R: differential expression and DLRG count on the matrix produced by script 01 (M1)
# ------------------------------------------------------------------------------
# An archived matrix of an earlier annotation version gave 53 DLRGs with three limma variants, whereas Table S1b lists 56.
# Six of the genes in Table S1b carry current symbols (DDX39A, JPT1, JPT2, H2AZ1, H1-2, H2BC5) that appear under previous
# symbols in the archived matrix (DDX39, H2AFZ, HIST1H1C, HIST1H2BD), and the values of CDV3 and TPM4 differ as well,
# so Table S1b and the archived matrix come from runs with different annotation versions.
# This script reads the output of script 01 (GEO_data/output/GSE57338_processed.rds) and answers two questions:
#   (1) How many DLRGs are obtained from the matrix of script 01 by exact matching, and are they identical to Table S1b?
#   (2) The matrix of script 01 is exported in the format of the archived matrix (symbols in the first column, columns S0 to S312
#       in the order of samples_order.txt), so that the nested cross-validation (script 12) uses the same matrix as the discovery analysis.
#
# Input (relative to the project folder set by DIR):
#   M1_RDS: path to GEO_data/output/GSE57338_processed.rds
#   data/samples_order.txt, data/group.txt, data/lrg_list_Li332.txt andS1b_DLRGs_main_as_submitted.csv
# Requires: limma, data.table
# Output: output/P2b_M1_matrix_check.txt
#         data/gse57338_expr_sym_M1.csv.gz (exported matrix, used by script 12)
# ==============================================================================
suppressPackageStartupMessages({ library(limma); library(data.table) })
DIR <- "."; OUT <- file.path(DIR, "output"); dir.create(OUT, showWarnings = FALSE)
M1_RDS <- "<project folder>"   # <-- set the path here
LFC <- 0.2
if (!file.exists(M1_RDS)) stop("The rds file of script 01 was not found. Set M1_RDS in the script (forward slashes).")

d <- readRDS(M1_RDS); expr <- d$expr; grp <- d$group
cat(sprintf("Matrix of script 01: %d genes x %d samples; groups: %s\n", nrow(expr), ncol(expr),
            paste(names(table(grp)), table(grp), collapse = " / ")))

gsm_order <- readLines(file.path(DIR, "data/samples_order.txt")); gsm_order <- gsm_order[nzchar(gsm_order)]
stopifnot(all(gsm_order %in% colnames(expr)))
expr <- expr[, gsm_order]
y_arch <- as.integer(readLines(file.path(DIR, "data/group.txt")))
y_m1 <- as.integer(grp[gsm_order] == "HF")
cat(sprintf("Groups identical to the archived group.txt: %s\n", all(y_m1 == y_arch)))

lrg <- unique(toupper(trimws(readLines(file.path(DIR, "data/lrg_list_Li332.txt"), warn = FALSE))))
lrg <- lrg[nzchar(lrg)]
sym <- toupper(rownames(expr))
cat(sprintf("Exact matching: %d symbols in the list, %d present in the matrix\n", length(lrg), sum(lrg %in% sym)))
for (g in c("DDX39A", "DDX39", "JPT1", "JPT2", "H2AZ1", "H2AFZ", "H1-2", "HIST1H1C", "H2BC5", "HIST1H2BD", "CDV3", "TPM4"))
  cat(sprintf("  %-10s %s\n", g, if (g %in% sym) "in matrix" else "--"))

s1b <- fread(file.path(DIR, "reference/S1b_DLRGs_main_as_submitted.csv"), skip = 2)
setnames(s1b, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "gid"))
s1b_genes <- unique(toupper(s1b$gid))

design <- model.matrix(~ y_m1)
tt <- topTable(eBayes(lmFit(expr, design)), coef = 2, number = Inf, sort.by = "none")
tt <- as.data.table(tt)          # topTable returns a data.frame, which is converted to a data.table for subsetting by column name
tt[, gid := sym]
dlrg <- tt[adj.P.Val < 0.05 & abs(logFC) > LFC & gid %in% lrg]
sink(file.path(OUT, "P2b_M1_matrix_check.txt"))
cat("== P2b: differential expression check on the matrix of script 01 ==\n")
cat(sprintf("Matrix of script 01 with exact matching: DLRGs = %d\n", nrow(dlrg)))
cat(sprintf("Shared with Table S1b %d; in Table S1b only: %s; in this run only: %s\n",
            length(intersect(dlrg$gid, s1b_genes)),
            paste(setdiff(s1b_genes, dlrg$gid), collapse = ", "),
            paste(setdiff(dlrg$gid, s1b_genes), collapse = ", ")))
m <- merge(dlrg[, .(gid, logFC, FDR = adj.P.Val)], s1b[, .(gid, logFC_s1b = logFC, FDR_s1b = adj.P.Val)], by = "gid")
cat(sprintf("Largest absolute difference for shared genes: logFC %.2e, FDR %.2e\n",
            max(abs(m$logFC - m$logFC_s1b), na.rm = TRUE), max(abs(m$FDR - m$FDR_s1b), na.rm = TRUE)))
sink()
cat(readLines(file.path(OUT, "P2b_M1_matrix_check.txt")))

# ---- Export in the format of the archived matrix ------------------------------------------------------------
colnames(expr) <- paste0("S", seq_len(ncol(expr)) - 1)
out <- data.table(V1 = rownames(expr), as.data.table(round(expr, 6)))
fwrite(out, file.path(DIR, "data", "gse57338_expr_sym_M1.csv.gz"))
cat("\nExported data/gse57338_expr_sym_M1.csv.gz; script 12 can be run with MATRIX_FILE set to this file and LIST_MODE = \"exact\"\n")
# 注：部分内容可能由AI生成

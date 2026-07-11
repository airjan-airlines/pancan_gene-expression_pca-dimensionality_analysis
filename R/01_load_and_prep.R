# =============================================================================
# 01_load_and_prep.R  —  Load expression + SCNA, compute burden, match samples
#
# HEAVY STEP: parses the 397 MB expression matrix ONCE and caches the prepared
# objects to results/*.rds. Every later stage reads the cache, never the raw
# 397 MB file again.
#
# Bug fixes vs original rna-seq.R:
#   (1) Drops the phantom trailing all-NA column in the SCNA table (trailing-tab
#       artifact) explicitly, instead of relying on it being filtered later.
#   (2) Keeps weighted / unweighted burden columns correctly named end-to-end
#       (original line 176 swapped the labels, so Figure 3 / Table S2 actually
#       displayed the UNWEIGHTED burden under a "Weighted" label).
# =============================================================================

source("R/00_setup.R")

prep <- cached("prepared_data", {

  # ---- Expression matrix (heavy) --------------------------------------------
  # Two header rows (id + platform) combined, as in the original.
  header_rows <- fread(PATHS$expr, sep = "\t", nrows = 2, header = FALSE)
  combined_columns <- paste(header_rows[1, ], header_rows[2, ], sep = "_")

  df <- fread(PATHS$expr, sep = "\t", skip = 2, header = FALSE)
  colnames(df) <- combined_columns
  df[, 2:ncol(df)] <- lapply(df[, 2:ncol(df)], as.numeric)
  df[is.na(df)] <- 0
  colnames(df)[1] <- "Gene"

  df <- as.data.frame(df)
  rownames(df) <- df$Gene
  df$Gene <- NULL
  expr <- t(df)                      # samples x genes
  rm(df); gc()

  # ---- SCNA burden ----------------------------------------------------------
  scna <- read.delim(PATHS$scna, header = TRUE, check.names = FALSE,
                     stringsAsFactors = FALSE)
  scna_discrete <- scna[1:84, 10:ncol(scna)]           # rows 1:84 = discrete calls
  # FIX (1): drop phantom trailing all-NA column
  keep <- !vapply(scna_discrete, function(x) all(is.na(x)), logical(1))
  scna_discrete <- scna_discrete[, keep, drop = FALSE]

  weighted_cin   <- colSums(scna_discrete)             # low=1, high=2
  unweighted_cin <- colSums(scna_discrete != 0)        # any aberration = 1
  cin <- data.frame(
    weighted_cin   = weighted_cin,
    unweighted_cin = unweighted_cin,
    row.names      = colnames(scna_discrete)
  )

  # ---- Match samples by 16-char barcode -------------------------------------
  rna_ids  <- tcga16(rownames(expr))
  scna_ids <- substr(rownames(cin), 1, 16)
  shared   <- intersect(rna_ids, scna_ids)

  expr_final <- expr[match(shared, rna_ids), , drop = FALSE]
  cin_final  <- cin[match(shared, scna_ids), , drop = FALSE]
  rownames(cin_final) <- rownames(expr_final)

  # Cancer type = prefix before first "_" in the RNA rowname (e.g. "BRCA_...")
  cancer_type <- substr(rownames(expr_final), 1,
                        regexpr("_", rownames(expr_final)) - 1)

  list(
    expr        = expr_final,        # samples x genes, numeric
    cin         = cin_final,         # weighted_cin, unweighted_cin (CORRECTLY named)
    cancer_type = cancer_type,
    n_samples   = nrow(expr_final),
    n_genes     = ncol(expr_final)
  )
})

message(sprintf("prepared: %d samples x %d genes, %d cancer types",
                prep$n_samples, prep$n_genes, length(unique(prep$cancer_type))))

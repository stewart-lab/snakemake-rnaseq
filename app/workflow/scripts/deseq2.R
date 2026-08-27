#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--counts",    type = "character", help = "Counts matrix CSV (genes x samples)"),
  make_option("--design",    type = "character", help = "Design CSV: sample,condition,<covariates>"),
  make_option("--contrasts", type = "character", help = "Contrasts CSV: control,treatment"),
  make_option("--design-formula", dest = "design_formula", type = "character",
              default = "~ condition",
              help = "DESeq2 design formula, e.g. '~ subject + condition' [default: %default]"),
  make_option("--outdir",    type = "character", help = "Output directory")
)))

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# ---- Parse the design formula ------------------------------------------------
# The formula is user-supplied, so restrict it to the characters an R formula
# needs before handing the text to as.formula().
formula_text <- trimws(opt$design_formula)
if (!grepl("^~[A-Za-z0-9._+*:/^()|,[:space:]-]*$", formula_text)) {
  stop(sprintf(
    "design formula '%s' must start with '~' and use only variable names and the operators + * : / ^ ( ) | ,",
    formula_text))
}
design_formula <- as.formula(formula_text)
formula_vars <- all.vars(design_formula)
if (length(formula_vars) == 0) {
  stop(sprintf("design formula '%s' names no variables (e.g. '~ condition')", formula_text))
}
message(sprintf("[deseq2] design formula: %s", formula_text))

# ---- Read inputs -------------------------------------------------------------
counts    <- as.matrix(read.csv(opt$counts, row.names = 1, check.names = FALSE))
design    <- read.csv(opt$design, stringsAsFactors = FALSE)
contrasts <- read.csv(opt$contrasts, stringsAsFactors = FALSE)

# Align design rows to count columns
rownames(design) <- design$sample
missing_samples <- setdiff(colnames(counts), rownames(design))
if (length(missing_samples) > 0) {
  stop(sprintf("samples in the counts matrix are missing from the design CSV: %s",
               paste(missing_samples, collapse = ", ")))
}
design <- design[colnames(counts), , drop = FALSE]

# ---- Check the formula against the design CSV --------------------------------
# Every variable in the formula must be a column of the design CSV, so e.g. the
# within-subject design "~ subject + condition" needs a `subject` column.
missing_cols <- setdiff(formula_vars, colnames(design))
if (length(missing_cols) > 0) {
  stop(sprintf(
    "design formula '%s' uses %s %s, which %s not %s of the design CSV. Columns in the design CSV: %s.",
    formula_text,
    if (length(missing_cols) > 1) "variables" else "variable",
    paste(sprintf("'%s'", missing_cols), collapse = ", "),
    if (length(missing_cols) > 1) "are" else "is",
    if (length(missing_cols) > 1) "columns" else "a column",
    paste(sprintf("'%s'", colnames(design)), collapse = ", ")))
}
if (!"condition" %in% formula_vars) {
  stop(sprintf(paste("design formula '%s' must include 'condition': the contrasts CSV",
                     "names condition levels to compare, and each contrast is tested",
                     "on the condition coefficients."), formula_text))
}

# Every design variable is treated as categorical: a numeric-looking subject or
# batch ID is a group label, not a continuous covariate.
for (v in formula_vars) {
  values <- design[[v]]
  blank <- is.na(values) | trimws(as.character(values)) == ""
  if (any(blank)) {
    stop(sprintf("design CSV column '%s' is empty for sample(s): %s",
                 v, paste(rownames(design)[blank], collapse = ", ")))
  }
  design[[v]] <- factor(values)
  if (nlevels(design[[v]]) < 2) {
    stop(sprintf(
      "design CSV column '%s' has only one value ('%s') across the samples being analyzed, so it cannot be used in the design formula",
      v, levels(design[[v]])[1]))
  }
}

# ---- Build and run DESeq2 ----------------------------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData   = design,
  design    = design_formula
)
dds <- DESeq(dds)

# ---- Size factors (one CSV: sample,size_factor) ------------------------------
sf <- sizeFactors(dds)
sf_df <- data.frame(sample = names(sf), size_factor = as.numeric(sf))
sf_out <- file.path(opt$outdir, "size_factors.csv")
write.csv(sf_df, sf_out, row.names = FALSE)
message(sprintf("[deseq2] wrote %s", sf_out))

# ---- Normalized counts matrix (keyed by ensembl gene ID) ---------------------
norm_counts <- counts(dds, normalized = TRUE)

write.csv(as.data.frame(norm_counts),
          file.path(opt$outdir, "normalized_counts.csv"), row.names = TRUE)
message(sprintf("[deseq2] wrote %s",
                file.path(opt$outdir, "normalized_counts.csv")))

# ---- One results table per contrast ------------------------------------------
for (i in seq_len(nrow(contrasts))) {
  ctrl <- contrasts$control[i]
  trt  <- contrasts$treatment[i]

  res <- results(dds, contrast = c("condition", trt, ctrl))
  res <- res[order(res$padj), ]
  res_df <- as.data.frame(res)

  # Append normalized counts for this contrast's control + treatment samples.
  ctrl_samples <- rownames(design)[design$condition == ctrl]
  trt_samples  <- rownames(design)[design$condition == trt]
  keep_samples <- c(ctrl_samples, trt_samples)
  res_df <- cbind(res_df,
                  norm_counts[rownames(res_df), keep_samples, drop = FALSE])

  fname <- sprintf("%s_vs_%s.csv", trt, ctrl)
  write.csv(res_df, file.path(opt$outdir, fname), row.names = TRUE)

  message(sprintf("[deseq2] wrote %s (%d genes)",
                  file.path(opt$outdir, fname), nrow(res_df)))
}

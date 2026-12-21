suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

# Input files & CLI parameters (retaining original defaults when invoked without flags)
count_file <- get_arg("--counts", "part_4/results/pilot/zotu_table.tsv")
metadata_file <- get_arg("--metadata", "part_4/sample_metadata.csv")
out_dir <- get_arg("--out", "part_4/results/deseq2")
prev_cut <- as.numeric(get_arg("--prevalence", "0.10"))
analysis_mode <- get_arg("--analysis", "unadjusted")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read count table (.tsv or .csv)
sep_char <- if (grepl("\\.csv$", count_file, ignore.case = TRUE)) "," else "\t"
counts <- read.table(
  count_file,
  header = TRUE,
  sep = sep_char,
  row.names = 1,
  check.names = FALSE,
  comment.char = "",
  quote = "\""
)
metadata <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)

# Match sample order
metadata$sample_id <- trimws(as.character(metadata$sample_id))
rownames(metadata) <- metadata$sample_id
common_samples <- intersect(colnames(counts), rownames(metadata))
if (length(common_samples) == 0) {
  stop("No matching sample_ids between counts and metadata.")
}
counts <- counts[, common_samples, drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

if (analysis_mode %in% c("adjusted", "adjusted_center")) {
  metadata$age_years <- suppressWarnings(as.numeric(metadata$age_years))
  metadata$sex <- factor(trimws(as.character(metadata$sex)), levels = c("F", "M"))
  keep_s <- !is.na(metadata$age_years) & !is.na(metadata$sex)
  if (analysis_mode == "adjusted_center") {
    if (!"center" %in% names(metadata)) stop("Column 'center' required for adjusted_center.")
    metadata$center <- factor(trimws(as.character(metadata$center)))
    keep_s <- keep_s & !is.na(metadata$center)
  }
  counts <- counts[, keep_s, drop = FALSE]
  metadata <- metadata[keep_s, , drop = FALSE]
}

stopifnot(identical(rownames(metadata), colnames(counts)))
stopifnot(!any(is.na(metadata$group)))

# Prepare raw integer count matrix
count_matrix <- as.matrix(counts)
storage.mode(count_matrix) <- "integer"

# Apply shared 10% prevalence filter (rowMeans(counts > 0) >= prev_cut)
prev_vec <- rowMeans(count_matrix > 0)
keep_features <- prev_vec >= prev_cut
count_matrix <- count_matrix[keep_features, , drop = FALSE]
if (nrow(count_matrix) == 0) {
  stop("No features passed prevalence filter: ", prev_cut)
}

# Detect binary Pooled IBD vs Control or 3-group subtype contrast
gvals <- unique(trimws(as.character(metadata$group)))
if (all(gvals %in% c("Control", "IBD"))) {
  metadata$group <- factor(trimws(as.character(metadata$group)), levels = c("Control", "IBD"))
  comparisons <- list(IBD_vs_Control = c("group", "IBD", "Control"))
} else {
  metadata$group <- factor(
    trimws(as.character(metadata$group)),
    levels = c("Control", "Crohns", "Ulcerative_colitis")
  )
  comparisons <- list(
    Crohns_vs_Control = c("group", "Crohns", "Control"),
    UC_vs_Control = c("group", "Ulcerative_colitis", "Control"),
    Crohns_vs_UC = c("group", "Crohns", "Ulcerative_colitis")
  )
}

design_formula <- switch(
  analysis_mode,
  adjusted = ~ age_years + sex + group,
  adjusted_center = ~ age_years + sex + center + group,
  ~ group
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = design_formula
)

cat("Samples:", ncol(dds), "\n")
cat("Features after", prev_cut, "prevalence filtering:", nrow(dds), "\n")

# Run DESeq2 with sfType = "poscounts" so sparse microbiome zeros do not distort size factors
dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)

for (comparison in names(comparisons)) {
  res <- results(dds, contrast = comparisons[[comparison]], alpha = 0.05)

  result_df <- as.data.frame(res)
  result_df$feature_id <- rownames(result_df)
  result_df$ZOTU_ID <- rownames(result_df)
  lead_cols <- c("feature_id", "ZOTU_ID")
  result_df <- result_df[, c(lead_cols, setdiff(names(result_df), lead_cols))]
  result_df <- result_df[order(result_df$padj, na.last = TRUE), ]

  write.csv(
    result_df,
    file = file.path(out_dir, paste0(comparison, ".csv")),
    row.names = FALSE
  )

  cat(comparison, "- Significant features (padj < 0.05):",
      sum(res$padj < 0.05, na.rm = TRUE), "\n")
}

normalized <- counts(dds, normalized = TRUE)
write.csv(normalized, file = file.path(out_dir, "normalized_counts.csv"))
capture.output(summary(dds), file = file.path(out_dir, "DESeq2_summary.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

cat("\nDESeq2 analysis completed successfully.\n")
cat("Results directory:", out_dir, "\n")

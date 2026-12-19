library(DESeq2)

# Input files
count_file <- "part_4/results/pilot/zotu_table.tsv"
metadata_file <- "part_4/sample_metadata.csv"

# Output directory
out_dir <- "part_4/results/deseq2"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# Read data
counts <- read.delim(count_file, row.names=1, check.names=FALSE)
metadata <- read.csv(metadata_file, stringsAsFactors=FALSE)

# Match sample order
rownames(metadata) <- metadata$sample_id
metadata <- metadata[colnames(counts), , drop=FALSE]

# Validate data
stopifnot(identical(rownames(metadata), colnames(counts)))
stopifnot(!any(is.na(metadata$group)))

# Prepare count matrix
count_matrix <- as.matrix(counts)
storage.mode(count_matrix) <- "integer"

# Define groups
metadata$group <- factor(
  metadata$group,
  levels=c("Control", "Crohns", "Ulcerative_colitis")
)

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData=count_matrix,
  colData=metadata,
  design=~group
)

# Filter low abundance ZOTUs
dds <- dds[rowSums(counts(dds)) >= 10, ]

cat("Samples:", ncol(dds), "\n")
cat("ZOTUs after filtering:", nrow(dds), "\n")

# Run DESeq2
dds <- DESeq(dds)

# Differential abundance comparisons
comparisons <- list(
  Crohns_vs_Control=c("group", "Crohns", "Control"),
  UC_vs_Control=c("group", "Ulcerative_colitis", "Control"),
  Crohns_vs_UC=c("group", "Crohns", "Ulcerative_colitis")
)

for (comparison in names(comparisons)) {
  res <- results(dds, contrast=comparisons[[comparison]])

  result_df <- as.data.frame(res)
  result_df$ZOTU_ID <- rownames(result_df)
  result_df <- result_df[, c("ZOTU_ID", setdiff(names(result_df), "ZOTU_ID"))]

  result_df <- result_df[order(result_df$padj, na.last=TRUE), ]

  write.csv(
    result_df,
    file=file.path(out_dir, paste0(comparison, ".csv")),
    row.names=FALSE
  )

  cat(comparison, "- Significant ZOTUs:",
      sum(res$padj < 0.05, na.rm=TRUE), "\n")
}

# Save normalized counts
normalized <- counts(dds, normalized=TRUE)
write.csv(normalized, file=file.path(out_dir, "normalized_counts.csv"))

# Save summary
capture.output(summary(dds), file=file.path(out_dir, "DESeq2_summary.txt"))
capture.output(sessionInfo(), file=file.path(out_dir, "sessionInfo.txt"))

cat("\nDESeq2 analysis completed successfully.\n")
cat("Results directory:", out_dir, "\n")

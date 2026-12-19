.libPaths(c("~/R/library", .libPaths()))

library(LinDA)

# Paths
count_file <- "part_4/results/pilot/zotu_table.tsv"
metadata_file <- "part_4/sample_metadata.csv"
output_dir <- "part_4/results/linda_crohns_vs_uc"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Read data
otu_tab <- read.delim(
  count_file,
  row.names = 1,
  check.names = FALSE
)

meta <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE
)

# Match metadata with count table
rownames(meta) <- meta$sample_id
meta <- meta[colnames(otu_tab), , drop = FALSE]


# Keep only Crohns and Ulcerative Colitis
keep <- meta$group %in% c("Crohns", "Ulcerative_colitis")
meta <- meta[keep, , drop = FALSE]
otu_tab <- otu_tab[, rownames(meta), drop = FALSE]

# Set Ulcerative Colitis as reference
meta$group <- factor(
  meta$group,
  levels = c("Ulcerative_colitis", "Crohns")
)

# Validate data
stopifnot(identical(rownames(meta), colnames(otu_tab)))
stopifnot(!any(is.na(meta$group)))

# Run LinDA
cat("Running LinDA on", ncol(otu_tab), "samples...\n")

linda_result <- linda(
  otu.tab = otu_tab,
  meta = meta,
  formula = "~ group",
  type = "count",
  adaptive = TRUE,
  prev.cut = 0.1,
  p.adj.method = "BH",
  alpha = 0.05,
  n.cores = 1
)

# Save results
for (comparison in names(linda_result$output)) {
  result <- linda_result$output[[comparison]]
  result$ZOTU <- rownames(result)

  result <- result[order(result$padj), ]

  write.csv(
    result,
    file = file.path(
      output_dir,
      paste0(gsub("[^A-Za-z0-9]+", "_", comparison), ".csv")
    ),
    row.names = FALSE
  )

  cat(
    comparison,
    "- Significant ZOTUs:",
    sum(result$reject, na.rm = TRUE),
    "\n"
  )
}

# Save summary
summary_data <- data.frame(
  Comparison = names(linda_result$output),
  Tested_ZOTUs = sapply(linda_result$output, nrow),
  Significant_ZOTUs = sapply(
    linda_result$output,
    function(x) sum(x$reject, na.rm = TRUE)
  )
)

write.csv(
  summary_data,
  file = file.path(output_dir, "linda_summary.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

cat("\nLinDA analysis completed successfully.\n")

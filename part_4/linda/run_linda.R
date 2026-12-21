.libPaths(c("~/R/library", .libPaths()))

suppressPackageStartupMessages(library(LinDA))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

# Paths & CLI parameters (retaining original defaults when invoked without flags)
count_file <- get_arg("--counts", "part_4/results/pilot/zotu_table.tsv")
metadata_file <- get_arg("--metadata", "part_4/sample_metadata.csv")
output_dir <- get_arg("--out", "part_4/results/linda")
prev_cut <- as.numeric(get_arg("--prevalence", "0.10"))
analysis_mode <- get_arg("--analysis", "unadjusted")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

sep_char <- if (grepl("\\.csv$", count_file, ignore.case = TRUE)) "," else "\t"
otu_tab <- read.table(
  count_file,
  header = TRUE,
  sep = sep_char,
  row.names = 1,
  check.names = FALSE,
  comment.char = "",
  quote = "\""
)

meta <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Match metadata with count table
meta$sample_id <- trimws(as.character(meta$sample_id))
rownames(meta) <- meta$sample_id
common_samples <- intersect(colnames(otu_tab), rownames(meta))
if (length(common_samples) == 0) {
  stop("No matching sample_ids between counts and metadata.")
}
otu_tab <- otu_tab[, common_samples, drop = FALSE]
meta <- meta[common_samples, , drop = FALSE]

if (analysis_mode %in% c("adjusted", "adjusted_center")) {
  meta$age_years <- suppressWarnings(as.numeric(meta$age_years))
  meta$sex <- factor(trimws(as.character(meta$sex)), levels = c("F", "M"))
  keep_s <- !is.na(meta$age_years) & !is.na(meta$sex)
  if (analysis_mode == "adjusted_center") {
    if (!"center" %in% names(meta)) stop("Column 'center' required for adjusted_center.")
    meta$center <- factor(trimws(as.character(meta$center)))
    keep_s <- keep_s & !is.na(meta$center)
  }
  otu_tab <- otu_tab[, keep_s, drop = FALSE]
  meta <- meta[keep_s, , drop = FALSE]
}

# Support binary Pooled IBD vs Control (primary benchmark) and 3-group subtype contrast
gvals <- unique(trimws(as.character(meta$group)))
if (all(gvals %in% c("Control", "IBD"))) {
  meta$group <- factor(trimws(as.character(meta$group)), levels = c("Control", "IBD"))
} else {
  meta$group <- factor(
    trimws(as.character(meta$group)),
    levels = c("Control", "Crohns", "Ulcerative_colitis")
  )
}

stopifnot(identical(rownames(meta), colnames(otu_tab)))
stopifnot(!any(is.na(meta$group)))

formula_str <- switch(
  analysis_mode,
  adjusted = "~ group + age_years + sex",
  adjusted_center = "~ group + age_years + sex + center",
  "~ group"
)

cat("Running LinDA on", ncol(otu_tab), "samples with formula", formula_str, "...\n")

linda_result <- linda(
  otu.tab = otu_tab,
  meta = meta,
  formula = formula_str,
  type = "count",
  adaptive = TRUE,
  prev.cut = prev_cut,
  p.adj.method = "BH",
  alpha = 0.05,
  n.cores = 1
)

for (comparison in names(linda_result$output)) {
  result <- linda_result$output[[comparison]]
  result$feature_id <- rownames(result)
  result$ZOTU <- rownames(result)
  lead_cols <- c("feature_id", "ZOTU")
  result <- result[, c(lead_cols, setdiff(names(result), lead_cols))]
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
    "- Significant features:",
    sum(result$reject, na.rm = TRUE),
    "\n"
  )
}

summary_data <- data.frame(
  Comparison = names(linda_result$output),
  Tested_Features = sapply(linda_result$output, nrow),
  Significant_Features = sapply(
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

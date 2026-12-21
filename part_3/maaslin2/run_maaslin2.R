args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

counts_file <- get_arg("--counts")
meta_file   <- get_arg("--metadata")
outdir      <- get_arg("--out")
analysis    <- get_arg("--analysis")
min_prev    <- suppressWarnings(as.numeric(get_arg("--prevalence", "0.10")))

if (any(vapply(list(counts_file, meta_file, outdir, analysis),
               is.null, logical(1)))) {
  stop(paste(
    "Usage:",
    "Rscript run_maaslin2.R --counts counts.tsv --metadata metadata.csv",
    "--out output_dir --analysis adjusted|unadjusted_complete|unadjusted_all"
  ))
}

valid_analyses <- c("adjusted", "adjusted_center", "unadjusted_complete", "unadjusted_all")
if (!analysis %in% valid_analyses) stop("Invalid analysis mode.")
if (!is.finite(min_prev) || min_prev < 0 || min_prev > 1)
  stop("--prevalence must be between 0 and 1.")

if (!requireNamespace("Maaslin2", quietly = TRUE))
  stop("Missing R package: Maaslin2.")

if (!file.exists(counts_file) || !file.exists(meta_file))
  stop("Counts or metadata file not found.")

if (file.exists(outdir))
  stop("Output directory already exists. Choose a new output directory.")

# ------------------------------------------------------------
# 1. Read and validate the feature table
# ------------------------------------------------------------

x <- read.delim(
  counts_file, check.names = FALSE,
  comment.char = "", stringsAsFactors = FALSE
)

if (ncol(x) < 2) stop("Counts table must contain feature IDs and samples.")

feature_ids <- as.character(x[[1]])

if (anyNA(feature_ids) || any(feature_ids == ""))
  stop("Feature IDs contain missing or empty values.")

if (anyDuplicated(feature_ids))
  stop("Duplicate feature IDs detected. No automatic renaming will be performed.")

sample_ids <- names(x)[-1]

if (anyNA(sample_ids) || any(sample_ids == "") || anyDuplicated(sample_ids))
  stop("Sample column names are missing, empty, or duplicated.")

if (any(sample_ids == "feature_id"))
  stop("Unexpected sample column named feature_id.")

mat <- as.matrix(x[, -1, drop = FALSE])
suppressWarnings(storage.mode(mat) <- "numeric")

if (any(!is.finite(mat)) || any(mat < 0))
  stop("Counts must be finite, non-negative numbers.")

if (any(abs(mat - round(mat)) > 1e-8))
  stop("Count table contains non-integer values.")

rownames(mat) <- feature_ids
colnames(mat) <- sample_ids
storage.mode(mat) <- "numeric"

if (any(colSums(mat) <= 0))
  stop("At least one sample has zero total counts.")

# ------------------------------------------------------------
# 2. Read and validate metadata
# ------------------------------------------------------------

meta <- read.csv(
  meta_file, check.names = FALSE,
  stringsAsFactors = FALSE
)

required <- c("sample_id", "group", "age_years", "sex")

if (!all(required %in% names(meta)))
  stop("Metadata must contain: sample_id, group, age_years, sex.")

if (anyNA(meta$sample_id) || any(meta$sample_id == "") ||
    anyDuplicated(meta$sample_id))
  stop("Metadata sample IDs are missing, empty, or duplicated.")

missing_metadata <- setdiff(sample_ids, meta$sample_id)
extra_metadata <- setdiff(meta$sample_id, sample_ids)

if (length(missing_metadata) > 0 || length(extra_metadata) > 0) {
  stop(
    "Sample ID mismatch. Missing metadata IDs: ",
    length(missing_metadata),
    "; extra metadata IDs: ",
    length(extra_metadata)
  )
}

meta <- meta[match(sample_ids, meta$sample_id), , drop = FALSE]

if (!identical(as.character(meta$sample_id), sample_ids))
  stop("Could not align metadata to count-table sample order.")

meta$group <- trimws(as.character(meta$group))
if (all(meta$group %in% c("Control", "IBD"))) {
  expected_groups <- c("Control", "IBD")
} else {
  expected_groups <- c("Control", "Crohns", "Ulcerative_colitis")
}

if (anyNA(meta$group) || any(!meta$group %in% expected_groups))
  stop("Unexpected or missing group labels.")

meta$group <- factor(meta$group, levels = expected_groups)

meta$age_years <- suppressWarnings(as.numeric(meta$age_years))

if (any(!is.na(meta$age_years) & !is.finite(meta$age_years)))
  stop("Invalid age values detected.")

if (anyNA(meta$sex) || any(!meta$sex %in% c("F", "M")))
  stop("Sex must contain only F and M, without missing values.")

meta$sex <- factor(meta$sex, levels = c("F", "M"))

if (analysis == "adjusted_center") {
  if (!"center" %in% names(meta)) stop("Metadata must contain 'center' for adjusted_center.")
  meta$center <- factor(trimws(as.character(meta$center)))
}

# ------------------------------------------------------------
# 3. Select samples according to analysis design
# ------------------------------------------------------------

if (analysis %in% c("adjusted", "adjusted_center", "unadjusted_complete")) {
  keep <- !is.na(meta$age_years) & !is.na(meta$sex)
} else {
  keep <- rep(TRUE, nrow(meta))
}

excluded_samples <- as.character(meta$sample_id[!keep])

mat <- mat[, keep, drop = FALSE]
meta <- meta[keep, , drop = FALSE]

if (ncol(mat) < 3) stop("Fewer than 3 samples remain.")

if (any(table(meta$group) == 0))
  stop("At least one group has no retained samples.")

# ------------------------------------------------------------
# 4. Define the statistical model
# ------------------------------------------------------------

if (analysis == "adjusted") {
  fixed_effects <- c("group", "age_years", "sex")
  reference <- c("group,Control", "sex,F")
  formula_text <- "group + age_years + sex"
} else if (analysis == "adjusted_center") {
  center_ref <- levels(meta$center)[1]
  fixed_effects <- c("group", "age_years", "sex", "center")
  reference <- c("group,Control", "sex,F", paste0("center,", center_ref))
  formula_text <- "group + age_years + sex + center"
} else {
  fixed_effects <- c("group")
  reference <- c("group,Control")
  formula_text <- "group"
}

# ------------------------------------------------------------
# 5. Create output and feature aliases
# ------------------------------------------------------------

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

safe_ids <- sprintf("DBL_%05d", seq_len(nrow(mat)))

feature_map <- data.frame(
  alias = safe_ids,
  feature_id = rownames(mat),
  stringsAsFactors = FALSE
)

write.csv(
  feature_map,
  file.path(outdir, "feature_id_map.csv"),
  row.names = FALSE
)

# MaAsLin2 expects samples in rows and features in columns.
input_data <- as.data.frame(t(mat), check.names = FALSE)
colnames(input_data) <- safe_ids
rownames(input_data) <- colnames(mat)

input_metadata <- as.data.frame(meta)
rownames(input_metadata) <- input_metadata$sample_id
input_metadata$sample_id <- NULL

# Record prevalence before MaAsLin2 filtering.
prevalence <- rowMeans(mat > 0)

prevalence_audit <- data.frame(
  feature_id = rownames(mat),
  prevalence = prevalence,
  present_samples = rowSums(mat > 0),
  total_samples = ncol(mat),
  meets_min_prevalence = prevalence >= min_prev
)

write.csv(
  prevalence_audit,
  file.path(outdir, "input_prevalence_audit.csv"),
  row.names = FALSE
)

writeLines(
  as.character(colnames(mat)),
  file.path(outdir, "analysis_sample_ids.txt")
)

writeLines(
  excluded_samples,
  file.path(outdir, "excluded_sample_ids.txt")
)

write.csv(
  meta,
  file.path(outdir, "analysis_metadata.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Save run configuration
# ------------------------------------------------------------

run_info <- c(
  paste("Analysis:", analysis),
  paste("Model:", formula_text),
  paste("Samples retained:", ncol(mat)),
  paste("Samples excluded:", length(excluded_samples)),
  paste("Features input:", nrow(mat)),
  paste("Total counts:", sum(mat)),
  paste("Minimum prevalence:", min_prev),
  "Normalization: TSS",
  "Transformation: LOG",
  "Analysis method: LM",
  "Multiple testing correction: BH",
  "Reference group: Control",
  if (analysis == "adjusted") "Reference sex: F",
  paste("Group counts:", paste(names(table(meta$group)),
                                as.integer(table(meta$group)),
                                collapse = "; ")),
  paste("MaAsLin2 version:",
        as.character(utils::packageVersion("Maaslin2"))),
  paste("R version:", R.version.string)
)

writeLines(run_info, file.path(outdir, "run_info.txt"))

# ------------------------------------------------------------
# 7. Run MaAsLin2
# ------------------------------------------------------------

native_out <- file.path(outdir, "native")

fit <- Maaslin2::Maaslin2(
  input_data = input_data,
  input_metadata = input_metadata,
  output = native_out,
  fixed_effects = fixed_effects,
  reference = reference,
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  min_prevalence = min_prev,
  correction = "BH",
  plot_heatmap = FALSE,
  plot_scatter = FALSE,
  cores = 1
)

native_file <- file.path(native_out, "all_results.tsv")

if (!file.exists(native_file))
  stop("MaAsLin2 did not produce all_results.tsv. Inspect native output.")

results <- read.delim(
  native_file, check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"feature" %in% names(results))
  stop("MaAsLin2 results do not contain a feature column.")

results$feature_id <- feature_map$feature_id[
  match(results$feature, feature_map$alias)
]

if (anyNA(results$feature_id))
  stop("Could not map every MaAsLin2 feature alias to its original ID.")

write.table(
  results,
  file.path(outdir, "maaslin2_results_with_original_ids.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "sessionInfo.txt")
)

cat("\nMaAsLin2 analysis completed successfully.\n")
cat("Analysis:", analysis, "\n")
cat("Samples:", ncol(mat), "\n")
cat("Features:", nrow(mat), "\n")
cat("Results:", native_file, "\n")

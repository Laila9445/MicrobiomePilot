args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

counts_file <- get_arg("--counts")
meta_file   <- get_arg("--metadata")
outdir      <- get_arg("--out")
analysis    <- get_arg("--analysis")
cut         <- as.numeric(get_arg("--prevalence", "0.10"))
p_adjust    <- get_arg("--p-adjust", "holm")

if (is.null(counts_file) || is.null(meta_file) ||
    is.null(outdir) || is.null(analysis)) {
  stop(
    "Usage: Rscript run_ancombc2.R --counts counts.tsv ",
    "--metadata metadata.csv --out output_dir ",
    "--analysis adjusted|unadjusted_complete|unadjusted_all"
  )
}

if (!analysis %in% c("adjusted", "adjusted_center",
                     "unadjusted_complete", "unadjusted_all")) {
  stop("Invalid analysis mode.")
}

if (!is.finite(cut) || cut < 0 || cut > 1) {
  stop("--prevalence must be between 0 and 1.")
}

if (!file.exists(counts_file)) stop("Counts file not found: ", counts_file)
if (!file.exists(meta_file)) stop("Metadata file not found: ", meta_file)
if (dir.exists(outdir)) {
  stop("Output directory already exists. Choose a new output path: ", outdir)
}

for (p in c("ANCOMBC", "TreeSummarizedExperiment", "S4Vectors")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Missing required package: ", p)
  }
}

read_counts <- function(path) {
  x <- read.delim(
    path, check.names = FALSE,
    comment.char = "", stringsAsFactors = FALSE
  )

  if (ncol(x) < 2) {
    stop("Counts table must contain feature IDs and sample columns.")
  }

  ids <- as.character(x[[1]])
  if (anyNA(ids) || any(!nzchar(trimws(ids)))) {
    stop("Feature IDs contain missing or empty values.")
  }
  if (anyDuplicated(ids)) stop("Duplicate feature IDs in counts table.")

  x[[1]] <- NULL
  m <- as.matrix(x)
  suppressWarnings(storage.mode(m) <- "numeric")
  rownames(m) <- ids

  if (any(!is.finite(m)) || any(m < 0) ||
      any(m != round(m))) {
    stop("Counts must be finite, non-negative integers.")
  }

  if (is.null(colnames(m)) || anyNA(colnames(m)) ||
      any(!nzchar(trimws(colnames(m))))) {
    stop("Sample IDs in counts table are missing or empty.")
  }
  if (anyDuplicated(colnames(m))) {
    stop("Duplicate sample IDs in counts table.")
  }

  m
}

counts <- read_counts(counts_file)
meta <- read.csv(
  meta_file, check.names = FALSE,
  stringsAsFactors = FALSE
)

required <- c("sample_id", "group", "age_years", "sex")
if (!all(required %in% names(meta))) {
  stop("Metadata must contain: ", paste(required, collapse = ", "))
}

meta$sample_id <- trimws(as.character(meta$sample_id))
if (anyNA(meta$sample_id) || any(!nzchar(meta$sample_id))) {
  stop("Metadata contains missing or empty sample IDs.")
}
if (anyDuplicated(meta$sample_id)) {
  stop("Duplicate sample IDs in metadata.")
}

count_ids <- colnames(counts)
metadata_ids <- meta$sample_id

missing_metadata <- setdiff(count_ids, metadata_ids)
extra_metadata <- setdiff(metadata_ids, count_ids)

if (length(missing_metadata) > 0 || length(extra_metadata) > 0) {
  stop(
    "Sample IDs do not match exactly.\n",
    "Missing from metadata: ", paste(missing_metadata, collapse = ", "),
    "\nExtra in metadata: ", paste(extra_metadata, collapse = ", ")
  )
}

meta <- meta[match(count_ids, meta$sample_id), , drop = FALSE]
stopifnot(identical(meta$sample_id, count_ids))

meta$group <- trimws(as.character(meta$group))
if (all(meta$group %in% c("Control", "IBD"))) {
  allowed_groups <- c("Control", "IBD")
} else {
  allowed_groups <- c("Control", "Crohns", "Ulcerative_colitis")
}

if (anyNA(meta$group) || any(!meta$group %in% allowed_groups)) {
  stop("Unexpected or missing group labels.")
}

meta$group <- factor(meta$group, levels = allowed_groups)

suppressWarnings(meta$age_years <- as.numeric(meta$age_years))
if (any(!is.na(meta$age_years) & !is.finite(meta$age_years))) {
  stop("Age contains non-finite values.")
}

meta$sex <- trimws(as.character(meta$sex))
if (anyNA(meta$sex) || any(!meta$sex %in% c("F", "M"))) {
  stop("Sex must contain only F or M, with no missing values.")
}
meta$sex <- factor(meta$sex, levels = c("F", "M"))

if (analysis == "adjusted_center") {
  if (!"center" %in% names(meta)) stop("Metadata must contain 'center' for adjusted_center.")
  meta$center <- factor(trimws(as.character(meta$center)))
}

original_samples <- meta$sample_id
if (analysis %in% c("adjusted", "adjusted_center", "unadjusted_complete")) {
  keep <- !is.na(meta$age_years)
} else {
  keep <- rep(TRUE, nrow(meta))
}

excluded_samples <- meta$sample_id[!keep]
meta <- meta[keep, , drop = FALSE]
counts <- counts[, keep, drop = FALSE]

if (ncol(counts) < 3) stop("Fewer than 3 samples remain.")
if (any(table(meta$group) == 0)) {
  stop("At least one group has no samples after filtering.")
}
if (any(colSums(counts) == 0)) {
  stop("At least one sample has zero library size.")
}

if (analysis == "adjusted") {
  fix_formula <- "group + age_years + sex"
} else if (analysis == "adjusted_center") {
  fix_formula <- "group + age_years + sex + center"
} else {
  fix_formula <- "group"
}

prevalence <- rowMeans(counts > 0)
prevalence_audit <- data.frame(
  feature_id = rownames(counts),
  prevalence = prevalence,
  present_samples = rowSums(counts > 0),
  passes_prevalence_cutoff = prevalence >= cut
)

message("Analysis mode: ", analysis)
message("Model formula: ", fix_formula)
message("Samples retained: ", ncol(counts))
message("Samples excluded: ", length(excluded_samples))
message("Features before prevalence filtering: ", nrow(counts))
message("Prevalence cutoff: ", cut)
message("Group counts:")
print(table(meta$group))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

write.csv(prevalence_audit,
          file.path(outdir, "prevalence_audit.csv"),
          row.names = FALSE)

write.csv(meta,
          file.path(outdir, "analysis_metadata.csv"),
          row.names = FALSE)

writeLines(meta$sample_id,
           file.path(outdir, "analysis_sample_ids.txt"))

if (length(excluded_samples) > 0) {
  writeLines(excluded_samples,
             file.path(outdir, "excluded_sample_ids.txt"))
}

tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
  assays = list(counts = counts),
  colData = S4Vectors::DataFrame(
    meta, row.names = meta$sample_id
  )
)

message("Starting ANCOM-BC2...")
message("This may take some time.")

multi_group <- nlevels(meta$group) > 2L

result <- ANCOMBC::ancombc2(
  data = tse,
  assay_name = "counts",
  tax_level = NULL,
  fix_formula = fix_formula,
  group = "group",
  p_adj_method = p_adjust,
  prv_cut = cut,
  lib_cut = 0,
  struc_zero = TRUE,
  neg_lb = TRUE,
  alpha = 0.05,
  global = multi_group,
  pairwise = multi_group,
  dunnet = multi_group,
  pseudo_sens = TRUE,
  n_cl = 1,
  verbose = TRUE
)

saveRDS(result, file.path(outdir, "ancombc2_result.rds"))

export_result <- function(object, element, filename) {
  tab <- object[[element]]
  if (is.null(tab)) {
    message("No result table returned for: ", element)
    return(invisible(NULL))
  }

  tab <- as.data.frame(tab)
  if (nrow(tab) == 0) {
    message("Empty result table: ", element)
  }

  write.csv(tab, file.path(outdir, filename), row.names = TRUE)
  message("Exported: ", filename, " (", nrow(tab), " rows)")
}

export_result(result, "res", "ancombc2_main_results.csv")
export_result(result, "res_global", "ancombc2_global_results.csv")
export_result(result, "res_pair", "ancombc2_pairwise_results.csv")
export_result(result, "res_dunn", "ancombc2_dunnett_results.csv")

run_info <- c(
  paste("Analysis:", analysis),
  paste("Formula:", fix_formula),
  paste("Samples before filtering:", length(original_samples)),
  paste("Samples analyzed:", ncol(counts)),
  paste("Samples excluded:", length(excluded_samples)),
  paste("Features analyzed:", nrow(counts)),
  paste("Total counts:", sum(counts)),
  paste("Prevalence cutoff:", cut),
  paste("P-value adjustment:", p_adjust),
  "Group reference: Control",
  "Sex reference: F",
  paste("Group counts:",
        paste(names(table(meta$group)),
              as.integer(table(meta$group)),
              sep = "=", collapse = "; ")),
  "Structural zeros: TRUE",
  "Negative lower-bound: TRUE",
  "Global test: TRUE",
  "Pairwise test: TRUE",
  "Dunnett test: TRUE",
  paste("ANCOMBC version:",
        as.character(utils::packageVersion("ANCOMBC"))),
  paste("R version:", R.version.string)
)

writeLines(run_info, file.path(outdir, "run_info.txt"))

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

message("ANCOM-BC2 analysis completed.")
message("Output directory: ", normalizePath(outdir))


###############################################################################
# MICROBIOME MULTIVERSE
# Differential Abundance Analysis: ALDEx2
#
# Benchmark:
#   Sequence processing: DADA2, MOTHUR, DEBLUR, UNOISE3
#   Taxonomy: SILVA, GTDB
#   Comparison: IBD vs Control
#
# IMPORTANT:
#   1. ALDEx2 receives raw integer feature counts.
#   2. Rows = features; columns = samples.
#   3. Taxonomy is joined AFTER statistical analysis.
#   4. Each sequence-processing method retains its own feature IDs.
#   5. Taxonomy classification does not change ALDEx2 statistics.
#
# Supported inputs:
#   FEATURES_BY_SAMPLES_CSV:
#       DADA2, DEBLUR, UNOISE3
#       First column = feature IDs
#       Remaining columns = samples
#
#   MOTHUR_SHARED:
#       Mothur final .shared file
#
###############################################################################


# ============================================================================
# SECTION 1 - USER CONFIGURATION
# ============================================================================
# TEAMMATE:
# ONLY EDIT THIS SECTION WHEN RUNNING A DIFFERENT BENCHMARK PATH.
# All other sections should remain unchanged.


# ---------------------------------------------------------------------------
# 1.1 Project directory
# ---------------------------------------------------------------------------

project_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)


# ---------------------------------------------------------------------------
# 1.2 Sequence-processing method
# ---------------------------------------------------------------------------
# Enter one of:
# "DADA2", "MOTHUR", "DEBLUR", "UNOISE3"

sequence_method <- "DADA2"


# ---------------------------------------------------------------------------
# 1.3 Feature type
# ---------------------------------------------------------------------------
# DADA2   = ASV
# MOTHUR  = OTU
# DEBLUR  = ASV
# UNOISE3 = ZOTU

feature_type <- "ASV"


# ---------------------------------------------------------------------------
# 1.4 Input format
# ---------------------------------------------------------------------------
# "FEATURES_BY_SAMPLES_CSV" = DADA2 / Deblur / UNOISE3
# "MOTHUR_SHARED"           = Mothur

input_format <- "FEATURES_BY_SAMPLES_CSV"


# ---------------------------------------------------------------------------
# 1.5 Feature table
# ---------------------------------------------------------------------------
# TEAMMATE:
# ENTER THE PATH AND EXACT FILE NAME FOR THE SELECTED METHOD.

feature_table_file <- file.path(
  project_dir,
  "part_3/outputs/dada2/feature_table.csv"
)


# ---------------------------------------------------------------------------
# 1.6 Metadata
# ---------------------------------------------------------------------------

metadata_file <- file.path(
  project_dir,
  "part_4/sample_metadata.csv"
)

sample_id_column <- "sample_id"
group_column <- "group"


# ---------------------------------------------------------------------------
# 1.7 Biological comparison
# ---------------------------------------------------------------------------
# Crohn's + UC = IBD
# IBD vs Control

ibd_labels <- c("IBD", "Crohns", "Ulcerative_colitis", "UC", "CD")
control_label <- "Control"
control_labels <- c("Control", "control", "nonIBD")

comparison_name <- "IBD_vs_Control"

group_order <- c("Control", "IBD")


# ---------------------------------------------------------------------------
# 1.8 Taxonomy classifier
# ---------------------------------------------------------------------------
# TEAMMATE:
# Enter "SILVA" or "GTDB".
#
# IMPORTANT:
# The classifier is used ONLY for post-analysis annotation.

taxonomy_classifier <- "SILVA"

# Enter the taxonomy file produced by the selected classifier.
# Use NULL if annotation is not available yet.

taxonomy_file <- NULL

# Taxonomy feature ID column:
taxonomy_feature_id_column <- "feature_id"

# Change these two names if your taxonomy file uses different columns.
# Use NULL if the corresponding column does not exist.

taxonomy_level_column <- "taxonomic_level"
taxonomy_name_column <- "taxon"


# ---------------------------------------------------------------------------
# 1.9 Statistical parameters
# ---------------------------------------------------------------------------

mc_samples <- 128

denominator <- "all"

paired_test <- FALSE

prevalence_cutoff <- 0.10

# Fixed seed for reproducibility across benchmark runs.
random_seed <- 20261217


# ---------------------------------------------------------------------------
# 1.10 Output directory & CLI overrides
# ---------------------------------------------------------------------------
# Automatically separates the eight sequence/classifier combinations, while
# accepting CLI flags (--counts, --metadata, --taxonomy, --out, etc.) for
# automated Stage 1 batch benchmarking.

cli_args <- commandArgs(trailingOnly = TRUE)
get_cli_arg <- function(flag, default = NULL) {
  idx <- match(flag, cli_args)
  if (is.na(idx) || idx == length(cli_args)) default else cli_args[[idx + 1L]]
}

sequence_method <- toupper(get_cli_arg("--sequence-method", sequence_method))
default_ftype <- switch(
  sequence_method,
  MOTHUR = "OTU",
  UNOISE3 = "ZOTU",
  "ASV"
)
feature_type <- get_cli_arg("--feature-type", default_ftype)
input_format <- get_cli_arg("--input-format", "FEATURES_BY_SAMPLES_CSV")
feature_table_file <- get_cli_arg("--counts", feature_table_file)
metadata_file <- get_cli_arg("--metadata", metadata_file)
group_column <- get_cli_arg("--group-col", group_column)
comparison_name <- get_cli_arg("--comparison", comparison_name)
taxonomy_classifier <- toupper(get_cli_arg("--taxonomy-classifier", taxonomy_classifier))
tax_cli <- get_cli_arg("--taxonomy", NULL)
if (!is.null(tax_cli) && nzchar(tax_cli)) {
  taxonomy_file <- tax_cli
}
prevalence_cutoff <- as.numeric(get_cli_arg("--prevalence", as.character(prevalence_cutoff)))
mc_samples <- as.integer(get_cli_arg("--mc-samples", as.character(mc_samples)))

output_root <- get_cli_arg(
  "--out",
  file.path(
    project_dir,
    "part_3/outputs/differential_abundance/aldex2",
    sequence_method,
    taxonomy_classifier
  )
)


# ============================================================================
# SECTION 2 - INITIALIZATION AND PACKAGE CHECKS
# ============================================================================

required_packages <- c(
  "ALDEx2",
  "jsonlite"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall ALDEx2 using BiocManager::install('ALDEx2').",
    "\nInstall jsonlite using install.packages('jsonlite')."
  )
}


valid_methods <- c(
  "DADA2",
  "MOTHUR",
  "DEBLUR",
  "UNOISE3"
)

if (!sequence_method %in% valid_methods) {
  stop("Invalid sequence_method.")
}

if (!taxonomy_classifier %in% c("SILVA", "GTDB")) {
  stop("taxonomy_classifier must be SILVA or GTDB.")
}

if (!input_format %in% c(
  "FEATURES_BY_SAMPLES_CSV",
  "MOTHUR_SHARED"
)) {
  stop("Invalid input_format.")
}

if (sequence_method != "MOTHUR" &&
    input_format != "FEATURES_BY_SAMPLES_CSV") {
  stop("DADA2, DEBLUR and UNOISE3 must use FEATURES_BY_SAMPLES_CSV.")
}

if (mc_samples < 128) {
  stop("Use at least 128 Monte Carlo samples for this t-test workflow.")
}

if (prevalence_cutoff < 0 || prevalence_cutoff > 1) {
  stop("prevalence_cutoff must be between 0 and 1.")
}

if (!file.exists(feature_table_file)) {
  stop("Feature table not found: ", feature_table_file)
}

if (!file.exists(metadata_file)) {
  stop("Metadata file not found: ", metadata_file)
}

dir.create(
  output_root,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================================
# SECTION 3 - EXECUTION LOG
# ============================================================================

log_file <- file.path(output_root, "execution.log")

log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")

cat("\n============================================\n")
cat("MICROBIOME MULTIVERSE - ALDEx2\n")
cat("============================================\n")

cat("Sequence method:", sequence_method, "\n")
cat("Feature type:", feature_type, "\n")
cat("Taxonomy classifier:", taxonomy_classifier, "\n")
cat("Comparison:", comparison_name, "\n")
cat("ALDEx2 version:",
    as.character(packageVersion("ALDEx2")), "\n")
cat("R version:", R.version.string, "\n")
cat("Start time:", as.character(Sys.time()), "\n")


# ============================================================================
# SECTION 4 - LOAD AND VALIDATE METADATA
# ============================================================================

metadata <- read.csv(
  metadata_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_metadata_columns <- c(
  sample_id_column,
  group_column
)

if (!all(required_metadata_columns %in% names(metadata))) {
  stop("Required metadata columns are missing.")
}

metadata[[sample_id_column]] <- trimws(
  as.character(metadata[[sample_id_column]])
)

metadata[[group_column]] <- trimws(
  as.character(metadata[[group_column]])
)

if (anyNA(metadata[[sample_id_column]]) ||
    any(metadata[[sample_id_column]] == "")) {
  stop("Metadata contains missing sample IDs.")
}

if (anyDuplicated(metadata[[sample_id_column]])) {
  stop("Duplicate sample IDs in metadata.")
}

metadata$ALDEx2_Group <- NA_character_

metadata$ALDEx2_Group[
  metadata[[group_column]] %in% ibd_labels
] <- "IBD"

metadata$ALDEx2_Group[
  metadata[[group_column]] %in% control_labels
] <- "Control"

metadata <- metadata[
  !is.na(metadata$ALDEx2_Group),
  ,
  drop = FALSE
]

cat("\nMetadata group counts:\n")
print(table(metadata$ALDEx2_Group))


# ============================================================================
# SECTION 5 - LOAD FEATURE TABLE
# ============================================================================

if (input_format == "FEATURES_BY_SAMPLES_CSV") {

  # CSV or TSV structure:
  # feature_id, sample_1, sample_2, sample_3...
  #
  # First column contains feature IDs.
  # Remaining columns contain raw integer counts.

  f_sep <- if (grepl("\\.tsv$", feature_table_file, ignore.case = TRUE)) "\t" else ","
  feature_data <- read.table(
    feature_table_file,
    header = TRUE,
    sep = f_sep,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (ncol(feature_data) < 3) {
    stop("Feature table must contain at least one feature and two samples.")
  }

  feature_ids <- trimws(
    as.character(feature_data[[1]])
  )

  if (anyNA(feature_ids) ||
      any(feature_ids == "") ||
      anyDuplicated(feature_ids)) {
    stop("Invalid or duplicated feature IDs.")
  }

  count_data <- feature_data[, -1, drop = FALSE]

  count_data[] <- lapply(
    count_data,
    function(x) suppressWarnings(as.numeric(as.character(x)))
  )

  count_matrix <- as.matrix(count_data)

  rownames(count_matrix) <- feature_ids

} else if (input_format == "MOTHUR_SHARED") {

  # Mothur .shared structure:
  # label, Group, numOtus, Otu00001, Otu00002...
  #
  # Rows = samples
  # Columns = OTUs

  shared_data <- read.table(
    feature_table_file,
    header = TRUE,
    sep = "",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = ""
  )

  required_shared_columns <- c(
    "label",
    "Group",
    "numOtus"
  )

  if (!all(required_shared_columns %in% names(shared_data))) {
    stop("Invalid Mothur .shared structure.")
  }

  if (length(unique(shared_data$label)) != 1) {
    stop(
      "Multiple Mothur clustering labels detected. ",
      "Supply the intended final clustering threshold."
    )
  }

  sample_ids <- trimws(as.character(shared_data$Group))

  if (anyNA(sample_ids) ||
      any(sample_ids == "") ||
      anyDuplicated(sample_ids)) {
    stop("Invalid or duplicated Mothur sample IDs.")
  }

  otu_columns <- setdiff(
    names(shared_data),
    required_shared_columns
  )

  if (length(otu_columns) == 0) {
    stop("No OTU abundance columns detected.")
  }

  otu_data <- shared_data[, otu_columns, drop = FALSE]

  otu_data[] <- lapply(
    otu_data,
    function(x) suppressWarnings(as.numeric(as.character(x)))
  )

  count_matrix <- t(as.matrix(otu_data))

  rownames(count_matrix) <- otu_columns
  colnames(count_matrix) <- sample_ids

} else {

  stop("Unsupported input format.")

}


# ============================================================================
# SECTION 6 - COUNT MATRIX VALIDATION
# ============================================================================

if (!is.numeric(count_matrix)) {
  stop("Count matrix must be numeric.")
}

if (any(!is.finite(count_matrix))) {
  stop("Missing or non-finite values in count matrix.")
}

if (any(count_matrix < 0)) {
  stop("Negative counts detected.")
}

if (any(abs(count_matrix - round(count_matrix)) > 1e-8)) {
  stop(
    "Non-integer values detected. ",
    "ALDEx2 requires raw integer counts."
  )
}

if (anyDuplicated(rownames(count_matrix))) {
  stop("Duplicate feature IDs.")
}

if (anyDuplicated(colnames(count_matrix))) {
  stop("Duplicate sample IDs.")
}

# Remove features that have zero counts in every sample.
# ALDEx2 also removes these internally, but removing them explicitly
# allows us to record the filtering statistics.

all_zero_features <- rowSums(count_matrix) == 0

count_matrix <- count_matrix[
  !all_zero_features,
  ,
  drop = FALSE
]

if (nrow(count_matrix) == 0) {
  stop("No non-zero features in the feature table.")
}

cat("\nFeatures before prevalence filtering:",
    nrow(count_matrix), "\n")


# ============================================================================
# SECTION 7 - MATCH SAMPLES WITH METADATA
# ============================================================================

common_samples <- intersect(
  colnames(count_matrix),
  metadata[[sample_id_column]]
)

if (length(common_samples) == 0) {
  stop("No matching sample IDs between feature table and metadata.")
}

# Preserve metadata order.

common_samples <- metadata[[sample_id_column]][
  metadata[[sample_id_column]] %in% common_samples
]

excluded_metadata_samples <- setdiff(
  metadata[[sample_id_column]],
  common_samples
)

excluded_table_samples <- setdiff(
  colnames(count_matrix),
  common_samples
)

count_matrix <- count_matrix[
  ,
  common_samples,
  drop = FALSE
]

metadata <- metadata[
  match(common_samples, metadata[[sample_id_column]]),
  ,
  drop = FALSE
]

conditions <- factor(
  metadata$ALDEx2_Group,
  levels = group_order
)

if (anyNA(conditions)) {
  stop("Invalid group assignments.")
}

group_counts <- table(conditions)

if (any(group_counts < 2)) {
  stop("At least two samples per group are required.")
}

# Reject zero-library samples rather than silently removing them.

zero_samples <- colnames(count_matrix)[
  colSums(count_matrix) == 0
]

if (length(zero_samples) > 0) {
  stop(
    "Zero-library samples detected: ",
    paste(zero_samples, collapse = ", ")
  )
}

cat("\nMatched sample counts:\n")
print(group_counts)

cat("Samples excluded from feature table:",
    paste(excluded_metadata_samples, collapse = ", "), "\n")

cat("Samples excluded from metadata:",
    paste(excluded_table_samples, collapse = ", "), "\n")


# ============================================================================
# SECTION 8 - PREVALENCE FILTERING
# ============================================================================

# Retain features detected in at least the configured proportion
# of matched samples.

prevalence <- rowMeans(count_matrix > 0)

keep_features <- prevalence >= prevalence_cutoff

count_matrix <- count_matrix[
  keep_features,
  ,
  drop = FALSE
]

if (nrow(count_matrix) == 0) {
  stop("No features remain after prevalence filtering.")
}

cat("\nFeatures retained:", nrow(count_matrix), "\n")

cat("Prevalence cutoff:", prevalence_cutoff, "\n")

# Keep numeric counts until the final validation.
# Avoid unnecessary integer coercion and potential overflow.

if (any(count_matrix > .Machine$integer.max)) {
  stop("Count exceeds R integer maximum.")
}

storage.mode(count_matrix) <- "integer"


# ============================================================================
# SECTION 9 - SAVE INPUT QC REPORTS
# ============================================================================

write.csv(
  data.frame(
    feature_id = rownames(count_matrix),
    feature_type = feature_type,
    prevalence = prevalence[rownames(count_matrix)]
  ),
  file.path(output_root, "features_retained.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    sample_id = common_samples,
    group = as.character(conditions),
    library_size = colSums(count_matrix)
  ),
  file.path(output_root, "samples_used.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    sample_id = c(
      excluded_metadata_samples,
      excluded_table_samples
    ),
    exclusion_source = c(
      rep("Feature table", length(excluded_metadata_samples)),
      rep("Metadata", length(excluded_table_samples))
    )
  ),
  file.path(output_root, "excluded_samples.csv"),
  row.names = FALSE
)


# ============================================================================
# SECTION 10 - RUN ALDEx2 CLR TRANSFORMATION
# ============================================================================

set.seed(random_seed)

cat("\nStarting ALDEx2 CLR transformation...\n")

aldex_clr <- ALDEx2::aldex.clr(
  reads = count_matrix,
  conds = as.character(conditions),
  mc.samples = mc_samples,
  denom = denominator,
  verbose = TRUE
)


# ============================================================================
# SECTION 11 - RUN STATISTICAL TESTS
# ============================================================================

cat("\nRunning Welch and Wilcoxon tests...\n")

aldex_tests <- ALDEx2::aldex.ttest(
  aldex_clr,
  paired.test = paired_test,
  hist.plot = FALSE,
  verbose = TRUE
)


# ============================================================================
# SECTION 12 - CALCULATE EFFECT SIZES
# ============================================================================

cat("\nCalculating effect sizes...\n")

aldex_effects <- ALDEx2::aldex.effect(
  aldex_clr,
  paired.test = paired_test,
  verbose = TRUE,
  include.sample.summary = FALSE
)


# ============================================================================
# SECTION 13 - SAVE NATIVE RESULTS
# ============================================================================

native_dir <- file.path(
  output_root,
  "native_results"
)

dir.create(
  native_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  aldex_clr,
  file.path(native_dir, "aldex2_clr_object.rds")
)

saveRDS(
  aldex_tests,
  file.path(native_dir, "aldex2_tests.rds")
)

saveRDS(
  aldex_effects,
  file.path(native_dir, "aldex2_effects.rds")
)

write.csv(
  as.data.frame(aldex_tests),
  file.path(native_dir, "aldex2_native_tests.csv"),
  row.names = TRUE
)

write.csv(
  as.data.frame(aldex_effects),
  file.path(native_dir, "aldex2_native_effects.csv"),
  row.names = TRUE
)


# ============================================================================
# SECTION 14 - STANDARDIZE RESULTS
# ============================================================================

tests_df <- as.data.frame(aldex_tests)
effects_df <- as.data.frame(aldex_effects)

# Match using feature IDs rather than relying on row order.

tests_df$feature_id <- rownames(tests_df)
effects_df$feature_id <- rownames(effects_df)

if (anyDuplicated(tests_df$feature_id) ||
    anyDuplicated(effects_df$feature_id)) {
  stop("Duplicate feature IDs in native ALDEx2 results.")
}

if (!setequal(tests_df$feature_id, effects_df$feature_id)) {
  stop("Feature IDs do not match between tests and effect results.")
}

results <- merge(
  tests_df,
  effects_df,
  by = "feature_id",
  all = FALSE,
  sort = FALSE
)

required_columns <- c(
  "feature_id",
  "we.ep",
  "we.eBH",
  "wi.ep",
  "wi.eBH",
  "diff.btw",
  "diff.win",
  "effect",
  "overlap"
)

if (!all(required_columns %in% names(results))) {
  stop("Unexpected ALDEx2 result structure.")
}

# Direction:
# Positive diff.btw = higher CLR abundance in IBD.
# Negative diff.btw = higher CLR abundance in Control.

results$direction <- ifelse(
  is.na(results$diff.btw),
  "NOT_DETERMINED",
  ifelse(
    results$diff.btw > 0,
    "IBD_ENRICHED",
    ifelse(
      results$diff.btw < 0,
      "CONTROL_ENRICHED",
      "NO_ASSOCIATION"
    )
  )
)

# Welch is selected as the primary statistical test for
# the benchmark's common p_value and adjusted_p_value fields.
#
# Wilcoxon results remain available in method_specific_statistics.

method_specific_statistics <- paste0(
  "welch_p=", results$we.ep,
  ";welch_adjusted_p=", results$we.eBH,
  ";wilcoxon_p=", results$wi.ep,
  ";wilcoxon_adjusted_p=", results$wi.eBH,
  ";clr_difference=", results$diff.btw,
  ";within_group_difference=", results$diff.win,
  ";overlap=", results$overlap
)

standardized_results <- data.frame(
  feature_id = results$feature_id,

  feature_type = feature_type,

  taxonomic_level = NA_character_,

  taxon = NA_character_,

  method = "ALDEx2",

  comparison = comparison_name,

  effect_size = results$effect,

  p_value = results$we.ep,

  adjusted_p_value = results$we.eBH,

  direction = results$direction,

  method_specific_statistics = method_specific_statistics,

  software_version = as.character(
    packageVersion("ALDEx2")
  ),

  execution_status = "SUCCESS",

  stringsAsFactors = FALSE
)

write.csv(
  standardized_results,
  file.path(output_root, "standardized_results.csv"),
  row.names = FALSE,
  na = ""
)



# ============================================================================
# SECTION 15 - TAXONOMY ANNOTATION
# ============================================================================

if (!is.null(taxonomy_file)) {

  if (!file.exists(taxonomy_file)) {
    stop("Taxonomy file not found: ", taxonomy_file)
  }

  t_sep <- if (grepl("\\.tsv$", taxonomy_file, ignore.case = TRUE)) "\t" else ","
  taxonomy <- read.table(
    taxonomy_file,
    header = TRUE,
    sep = t_sep,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!taxonomy_feature_id_column %in% names(taxonomy)) {
    stop("Taxonomy feature ID column is missing.")
  }

  taxonomy[[taxonomy_feature_id_column]] <- as.character(
    taxonomy[[taxonomy_feature_id_column]]
  )

  if (anyNA(taxonomy[[taxonomy_feature_id_column]]) ||
      any(taxonomy[[taxonomy_feature_id_column]] == "") ||
      anyDuplicated(taxonomy[[taxonomy_feature_id_column]])) {
    stop("Invalid or duplicated taxonomy feature IDs.")
  }

  # Prepare a clean annotation table using the benchmark schema.

  taxonomy_clean <- data.frame(
    feature_id = taxonomy[[taxonomy_feature_id_column]],
    taxonomic_level = NA_character_,
    taxon = NA_character_,
    stringsAsFactors = FALSE
  )

  if (!is.null(taxonomy_level_column) &&
      taxonomy_level_column %in% names(taxonomy)) {

    taxonomy_clean$taxonomic_level <- as.character(
      taxonomy[[taxonomy_level_column]]
    )
  }

  if (!is.null(taxonomy_name_column) &&
      taxonomy_name_column %in% names(taxonomy)) {

    taxonomy_clean$taxon <- as.character(
      taxonomy[[taxonomy_name_column]]
    )
  }

  # Join annotations without changing the statistical results.

  annotated_results <- merge(
    standardized_results,
    taxonomy_clean,
    by = "feature_id",
    all.x = TRUE,
    sort = FALSE,
    suffixes = c("", "_taxonomy")
  )

  annotated_results$taxonomic_level <- ifelse(
    !is.na(annotated_results$taxonomic_level_taxonomy),
    annotated_results$taxonomic_level_taxonomy,
    annotated_results$taxonomic_level
  )

  annotated_results$taxon <- ifelse(
    !is.na(annotated_results$taxon_taxonomy),
    annotated_results$taxon_taxonomy,
    annotated_results$taxon
  )

  annotated_results$taxonomic_level_taxonomy <- NULL
  annotated_results$taxon_taxonomy <- NULL

  write.csv(
    annotated_results,
    file.path(output_root, "taxonomy_annotated_results.csv"),
    row.names = FALSE,
    na = ""
  )

  matched_taxa <- sum(
    !is.na(annotated_results$taxon) &
      annotated_results$taxon != ""
  )

  cat("\nTaxonomy annotation completed.\n")
  cat("Classifier:", taxonomy_classifier, "\n")
  cat("Annotated features:", matched_taxa, "\n")
  cat(
    "Unannotated features:",
    nrow(annotated_results) - matched_taxa,
    "\n"
  )

} else {

  cat("\nTaxonomy annotation skipped.\n")

}



# ============================================================================
# SECTION 16 - SAVE PARAMETERS AND SOFTWARE VERSIONS
# ============================================================================

parameters <- list(

  method = "ALDEx2",

  sequence_method = sequence_method,

  feature_type = feature_type,

  taxonomy_classifier = taxonomy_classifier,

  comparison = comparison_name,

  group_order = group_order,

  ibd_labels = ibd_labels,

  control_label = control_label,

  mc_samples = mc_samples,

  denominator = denominator,

  paired_test = paired_test,

  prevalence_cutoff = prevalence_cutoff,

  random_seed = random_seed,

  input_format = input_format,

  feature_table = normalizePath(
    feature_table_file,
    winslash = "/",
    mustWork = TRUE
  ),

  metadata_file = normalizePath(
    metadata_file,
    winslash = "/",
    mustWork = TRUE
  ),

  taxonomy_file = if (is.null(taxonomy_file)) {
    NULL
  } else {
    normalizePath(
      taxonomy_file,
      winslash = "/",
      mustWork = TRUE
    )
  },

  samples_used = ncol(count_matrix),

  control_samples = as.integer(group_counts["Control"]),

  ibd_samples = as.integer(group_counts["IBD"]),

  features_tested = nrow(count_matrix),

  execution_time = as.character(Sys.time())
)

jsonlite::write_json(
  parameters,
  file.path(output_root, "parameters.json"),
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null"
)

software_versions <- list(
  R = R.version.string,
  ALDEx2 = as.character(packageVersion("ALDEx2")),
  jsonlite = as.character(packageVersion("jsonlite"))
)

jsonlite::write_json(
  software_versions,
  file.path(output_root, "software_versions.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)


# ============================================================================
# SECTION 17 - EXECUTION STATUS
# ============================================================================

execution_status <- list(

  method = "ALDEx2",

  sequence_method = sequence_method,

  taxonomy_classifier = taxonomy_classifier,

  comparison = comparison_name,

  status = "SUCCESS",

  samples = ncol(count_matrix),

  features = nrow(count_matrix),

  output_directory = normalizePath(
    output_root,
    winslash = "/",
    mustWork = TRUE
  ),

  completed_at = as.character(Sys.time())
)

jsonlite::write_json(
  execution_status,
  file.path(output_root, "execution_status.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

cat("\n============================================\n")
cat("ALDEx2 COMPLETED SUCCESSFULLY\n")
cat("Sequence method:", sequence_method, "\n")
cat("Taxonomy:", taxonomy_classifier, "\n")
cat("Samples:", ncol(count_matrix), "\n")
cat("Features:", nrow(count_matrix), "\n")
cat("Output:", output_root, "\n")
cat("============================================\n")

sink(type = "message")
sink()
close(log_con)

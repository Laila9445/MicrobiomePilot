#!/usr/bin/env Rscript

# ============================================================
# MicrobiomePilot
# Integration of ANCOM-BC2 and MaAsLin2 results
# ============================================================
#
# Purpose:
#   Compare disease-vs-control differential abundance results
#   across two statistical methods and three model specifications.
#
# Feature identifier:
#   Original Deblur DNA sequence.
#
# Significance threshold:
#   BH/adjusted q-value <= 0.05.
#
# Important:
#   Coefficient magnitudes are NOT compared across methods.
#   Direction is compared using the sign of the coefficient.
# ============================================================

options(stringsAsFactors = FALSE)

# ----------------------------
# 1. Configuration
# ----------------------------

project_root <- "."

taxonomy_file <- file.path(
  project_root,
  "outputs_deblur_full/silva/cohort_70_full_20261212/taxonomy_silva.tsv"
)

models <- list(
  adjusted = list(
    ancom = file.path(
      project_root,
      "outputs_deblur_full/ancombc2/adjusted_retry2/ancombc2_main_results.csv"
    ),
    maaslin = file.path(
      project_root,
      "outputs_deblur_full/maaslin2/adjusted_20261213/maaslin2_results_with_original_ids.tsv"
    )
  ),
  unadjusted_complete = list(
    ancom = file.path(
      project_root,
      "outputs_deblur_full/ancombc2/unadjusted_complete/ancombc2_main_results.csv"
    ),
    maaslin = file.path(
      project_root,
      "outputs_deblur_full/maaslin2/unadjusted_complete_20261213/maaslin2_results_with_original_ids.tsv"
    )
  ),
  unadjusted_all = list(
    ancom = file.path(
      project_root,
      "outputs_deblur_full/ancombc2/unadjusted_all/ancombc2_main_results.csv"
    ),
    maaslin = file.path(
      project_root,
      "outputs_deblur_full/maaslin2/unadjusted_all_20261213/maaslin2_results_with_original_ids.tsv"
    )
  )
)

contrasts <- c("Crohns", "Ulcerative_colitis")
control_group <- "Control"
q_threshold <- 0.05

output_dir <- file.path(
  project_root,
  "outputs_deblur_full/integration/method_comparison_strict_stability_20261213"
)

# ----------------------------
# 2. Safety checks
# ----------------------------

if (dir.exists(output_dir)) {
  stop(
    "Output directory already exists. ",
    "Choose a new output directory rather than overwriting existing results:\n",
    output_dir
  )
}

required_files <- c(
  taxonomy_file,
  unlist(lapply(models, function(x) x$ancom)),
  unlist(lapply(models, function(x) x$maaslin))
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Required input files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

dir.create(output_dir, recursive = TRUE)

# ----------------------------
# 3. Read and validate taxonomy
# ----------------------------

message("Reading SILVA taxonomy...")

taxonomy <- read.delim(
  taxonomy_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_taxonomy_columns <- c(
  "feature_id", "Kingdom", "Phylum", "Class",
  "Order", "Family", "Genus", "Species",
  "assigned_taxonomy", "resolution", "status"
)

if (!all(required_taxonomy_columns %in% names(taxonomy))) {
  stop("Unexpected SILVA taxonomy columns.")
}

taxonomy$feature_id <- as.character(taxonomy$feature_id)

if (anyNA(taxonomy$feature_id) ||
    any(taxonomy$feature_id == "") ||
    anyDuplicated(taxonomy$feature_id)) {
  stop("SILVA feature IDs are missing, empty, or duplicated.")
}

# ----------------------------
# 4. Helper functions
# ----------------------------

to_numeric <- function(x, label) {
  original <- x
  result <- suppressWarnings(as.numeric(as.character(x)))

  invalid <- !is.na(original) & is.na(result)

  if (any(invalid)) {
    stop("Non-numeric values found in ", label)
  }

  result
}

to_logical <- function(x, label) {
  if (is.logical(x)) {
    return(x)
  }

  value <- tolower(trimws(as.character(x)))

  result <- rep(NA, length(value))
  result[value %in% c("true", "t", "1")] <- TRUE
  result[value %in% c("false", "f", "0")] <- FALSE

  invalid <- !is.na(value) & value != "" & is.na(result)

  if (any(invalid)) {
    stop("Unexpected logical values in ", label)
  }

  result
}

direction <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(x > 0, "Higher in disease",
           ifelse(x < 0, "Lower in disease", "No direction"))
  )
}

# ----------------------------
# 5. Read and standardize each model
# ----------------------------

all_comparisons <- list()
validation_rows <- list()

for (model_name in names(models)) {

  message("Processing model: ", model_name)

  # ---- ANCOM-BC2 ----

  ancom <- read.csv(
    models[[model_name]]$ancom,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_ancom <- c(
    "taxon",
    "lfc_groupCrohns",
    "q_groupCrohns",
    "diff_robust_groupCrohns",
    "lfc_groupUlcerative_colitis",
    "q_groupUlcerative_colitis",
    "diff_robust_groupUlcerative_colitis"
  )

  if (!all(required_ancom %in% names(ancom))) {
    stop("Unexpected ANCOM-BC2 columns in model: ", model_name)
  }

  ancom$feature_id <- as.character(ancom$taxon)

  if (anyNA(ancom$feature_id) ||
      any(ancom$feature_id == "") ||
      anyDuplicated(ancom$feature_id)) {
    stop("Invalid or duplicated ANCOM feature IDs: ", model_name)
  }

  # ---- MaAsLin2 ----

  maaslin <- read.delim(
    models[[model_name]]$maaslin,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_maaslin <- c(
    "metadata", "value", "coef", "qval", "feature_id"
  )

  if (!all(required_maaslin %in% names(maaslin))) {
    stop("Unexpected MaAsLin2 columns in model: ", model_name)
  }

  maaslin$feature_id <- as.character(maaslin$feature_id)
  maaslin$metadata <- as.character(maaslin$metadata)
  maaslin$value <- as.character(maaslin$value)

  maaslin <- maaslin[
    maaslin$metadata == "group" &
      maaslin$value %in% contrasts,
    ,
    drop = FALSE
  ]

  if (nrow(maaslin) == 0) {
    stop("No group contrasts found in MaAsLin2 model: ", model_name)
  }

  maaslin$coef <- to_numeric(
    maaslin$coef,
    paste(model_name, "MaAsLin coefficient")
  )

  maaslin$qval <- to_numeric(
    maaslin$qval,
    paste(model_name, "MaAsLin q-value")
  )

  if (anyDuplicated(
    maaslin[, c("feature_id", "value")]
  )) {
    stop("Duplicate MaAsLin2 feature/contrast rows: ", model_name)
  }

  # ---- Compare each disease contrast ----

  for (contrast in contrasts) {

    suffix <- if (contrast == "Crohns") {
      "Crohns"
    } else {
      "Ulcerative_colitis"
    }

    ancom_coef_col <- paste0("lfc_group", suffix)
    ancom_q_col <- paste0("q_group", suffix)
    ancom_robust_col <- paste0("diff_robust_group", suffix)

    ancom_part <- data.frame(
      feature_id = ancom$feature_id,
      ancom_coef = to_numeric(
        ancom[[ancom_coef_col]],
        paste(model_name, contrast, "ANCOM coefficient")
      ),
      ancom_qval = to_numeric(
        ancom[[ancom_q_col]],
        paste(model_name, contrast, "ANCOM q-value")
      ),
      ancom_diff_robust = to_logical(
        ancom[[ancom_robust_col]],
        paste(model_name, contrast, "ANCOM robust flag")
      )
    )

    maaslin_part <- maaslin[
      maaslin$value == contrast,
      c("feature_id", "coef", "qval"),
      drop = FALSE
    ]

    names(maaslin_part) <- c(
      "feature_id", "maaslin_coef", "maaslin_qval"
    )

    if (anyDuplicated(ancom_part$feature_id)) {
      stop("Duplicate ANCOM feature IDs.")
    }

    # Full join retains method-specific features.
    comparison <- merge(
      ancom_part,
      maaslin_part,
      by = "feature_id",
      all = TRUE,
      sort = FALSE
    )

    comparison$model <- model_name
    comparison$contrast <- contrast

    comparison$ancom_significant <- (
      !is.na(comparison$ancom_qval) &
        comparison$ancom_qval <= q_threshold
    )

    comparison$maaslin_significant <- (
      !is.na(comparison$maaslin_qval) &
        comparison$maaslin_qval <= q_threshold
    )

    comparison$ancom_direction <- direction(
      comparison$ancom_coef
    )

    comparison$maaslin_direction <- direction(
      comparison$maaslin_coef
    )

    comparison$direction_agreement <- (
      !is.na(comparison$ancom_coef) &
        !is.na(comparison$maaslin_coef) &
        sign(comparison$ancom_coef) == sign(comparison$maaslin_coef)
    )

    comparison$both_significant <- (
      comparison$ancom_significant &
        comparison$maaslin_significant
    )

    comparison$ancom_only_significant <- (
      comparison$ancom_significant &
        !comparison$maaslin_significant
    )

    comparison$maaslin_only_significant <- (
      !comparison$ancom_significant &
        comparison$maaslin_significant
    )

    comparison$neither_significant <- (
      !comparison$ancom_significant &
        !comparison$maaslin_significant
    )

    # Attach taxonomy using exact original sequence ID.
    comparison <- merge(
      comparison,
      taxonomy,
      by = "feature_id",
      all.x = TRUE,
      sort = FALSE
    )

    if (anyNA(comparison$feature_id)) {
      stop("Unexpected missing feature IDs after taxonomy join.")
    }

    all_comparisons[[paste(model_name, contrast, sep = "_")]] <-
      comparison

    validation_rows[[paste(model_name, contrast, sep = "_")]] <-
      data.frame(
        model = model_name,
        contrast = contrast,
        ancom_features = nrow(ancom_part),
        maaslin_features = nrow(maaslin_part),
        union_features = nrow(comparison),
        ancom_missing_taxonomy = sum(
          !ancom_part$feature_id %in% taxonomy$feature_id
        ),
        maaslin_missing_taxonomy = sum(
          !maaslin_part$feature_id %in% taxonomy$feature_id
        ),
        both_significant = sum(comparison$both_significant),
        ancom_only_significant = sum(
          comparison$ancom_only_significant
        ),
        maaslin_only_significant = sum(
          comparison$maaslin_only_significant
        ),
        direction_agreement_n = sum(
          comparison$direction_agreement,
          na.rm = TRUE
        )
      )
  }
}

# ----------------------------
# 6. Combine all comparisons
# ----------------------------

combined <- do.call(rbind, all_comparisons)
rownames(combined) <- NULL

validation <- do.call(rbind, validation_rows)
rownames(validation) <- NULL

# ----------------------------
# 7. Model stability
# ----------------------------

stability <- list()

for (method in c("ANCOM-BC2", "MaAsLin2")) {

  for (contrast in contrasts) {

    subset_data <- combined[
      combined$contrast == contrast,
      ,
      drop = FALSE
    ]

    if (method == "ANCOM-BC2") {
      q_col <- "ancom_qval"
      coef_col <- "ancom_coef"
      sig_col <- "ancom_significant"
    } else {
      q_col <- "maaslin_qval"
      coef_col <- "maaslin_coef"
      sig_col <- "maaslin_significant"
    }

    for (feature in unique(subset_data$feature_id)) {

      feature_data <- subset_data[
        subset_data$feature_id == feature,
        ,
        drop = FALSE
      ]

      feature_data <- feature_data[
        !is.na(feature_data[[q_col]]),
        ,
        drop = FALSE
      ]

      if (nrow(feature_data) == 0) next

      significant_models <- sum(feature_data[[sig_col]])
      observed_directions <- unique(
        sign(feature_data[[coef_col]][
          !is.na(feature_data[[coef_col]]) &
            feature_data[[coef_col]] != 0
        ])
      )

      stability[[length(stability) + 1]] <- data.frame(
        method = method,
        contrast = contrast,
        feature_id = feature,
        models_available = nrow(feature_data),
        significant_models = significant_models,
        all_three_models_available = (nrow(feature_data) == length(models)),
        significant_in_all_models = (
          nrow(feature_data) == length(models) &&
            significant_models == length(models)
        ),
        direction_consistent = (
          nrow(feature_data) == length(models) &&
            length(observed_directions) == 1
        )
      )
    }
  }
}

stability_table <- do.call(rbind, stability)
rownames(stability_table) <- NULL

# Attach taxonomy to stability results.
stability_table <- merge(
  stability_table,
  taxonomy,
  by = "feature_id",
  all.x = TRUE,
  sort = FALSE
)

# ----------------------------
# 8. Significant overlap table
# ----------------------------

significant_overlap <- combined[
  combined$both_significant,
  ,
  drop = FALSE
]

# ----------------------------
# 9. Summary table
# ----------------------------

summary_rows <- list()

for (model_name in names(models)) {
  for (contrast in contrasts) {

    x <- combined[
      combined$model == model_name &
        combined$contrast == contrast,
      ,
      drop = FALSE
    ]

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      model = model_name,
      contrast = contrast,
      features_in_union = nrow(x),
      ANCOM_significant = sum(x$ancom_significant),
      MaAsLin_significant = sum(x$maaslin_significant),
      significant_in_both = sum(x$both_significant),
      ANCOM_only = sum(x$ancom_only_significant),
      MaAsLin_only = sum(x$maaslin_only_significant),
      direction_agreement = sum(
        x$direction_agreement,
        na.rm = TRUE
      ),
      ANCOM_robust_significant = sum(
        x$ancom_diff_robust %in% TRUE,
        na.rm = TRUE
      )
    )
  }
}

summary_table <- do.call(rbind, summary_rows)
rownames(summary_table) <- NULL

# ----------------------------
# 10. Write outputs
# ----------------------------

write.csv(
  combined,
  file.path(output_dir, "method_comparison_all_features.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  significant_overlap,
  file.path(output_dir, "shared_significant_features.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  stability_table,
  file.path(output_dir, "model_stability_by_method.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  summary_table,
  file.path(output_dir, "method_comparison_summary.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  validation,
  file.path(output_dir, "integration_validation.csv"),
  row.names = FALSE,
  na = ""
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "sessionInfo.txt")
)

# ----------------------------
# 11. Final validation
# ----------------------------

if (any(validation$ancom_missing_taxonomy > 0) ||
    any(validation$maaslin_missing_taxonomy > 0)) {
  stop("Some differential-abundance features lack SILVA taxonomy.")
}

if (anyDuplicated(
  combined[, c("feature_id", "model", "contrast")]
)) {
  stop("Duplicate feature/model/contrast combinations detected.")
}

message("\nIntegration completed successfully.")
message("Output directory: ", output_dir)

message("\nSummary:")
print(summary_table, row.names = FALSE)

message("\nValidation:")
print(validation, row.names = FALSE)

message("\nFiles created:")
print(list.files(output_dir))

base <- "outputs_deblur_full/ancombc2"

dirs <- c(
  adjusted = "adjusted_retry2",
  unadjusted_complete = "unadjusted_complete",
  unadjusted_all = "unadjusted_all"
)

taxonomy_file <- paste0(
  "outputs_deblur_full/silva/cohort_70_full_20261212/",
  "taxonomy_silva.tsv"
)

outdir <- file.path(base, "model_comparison_20261213")

if (dir.exists(outdir)) {
  stop("Output directory already exists. Choose another name.")
}

dir.create(outdir, recursive = TRUE)

read_result <- function(model, filename) {
  path <- file.path(base, dirs[[model]], filename)

  if (!file.exists(path)) stop("Missing file: ", path)

  x <- read.csv(path, check.names = FALSE)

  # Remove the empty CSV row-index column.
  if ("" %in% names(x)) x[[""]] <- NULL

  if (!"taxon" %in% names(x)) stop("Missing taxon column.")
  if (anyDuplicated(x$taxon)) stop("Duplicate taxon IDs.")

  x
}

models <- names(dirs)

# Read and prepare global results.
global_list <- lapply(models, function(m) {
  x <- read_result(m, "ancombc2_global_results.csv")

  cols <- c(
    "taxon", "W", "p_val", "q_val",
    "diff_abn", "passed_ss", "diff_robust_abn"
  )

  if (!all(cols %in% names(x))) {
    stop("Unexpected global columns in ", m)
  }

  x <- x[, cols]
  names(x)[-1] <- paste(m, names(x)[-1], sep = "__")
  x
})
names(global_list) <- models

# Read and prepare group-specific results.
main_list <- lapply(models, function(m) {
  x <- read_result(m, "ancombc2_main_results.csv")

  cols <- c(
    "taxon",
    "lfc_groupCrohns",
    "q_groupCrohns",
    "diff_groupCrohns",
    "passed_ss_groupCrohns",
    "diff_robust_groupCrohns",
    "lfc_groupUlcerative_colitis",
    "q_groupUlcerative_colitis",
    "diff_groupUlcerative_colitis",
    "passed_ss_groupUlcerative_colitis",
    "diff_robust_groupUlcerative_colitis"
  )

  if (!all(cols %in% names(x))) {
    stop("Unexpected main columns in ", m)
  }

  x <- x[, cols]
  names(x)[-1] <- paste(m, names(x)[-1], sep = "__")
  x
})
names(main_list) <- models

# Join model results using sequence-based feature IDs.
global_comparison <- Reduce(
  function(x, y) merge(x, y, by = "taxon", all = TRUE),
  global_list
)

main_comparison <- Reduce(
  function(x, y) merge(x, y, by = "taxon", all = TRUE),
  main_list
)

# Load SILVA taxonomy.
taxonomy <- read.delim(
  taxonomy_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (anyDuplicated(taxonomy$feature_id)) {
  stop("Duplicate feature IDs in taxonomy.")
}

tax_cols <- intersect(
  c("feature_id", "Kingdom", "Phylum", "Class", "Order",
    "Family", "Genus", "Species", "assigned_taxonomy",
    "resolution", "status"),
  names(taxonomy)
)

taxonomy <- taxonomy[, tax_cols]

global_comparison <- merge(
  global_comparison, taxonomy,
  by.x = "taxon", by.y = "feature_id",
  all.x = TRUE, sort = FALSE
)

main_comparison <- merge(
  main_comparison, taxonomy,
  by.x = "taxon", by.y = "feature_id",
  all.x = TRUE, sort = FALSE
)

# Model-level summary.
summary_list <- lapply(models, function(m) {
  g <- read_result(m, "ancombc2_global_results.csv")
  x <- read_result(m, "ancombc2_main_results.csv")

  data.frame(
    model = m,
    global_features = nrow(g),
    global_q_below_005 = sum(g$q_val < 0.05, na.rm = TRUE),
    global_diff_abn = sum(g$diff_abn %in% TRUE, na.rm = TRUE),
    global_sig_passed_ss = sum(
      g$q_val < 0.05 & g$passed_ss %in% TRUE, na.rm = TRUE
    ),
    global_sig_robust = sum(
      g$q_val < 0.05 & g$diff_robust_abn %in% TRUE, na.rm = TRUE
    ),
    Crohns_q_below_005 = sum(
      x$q_groupCrohns < 0.05, na.rm = TRUE
    ),
    UC_q_below_005 = sum(
      x$q_groupUlcerative_colitis < 0.05, na.rm = TRUE
    ),
    Crohns_diff_abn = sum(
      x$diff_groupCrohns %in% TRUE, na.rm = TRUE
    ),
    UC_diff_abn = sum(
      x$diff_groupUlcerative_colitis %in% TRUE, na.rm = TRUE
    ),
    Crohns_robust = sum(
      x$diff_robust_groupCrohns %in% TRUE, na.rm = TRUE
    ),
    UC_robust = sum(
      x$diff_robust_groupUlcerative_colitis %in% TRUE, na.rm = TRUE
    )
  )
})

summary_table <- do.call(rbind, summary_list)

# Feature overlap across global result tables.
feature_sets <- lapply(models, function(m) {
  read_result(m, "ancombc2_global_results.csv")$taxon
})
names(feature_sets) <- models

overlap <- data.frame(
  comparison = c(
    "adjusted_vs_unadjusted_complete",
    "adjusted_vs_unadjusted_all",
    "unadjusted_complete_vs_unadjusted_all"
  ),
  shared_features = c(
    length(intersect(feature_sets$adjusted,
                     feature_sets$unadjusted_complete)),
    length(intersect(feature_sets$adjusted,
                     feature_sets$unadjusted_all)),
    length(intersect(feature_sets$unadjusted_complete,
                     feature_sets$unadjusted_all))
  )
)

# Export comparison tables.
write.csv(summary_table,
          file.path(outdir, "model_summary.csv"),
          row.names = FALSE)

write.csv(global_comparison,
          file.path(outdir, "global_model_comparison.csv"),
          row.names = FALSE)

write.csv(main_comparison,
          file.path(outdir, "group_contrast_model_comparison.csv"),
          row.names = FALSE)

write.csv(overlap,
          file.path(outdir, "feature_overlap_summary.csv"),
          row.names = FALSE)

cat("\nANCOM-BC2 MODEL COMPARISON COMPLETED\n")
cat("Output:", outdir, "\n\n")

cat("MODEL SUMMARY:\n")
print(summary_table, row.names = FALSE)

cat("\nFEATURE OVERLAP:\n")
print(overlap, row.names = FALSE)

cat("\nGlobal comparison rows:", nrow(global_comparison), "\n")
cat("Main comparison rows:", nrow(main_comparison), "\n")
cat("Features without SILVA mapping:",
    sum(is.na(global_comparison$assigned_taxonomy)), "\n")

`%||%` <- function(x, y) if (is.null(x)) y else x

# SILVA taxonomy assignment for Deblur representative sequences.
# Uses DADA2 assignTaxonomy() and addSpecies().
#
# Run from the project root:
# Rscript part_3/silva/run_silva.R \
#   --fasta path/to/all.seqs.fa \
#   --out path/to/new_output_directory \
#   --config part_3/config.yaml

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) return(default)
  args[[i + 1]]
}

stop_with <- function(...) {
  stop(paste0(...), call. = FALSE)
}

# ---- 1. Arguments and configuration ----

fasta <- get_arg("--fasta")
outdir <- get_arg("--out")
cfg_path <- get_arg("--config", "part_3/config.yaml")

if (is.null(fasta) || is.null(outdir)) {
  stop_with(
    "Usage: Rscript run_silva.R --fasta input.fa --out NEW_OUTPUT_DIR ",
    "--config part_3/config.yaml"
  )
}

if (!file.exists(cfg_path)) {
  stop_with("Configuration file not found: ", cfg_path)
}

if (!file.exists(fasta)) {
  stop_with("Representative FASTA not found: ", fasta)
}

for (p in c("Biostrings", "dada2", "yaml")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop_with("Required R package is missing: ", p)
  }
}

cfg <- yaml::read_yaml(cfg_path)

if (is.null(cfg$taxonomy)) {
  stop_with("Missing taxonomy section in configuration.")
}

genus_db <- get_arg("--genus-db", cfg$taxonomy$genus_database)
species_db <- get_arg("--species-db", cfg$taxonomy$species_database)
min_boot <- as.integer(
  get_arg("--min-boot", cfg$taxonomy$min_bootstrap %||% 50)
)

if (is.null(genus_db) || !file.exists(genus_db)) {
  stop_with("SILVA genus database not found: ", genus_db)
}

if (is.null(species_db) || !file.exists(species_db)) {
  stop_with("SILVA species database not found: ", species_db)
}

if (is.na(min_boot) || min_boot < 0 || min_boot > 100) {
  stop_with("min_boot must be between 0 and 100.")
}

# ---- 2. Prevent accidental output overwriting ----

if (dir.exists(outdir)) {
  stop_with(
    "Output directory already exists. Choose a NEW directory: ",
    outdir
  )
}

parent_dir <- dirname(outdir)

if (!dir.exists(parent_dir)) {
  dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
}

if (!dir.create(outdir, recursive = FALSE, showWarnings = FALSE)) {
  stop_with("Could not create output directory: ", outdir)
}

# ---- 3. Read and validate representative sequences ----

seqs <- Biostrings::readDNAStringSet(fasta)

if (length(seqs) == 0) {
  stop_with("Representative FASTA contains no sequences.")
}

ids <- names(seqs)

if (is.null(ids) || anyNA(ids) || any(!nzchar(ids))) {
  stop_with("FASTA contains missing or empty feature IDs.")
}

if (anyDuplicated(ids)) {
  stop_with("Duplicate feature IDs found in representative FASTA.")
}

seq_strings <- as.character(seqs)
names(seq_strings) <- ids

# ---- 4. Assign genus-level taxonomy with bootstrap confidence ----

message("Starting DADA2 assignTaxonomy()...")
message("Input features: ", length(ids))
message("Minimum bootstrap: ", min_boot)

threads_arg <- suppressWarnings(as.integer(get_arg("--threads", "1")))
multithread_val <- if (.Platform$OS.type == "windows" || is.na(threads_arg) || threads_arg <= 1L) {
  FALSE
} else {
  threads_arg
}

tax_result <- dada2::assignTaxonomy(
  seq_strings,
  genus_db,
  minBoot = min_boot,
  outputBootstraps = TRUE,
  tryRC = FALSE,
  multithread = multithread_val
)

if (is.null(tax_result$tax)) {
  stop_with("DADA2 did not return a taxonomy matrix.")
}

taxmat <- tax_result$tax
boot <- tax_result$boot

if (is.null(rownames(taxmat))) {
  stop_with("Taxonomy matrix has no feature IDs.")
}

# assignTaxonomy() and addSpecies() name rows by DNA sequence, not FASTA ID.
# Rows keep the input order, so verify that and rename after addSpecies().
query <- unname(seq_strings)

if (!identical(unname(rownames(taxmat)), query)) {
  stop_with("Taxonomy rows do not match the input sequences.")
}

if (!is.null(boot)) {
  if (!identical(unname(rownames(boot)), query)) {
    stop_with("Bootstrap rows do not match the input sequences.")
  }
  rownames(boot) <- ids
}

# ---- 5. Add species-level exact-match assignments ----

message("Starting DADA2 addSpecies()...")

species_tax <- dada2::addSpecies(
  taxmat,
  species_db
)

if (!identical(unname(rownames(species_tax)), query)) {
  stop_with("Species rows do not match the input sequences.")
}

rownames(species_tax) <- ids

ranks <- colnames(species_tax)

if (is.null(ranks)) {
  stop_with("Taxonomy output has no rank names.")
}

# ---- 6. Validate taxonomy and calculate classification status ----

has_assignment <- function(x) {
  !is.na(x) & nzchar(trimws(as.character(x)))
}

assigned_matrix <- apply(species_tax, 2, has_assignment)

if (is.null(dim(assigned_matrix))) {
  assigned_matrix <- matrix(
    assigned_matrix,
    ncol = ncol(species_tax)
  )
}

classified <- rowSums(assigned_matrix) > 0

genus_col <- which(ranks == "Genus")
species_col <- which(ranks == "Species")

genus_assigned <- if (length(genus_col) == 1) {
  has_assignment(species_tax[, genus_col])
} else {
  rep(FALSE, length(ids))
}

species_assigned <- if (length(species_col) == 1) {
  has_assignment(species_tax[, species_col])
} else {
  rep(FALSE, length(ids))
}

deepest <- apply(species_tax, 1, function(x) {
  assigned_ranks <- which(has_assignment(x))
  if (length(assigned_ranks) == 0) {
    return(NA_character_)
  }
  ranks[max(assigned_ranks)]
})

assigned_taxonomy <- apply(species_tax, 1, function(x) {
  paste(x[has_assignment(x)], collapse = ";")
})

taxonomy_output <- data.frame(
  feature_id = ids,
  as.data.frame(species_tax, check.names = FALSE),
  assigned_taxonomy = assigned_taxonomy,
  resolution = deepest,
  reference_db = "SILVA",
  db_version = "138.2",
  classifier = "DADA2 assignTaxonomy + addSpecies",
  dada2_version = as.character(utils::packageVersion("dada2")),
  minBoot = min_boot,
  status = ifelse(classified, "classified", "unclassified"),
  check.names = FALSE
)

if (nrow(taxonomy_output) != length(ids) ||
    anyDuplicated(taxonomy_output$feature_id) ||
    !identical(taxonomy_output$feature_id, ids)) {
  stop_with("Final taxonomy output failed feature-ID validation.")
}

# ---- 7. Create classification summary ----

n_features <- length(ids)

summary_output <- data.frame(
  metric = c(
    "total_input_features",
    "classified_features",
    "unclassified_features",
    "classified_percent",
    "genus_assigned_features",
    "genus_assigned_percent",
    "species_assigned_features",
    "species_assigned_percent",
    "minimum_bootstrap"
  ),
  value = c(
    n_features,
    sum(classified),
    sum(!classified),
    round(100 * mean(classified), 2),
    sum(genus_assigned),
    round(100 * mean(genus_assigned), 2),
    sum(species_assigned),
    round(100 * mean(species_assigned), 2),
    min_boot
  )
)

# ---- 8. Write taxonomy and bootstrap outputs ----

write.table(
  taxonomy_output,
  file = file.path(outdir, "taxonomy_silva.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

if (!is.null(boot)) {
  boot_output <- data.frame(
    feature_id = ids,
    as.data.frame(boot, check.names = FALSE),
    check.names = FALSE
  )

  write.table(
    boot_output,
    file = file.path(outdir, "taxonomy_bootstraps.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}

write.table(
  summary_output,
  file = file.path(outdir, "classification_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ---- 9. Record reproducibility information ----

run_info <- data.frame(
  parameter = c(
    "run_timestamp_utc",
    "input_fasta",
    "input_feature_count",
    "input_fasta_md5",
    "genus_database",
    "genus_database_md5",
    "species_database",
    "species_database_md5",
    "reference_database_version",
    "minimum_bootstrap",
    "R_version",
    "Biostrings_version",
    "DADA2_version",
    "yaml_version"
  ),
  value = c(
    format(Sys.time(), tz = "UTC", usetz = TRUE),
    normalizePath(fasta),
    n_features,
    unname(tools::md5sum(fasta)),
    normalizePath(genus_db),
    unname(tools::md5sum(genus_db)),
    normalizePath(species_db),
    unname(tools::md5sum(species_db)),
    "SILVA 138.2",
    min_boot,
    R.version.string,
    as.character(utils::packageVersion("Biostrings")),
    as.character(utils::packageVersion("dada2")),
    as.character(utils::packageVersion("yaml"))
  )
)

write.table(
  run_info,
  file = file.path(outdir, "run_info.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "sessionInfo.txt")
)

# ---- 10. Final report ----

message("")
message("SILVA taxonomy assignment completed successfully.")
message("Input features: ", n_features)
message("Classified: ", sum(classified))
message("Unclassified: ", sum(!classified))
message("Genus assigned: ", sum(genus_assigned))
message("Species assigned: ", sum(species_assigned))
message("Output directory: ", normalizePath(outdir))

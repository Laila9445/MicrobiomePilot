# ============================================================
# MICROBIOME MULTIVERSE
# DADA2 SEQUENCE-PROCESSING MODULE
# Dataset: cohort_70
#
# Uses existing trimmed paired-end FASTQ files.
# Does NOT repeat QC or trimming.
#
# Reuses the validated cohort_70 RDS checkpoints when present.
# If a checkpoint is absent, the corresponding stage is run and
# saved. Checkpoints are specific to this dataset/configuration.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

required_packages <- c("dada2", "Biostrings", "ShortRead", "jsonlite")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install these packages before running: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})


# ============================================================
# 2. CONFIGURATION
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[[i + 1]]
}

PROJECT_DIR <- normalizePath(
  get_arg("--project-root", "."),
  winslash = "/",
  mustWork = TRUE
)

MANIFEST_PATH <- get_arg(
  "--manifest",
  file.path(PROJECT_DIR, "quality control", "trimmed_fastq_manifest.csv")
)

DATASET_NAME <- get_arg("--dataset", "cohort_70")

OUTPUT_DIR <- get_arg(
  "--out",
  file.path(PROJECT_DIR, "part_3", "outputs", "dada2")
)

THREADS_ARG <- suppressWarnings(as.integer(get_arg("--threads", "0")))
MULTITHREAD_VAL <- if (!is.na(THREADS_ARG) && THREADS_ARG > 1L) THREADS_ARG else FALSE

CHECKPOINT_DIR <- OUTPUT_DIR

PARAMETERS <- list(
  dataset = DATASET_NAME,
  method = "DADA2",
  input_type = "Previously trimmed paired-end FASTQ",
  additional_filtering = FALSE,
  error_learning_nbases = 1e8,
  pooling = FALSE,
  merge_min_overlap = 20,
  merge_max_mismatch = 0,
  chimera_method = "consensus",
  multithread = MULTITHREAD_VAL,
  feature_type = "ASV"
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_PATH <- file.path(OUTPUT_DIR, "execution.log")
METADATA_PATH <- file.path(OUTPUT_DIR, "method_metadata.json")
STATUS_PATH <- file.path(OUTPUT_DIR, "execution_status.json")


# ============================================================
# 3. LOGGING AND GENERAL HELPERS
# ============================================================

log_connection <- file(LOG_PATH, open = "wt")
sink(log_connection, split = TRUE)

close_log <- function() {
  while (sink.number() > 0) sink()
  try(close(log_connection), silent = TRUE)
}


write_json_file <- function(object, path) {
  jsonlite::write_json(
    object,
    path = path,
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null",
    na = "null"
  )
}

resolve_path <- function(path, base_dir) {
  path <- trimws(as.character(path))

  if (is.na(path) || path == "") {
    return(NA_character_)
  }

  is_absolute <- grepl("^[A-Za-z]:", path) ||
    startsWith(path, "\\\\") ||
    startsWith(path, "/")

  candidate <- if (is_absolute) {
    path
  } else {
    file.path(base_dir, path)
  }

  normalizePath(candidate, winslash = "/", mustWork = FALSE)
}

save_checkpoint <- function(object, filename) {
  path <- file.path(CHECKPOINT_DIR, filename)
  saveRDS(object, path, compress = FALSE)
  cat("Saved checkpoint:", filename, "\n")
  invisible(object)
}

load_or_run <- function(filename, stage_name, runner, validator = NULL) {
  path <- file.path(CHECKPOINT_DIR, filename)

  if (file.exists(path)) {
    cat("\n[CHECKPOINT] Reusing", stage_name, "from", filename, "\n")
    object <- readRDS(path)

    if (!is.null(validator) && !isTRUE(validator(object))) {
      stop(
        "Checkpoint validation failed for ", filename,
        ". Do not delete it automatically; inspect the object first."
      )
    }

    return(object)
  }

  cat("\n[RUN] Computing", stage_name, "...\n")
  object <- runner()

  if (!is.null(validator) && !isTRUE(validator(object))) {
    stop("Newly generated object failed validation: ", stage_name)
  }

  save_checkpoint(object, filename)
  object
}

validate_named_list <- function(x, expected_names, stage_name) {
  is.list(x) &&
    length(x) == length(expected_names) &&
    identical(names(x), expected_names)
}

validate_sequence_table <- function(x, expected_names) {
  is.matrix(x) &&
    nrow(x) == length(expected_names) &&
    identical(rownames(x), expected_names) &&
    ncol(x) > 0 &&
    all(is.finite(x)) &&
    all(x >= 0)
}

output_files <- list(
  feature_table = file.path(OUTPUT_DIR, "feature_table.csv"),
  representative_sequences = file.path(
    OUTPUT_DIR, "representative_sequences.fasta"
  ),
  asv_mapping = file.path(OUTPUT_DIR, "asv_mapping.csv"),
  read_tracking = file.path(OUTPUT_DIR, "read_tracking.csv"),
  processing_statistics = file.path(
    OUTPUT_DIR, "processing_statistics.csv"
  ),
  method_metadata = METADATA_PATH,
  execution_status = STATUS_PATH,
  execution_log = LOG_PATH
)


# ============================================================
# 4. MAIN PIPELINE
# ============================================================

execution_start <- Sys.time()
pipeline_status <- "FAILED"
failure_reason <- NULL
samples_processed <- 0L
features_recovered <- 0L

cat("============================================================\n")
cat("MICROBIOME MULTIVERSE - DADA2\n")
cat("============================================================\n")
cat("Project:", PROJECT_DIR, "\n")
cat("Manifest:", MANIFEST_PATH, "\n")
cat("Output:", OUTPUT_DIR, "\n")
cat("Start:", as.character(execution_start), "\n")
cat("R version:", R.version.string, "\n")
cat("DADA2 version:", as.character(packageVersion("dada2")), "\n")
cat("Parameters:\n")
print(PARAMETERS)


tryCatch({

  # ----------------------------------------------------------
  # 4.1 Validate manifest and input files
  # ----------------------------------------------------------

  cat("\n--- 4.1 INPUT VALIDATION ---\n")

  if (!file.exists(MANIFEST_PATH)) {
    stop("Manifest not found: ", MANIFEST_PATH)
  }

  manifest <- read.csv(
    MANIFEST_PATH,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_columns <- c(
    "sample_id",
    "forward_path_or_URL",
    "reverse_path_or_URL",
    "read_layout"
  )

  missing_columns <- setdiff(required_columns, names(manifest))
  if (length(missing_columns) > 0) {
    stop(
      "Manifest is missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  manifest$sample_id <- trimws(as.character(manifest$sample_id))

  if (identical(DATASET_NAME, "cohort_70") && nrow(manifest) != 70L) {
    stop("Expected 70 cohort_70 samples; found ", nrow(manifest), ".")
  }
  if (nrow(manifest) < 1L) {
    stop("Manifest contains zero samples.")
  }

  if (anyNA(manifest$sample_id) ||
      any(manifest$sample_id == "") ||
      anyDuplicated(manifest$sample_id)) {
    stop("Sample IDs are missing, blank, or duplicated.")
  }

  if (!all(tolower(manifest$read_layout) == "paired-end")) {
    stop("Every cohort_70 sample must have read_layout = paired-end.")
  }

  sample_names <- manifest$sample_id

  fnFs <- vapply(
    manifest$forward_path_or_URL,
    resolve_path,
    character(1),
    base_dir = PROJECT_DIR
  )

  fnRs <- vapply(
    manifest$reverse_path_or_URL,
    resolve_path,
    character(1),
    base_dir = PROJECT_DIR
  )

  names(fnFs) <- sample_names
  names(fnRs) <- sample_names

  missing_forward <- !file.exists(fnFs)
  missing_reverse <- !file.exists(fnRs)

  if (any(missing_forward) || any(missing_reverse)) {
    stop(
      "FASTQ files missing. Forward: ", sum(missing_forward),
      "; reverse: ", sum(missing_reverse),
      ". Check the corrected manifest paths."
    )
  }

  if (anyDuplicated(fnFs) || anyDuplicated(fnRs)) {
    stop("Duplicate FASTQ paths detected.")
  }

  if (any(file.info(fnFs)$size <= 0) ||
      any(file.info(fnRs)$size <= 0)) {
    stop("One or more FASTQ files are empty.")
  }

  cat("Validated samples:", length(sample_names), "\n")
  cat("All paired FASTQ files exist and are non-empty.\n")


  # ----------------------------------------------------------
  # 4.2 Read counts
  # ----------------------------------------------------------

  cat("\n--- 4.2 INPUT READ COUNTS ---\n")

  input_forward <- as.numeric(ShortRead::countFastq(fnFs))
  input_reverse <- as.numeric(ShortRead::countFastq(fnRs))

  names(input_forward) <- sample_names
  names(input_reverse) <- sample_names

  if (any(input_forward <= 0) || any(input_reverse <= 0)) {
    stop("At least one FASTQ file contains zero reads.")
  }


  # ----------------------------------------------------------
  # 4.3 Learn error models (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.3 ERROR LEARNING ---\n")

  valid_err_model <- function(x) {
    (is.matrix(x) && nrow(x) > 0 && ncol(x) > 0) ||
      (is.list(x) && is.matrix(x$err_out) && nrow(x$err_out) > 0 && ncol(x$err_out) > 0)
  }

  err_fnFs <- fnFs
  err_fnRs <- fnRs
  if (length(sample_names) == 1L && input_forward[1] > 250000) {
    sub_f <- file.path(OUTPUT_DIR, "_err_sub_R1.fastq.gz")
    sub_r <- file.path(OUTPUT_DIR, "_err_sub_R2.fastq.gz")
    sampler_f <- ShortRead::FastqSampler(fnFs[1], n = 250000L)
    set.seed(20261221L)
    ShortRead::writeFastq(ShortRead::yield(sampler_f), sub_f, mode = "w", compress = TRUE)
    close(sampler_f)
    sampler_r <- ShortRead::FastqSampler(fnRs[1], n = 250000L)
    set.seed(20261221L)
    ShortRead::writeFastq(ShortRead::yield(sampler_r), sub_r, mode = "w", compress = TRUE)
    close(sampler_r)
    err_fnFs <- sub_f
    err_fnRs <- sub_r
  }

  errF <- load_or_run(
    "forward_error_model.rds",
    "forward error model",
    function() learnErrors(
      err_fnFs,
      nbases = PARAMETERS$error_learning_nbases,
      multithread = PARAMETERS$multithread
    ),
    valid_err_model
  )

  errR <- load_or_run(
    "reverse_error_model.rds",
    "reverse error model",
    function() learnErrors(
      err_fnRs,
      nbases = PARAMETERS$error_learning_nbases,
      multithread = PARAMETERS$multithread
    ),
    valid_err_model
  )
  unlink(c(file.path(OUTPUT_DIR, "_err_sub_R1.fastq.gz"), file.path(OUTPUT_DIR, "_err_sub_R2.fastq.gz")))


  # ----------------------------------------------------------
  # 4.4 Dereplication (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.4 DEREPLICATION ---\n")

  as_named_list <- function(obj, snames) {
    if (length(snames) == 1L && !identical(class(obj)[1], "list")) {
      obj <- list(obj)
    }
    names(obj) <- snames
    obj
  }

  derepFs <- load_or_run(
    "dereplicated_forward.rds",
    "forward dereplication",
    function() as_named_list(derepFastq(fnFs, verbose = TRUE), sample_names),
    function(x) validate_named_list(x, sample_names, "forward dereplication")
  )

  derepRs <- load_or_run(
    "dereplicated_reverse.rds",
    "reverse dereplication",
    function() as_named_list(derepFastq(fnRs, verbose = TRUE), sample_names),
    function(x) validate_named_list(x, sample_names, "reverse dereplication")
  )


  # ----------------------------------------------------------
  # 4.5 Denoising (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.5 DENOISING ---\n")

  dadaFs <- load_or_run(
    "denoised_forward.rds",
    "forward denoising",
    function() as_named_list(dada(
      derepFs,
      err = errF,
      pool = PARAMETERS$pooling,
      multithread = PARAMETERS$multithread
    ), sample_names),
    function(x) validate_named_list(x, sample_names, "forward denoising")
  )

  dadaRs <- load_or_run(
    "denoised_reverse.rds",
    "reverse denoising",
    function() as_named_list(dada(
      derepRs,
      err = errR,
      pool = PARAMETERS$pooling,
      multithread = PARAMETERS$multithread
    ), sample_names),
    function(x) validate_named_list(x, sample_names, "reverse denoising")
  )


  # ----------------------------------------------------------
  # 4.6 Merge paired-end reads (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.6 PAIRED-END MERGING ---\n")

  mergers <- load_or_run(
    "merged_pairs.rds",
    "paired-end merging",
    function() as_named_list(mergePairs(
      dadaFs,
      derepFs,
      dadaRs,
      derepRs,
      minOverlap = PARAMETERS$merge_min_overlap,
      maxMismatch = PARAMETERS$merge_max_mismatch,
      verbose = TRUE
    ), sample_names),
    function(x) validate_named_list(x, sample_names, "paired-end merging")
  )


  # ----------------------------------------------------------
  # 4.7 Construct sequence table (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.7 SEQUENCE TABLE ---\n")

  seqtab <- load_or_run(
    "sequence_table.rds",
    "sequence table construction",
    function() {
      st <- makeSequenceTable(mergers)
      rownames(st) <- sample_names
      st
    },
    function(x) validate_sequence_table(x, sample_names)
  )


  # ----------------------------------------------------------
  # 4.8 Remove chimeras (cached)
  # ----------------------------------------------------------

  cat("\n--- 4.8 CHIMERA REMOVAL ---\n")

  seqtab_nochim <- load_or_run(
    "sequence_table_nochim.rds",
    "chimera removal",
    function() removeBimeraDenovo(
      seqtab,
      method = PARAMETERS$chimera_method,
      multithread = PARAMETERS$multithread,
      verbose = TRUE
    ),
    function(x) validate_sequence_table(x, sample_names)
  )

  if (ncol(seqtab_nochim) == 0) {
    stop("No non-chimeric ASVs were recovered.")
  }

  if (!identical(rownames(seqtab), sample_names) ||
      !identical(rownames(seqtab_nochim), sample_names)) {
    stop("Sample order in sequence tables does not match the manifest.")
  }


  # ----------------------------------------------------------
  # 4.9 Generate deterministic ASV IDs and export outputs
  # ----------------------------------------------------------

  cat("\n--- 4.9 ASV EXPORT ---\n")

  asv_sequences <- sort(colnames(seqtab_nochim))
  seqtab_export <- seqtab_nochim[
    , asv_sequences, drop = FALSE
  ]

  asv_ids <- sprintf("DADA2_ASV_%06d", seq_along(asv_sequences))
  colnames(seqtab_export) <- asv_ids

  feature_table <- t(seqtab_export)
  rownames(feature_table) <- asv_ids

  write.csv(
    feature_table,
    output_files$feature_table,
    quote = FALSE
  )

  dna_sequences <- Biostrings::DNAStringSet(asv_sequences)
  names(dna_sequences) <- asv_ids

  Biostrings::writeXStringSet(
    dna_sequences,
    filepath = output_files$representative_sequences,
    format = "fasta"
  )

  asv_mapping <- data.frame(
    feature_id = asv_ids,
    feature_type = "ASV",
    method = "DADA2",
    sequence = asv_sequences,
    sequence_length = nchar(asv_sequences),
    stringsAsFactors = FALSE
  )

  write.csv(
    asv_mapping,
    output_files$asv_mapping,
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # 4.10 Read tracking and processing statistics
  # ----------------------------------------------------------

  cat("\n--- 4.10 READ TRACKING ---\n")

  get_denoised_reads <- function(x) sum(getUniques(x))

  denoised_forward <- vapply(dadaFs, get_denoised_reads, numeric(1))
  denoised_reverse <- vapply(dadaRs, get_denoised_reads, numeric(1))

  merged_reads <- vapply(
    mergers,
    function(x) sum(x$abundance),
    numeric(1)
  )

  nonchim_reads <- rowSums(seqtab_nochim)
  chimera_removed <- rowSums(seqtab) - nonchim_reads

  tracking <- data.frame(
    sample_id = sample_names,
    input_forward = unname(input_forward[sample_names]),
    input_reverse = unname(input_reverse[sample_names]),
    denoised_forward = unname(denoised_forward[sample_names]),
    denoised_reverse = unname(denoised_reverse[sample_names]),
    merged = unname(merged_reads[sample_names]),
    nonchim = unname(nonchim_reads[sample_names]),
    chimera_removed = unname(chimera_removed[sample_names]),
    stringsAsFactors = FALSE
  )

  tracking$forward_retention_percent <- with(
    tracking, ifelse(input_forward > 0,
                     100 * denoised_forward / input_forward, NA_real_)
  )

  tracking$reverse_retention_percent <- with(
    tracking, ifelse(input_reverse > 0,
                     100 * denoised_reverse / input_reverse, NA_real_)
  )

  # Merge retention is relative to denoised forward reads.
  tracking$merge_retention_from_denoised_forward_percent <- with(
    tracking, ifelse(denoised_forward > 0,
                     100 * merged / denoised_forward, NA_real_)
  )

  tracking$nonchim_retention_from_merged_percent <- with(
    tracking, ifelse(merged > 0,
                     100 * nonchim / merged, NA_real_)
  )

  tracking$total_retention_from_input_forward_percent <- with(
    tracking, ifelse(input_forward > 0,
                     100 * nonchim / input_forward, NA_real_)
  )

  write.csv(
    tracking,
    output_files$read_tracking,
    row.names = FALSE
  )

  total_input <- sum(tracking$input_forward)
  total_merged <- sum(tracking$merged)
  total_nonchim <- sum(tracking$nonchim)

  processing_statistics <- data.frame(
    metric = c(
      "Samples processed",
      "Input forward reads",
      "Input reverse reads",
      "Denoised forward reads",
      "Denoised reverse reads",
      "Merged read pairs",
      "Non-chimeric read pairs",
      "Chimeric reads removed",
      "Initial unique merged sequences",
      "Final non-chimeric ASVs",
      "Overall non-chimeric retention from input forward reads (%)"
    ),
    value = c(
      nrow(seqtab_nochim),
      sum(tracking$input_forward),
      sum(tracking$input_reverse),
      sum(tracking$denoised_forward),
      sum(tracking$denoised_reverse),
      total_merged,
      total_nonchim,
      sum(tracking$chimera_removed),
      ncol(seqtab),
      ncol(seqtab_nochim),
      if (total_input > 0) 100 * total_nonchim / total_input else NA_real_
    ),
    stringsAsFactors = FALSE
  )

  write.csv(
    processing_statistics,
    output_files$processing_statistics,
    row.names = FALSE
  )


  # ----------------------------------------------------------
  # 4.11 Validate all exported outputs and feature identity
  # ----------------------------------------------------------

  cat("\n--- 4.11 OUTPUT VALIDATION ---\n")

  feature_table_check <- read.csv(
    output_files$feature_table,
    row.names = 1,
    check.names = FALSE
  )

  mapping_check <- read.csv(
    output_files$asv_mapping,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  fasta_check <- Biostrings::readDNAStringSet(
    output_files$representative_sequences
  )

  stopifnot(
    nrow(feature_table_check) == ncol(seqtab_nochim),
    ncol(feature_table_check) == length(sample_names),
    identical(rownames(feature_table_check), mapping_check$feature_id),
    identical(names(fasta_check), mapping_check$feature_id),
    identical(unname(as.character(fasta_check)), mapping_check$sequence),
    identical(colnames(feature_table_check), sample_names),
    all(as.matrix(feature_table_check) >= 0),
    !anyNA(feature_table_check)
  )

  required_output_paths <- unlist(output_files, use.names = TRUE)
  required_output_paths <- required_output_paths[
    !names(required_output_paths) %in% c(
    "execution_status", "method_metadata", "execution_log"
  )
  ]

  output_validation <- data.frame(
    file = names(required_output_paths),
    path = unname(required_output_paths),
    exists = file.exists(required_output_paths),
    size_bytes = ifelse(
      file.exists(required_output_paths),
      file.info(required_output_paths)$size,
      0
    ),
    stringsAsFactors = FALSE
  )

  output_validation$valid <- output_validation$exists &
    output_validation$size_bytes > 0

  write.csv(
    output_validation,
    file.path(OUTPUT_DIR, "output_validation.csv"),
    row.names = FALSE
  )

  if (!all(output_validation$valid)) {
    stop("One or more required output files are missing or empty.")
  }

  samples_processed <- nrow(seqtab_nochim)
  features_recovered <- ncol(seqtab_nochim)

  if (identical(DATASET_NAME, "cohort_70") && samples_processed != 70L) {
    stop("Expected 70 samples in final output; found ", samples_processed)
  }
  if (samples_processed != nrow(manifest)) {
    stop("Expected ", nrow(manifest), " samples in final output; found ", samples_processed)
  }


  # ----------------------------------------------------------
  # 4.12 Save metadata
  # ----------------------------------------------------------

  cat("\n--- 4.12 METHOD METADATA ---\n")

  metadata <- list(
    method = "DADA2",
    dataset = PARAMETERS$dataset,
    feature_type = "ASV",
    input_type = PARAMETERS$input_type,
    input_manifest = MANIFEST_PATH,
    samples_processed = samples_processed,
    features_recovered = features_recovered,
    input_forward_reads = sum(tracking$input_forward),
    input_reverse_reads = sum(tracking$input_reverse),
    merged_read_pairs = total_merged,
    nonchim_read_pairs = total_nonchim,
    overall_nonchim_retention_percent =
      if (total_input > 0) 100 * total_nonchim / total_input else NA_real_,
    software = list(
      R = R.version.string,
      dada2 = as.character(packageVersion("dada2")),
      Biostrings = as.character(packageVersion("Biostrings")),
      ShortRead = as.character(packageVersion("ShortRead")),
      jsonlite = as.character(packageVersion("jsonlite")),
      Bioconductor = if (requireNamespace("BiocManager", quietly = TRUE)) {
        as.character(BiocManager::version())
      } else {
        NA_character_
      }
    ),
    parameters = PARAMETERS,
    primers = list(
      forward = "GTGCCAGCMGCCGCGGTAA",
      reverse = "GGACTACHVGGGTWTCTAAT",
      target_region = "16S V4 (515F-806R)"
    ),
    checkpoint_policy = paste(
      "Existing cohort_70 RDS checkpoints are reused when present.",
      "Checkpoint files must correspond to the manifest and parameters",
      "recorded for this completed cohort_70 run."
    ),
    execution_started = as.character(execution_start),
    execution_finished = as.character(Sys.time()),
    output_files = as.list(output_files)
  )

  write_json_file(metadata, METADATA_PATH)

  if (!file.exists(METADATA_PATH) || file.info(METADATA_PATH)$size <= 0) {
    stop("Method metadata JSON was not created correctly.")
  }

  pipeline_status <- "SUCCESS"

  cat("\n============================================================\n")
  cat("DADA2 PIPELINE COMPLETED SUCCESSFULLY\n")
  cat("Samples:", samples_processed, "\n")
  cat("Final ASVs:", features_recovered, "\n")
  cat("Non-chimeric reads:", total_nonchim, "\n")
  cat(
    "Overall read retention from forward input:",
    round(100 * total_nonchim / total_input, 2), "%\n"
  )
  cat("============================================================\n")

}, error = function(e) {
  failure_reason <<- conditionMessage(e)
  pipeline_status <<- "FAILED"
  cat("\nDADA2 PIPELINE FAILED:\n")
  cat(failure_reason, "\n")
})


# ============================================================
# 5. FINAL EXECUTION STATUS
# ============================================================

# Close the log sink before writing the final status report.
close_log()
execution_end <- Sys.time()

status_report <- list(
  method = "DADA2",
  dataset = PARAMETERS$dataset,
  status = pipeline_status,
  reason = failure_reason,
  samples_processed = samples_processed,
  features_recovered = features_recovered,
  execution_started = as.character(execution_start),
  execution_finished = as.character(execution_end),
  output_paths = as.list(output_files)
)

write_json_file(status_report, STATUS_PATH)

cat("\nFinal execution status:", pipeline_status, "\n")
cat("Status report:", STATUS_PATH, "\n")

if (pipeline_status != "SUCCESS") {
  stop(
    "DADA2 did not complete successfully. See execution.log and ",
    STATUS_PATH,
    " for the failure reason."
  )
}

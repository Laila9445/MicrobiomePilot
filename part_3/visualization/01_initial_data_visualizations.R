# ============================================================
# MicrobiomePilot
# Initial cohort, sequencing depth, retention and prevalence
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

project <- getwd()

out_qc <- file.path(
  project, "outputs_deblur_full/visualizations/01_qc"
)

out_deblur <- file.path(
  project, "outputs_deblur_full/visualizations/02_deblur"
)

dir.create(out_qc, recursive=TRUE, showWarnings=FALSE)
dir.create(out_deblur, recursive=TRUE, showWarnings=FALSE)

# ------------------------------------------------------------
# 1. Load and validate data
# ------------------------------------------------------------

counts_file <- file.path(
  project, "outputs_deblur_full/tables/deblur_all_feature_table.tsv"
)

metadata_file <- file.path(
  project, "part_4/sample_metadata.csv"
)

counts_df <- read.delim(
  counts_file,
  check.names=FALSE,
  row.names=1
)

metadata <- read.csv(
  metadata_file,
  check.names=FALSE,
  stringsAsFactors=FALSE
)

counts <- as.matrix(counts_df)
storage.mode(counts) <- "numeric"

stopifnot(
  !anyNA(counts),
  all(counts >= 0),
  all(counts == round(counts)),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  !anyDuplicated(metadata$sample_id),
  setequal(colnames(counts), metadata$sample_id)
)

metadata <- metadata %>%
  mutate(
    group=factor(
      group,
      levels=c("Control", "Crohns", "Ulcerative_colitis")
    )
  )

# Reorder metadata to match the count table
metadata <- metadata[
  match(colnames(counts), metadata$sample_id),
]

stopifnot(identical(metadata$sample_id, colnames(counts)))

cat("Data validation passed.\n")
cat("Features:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")
cat("Total reads:", sum(counts), "\n")

# ------------------------------------------------------------
# 2. Sequencing depth per sample
# ------------------------------------------------------------

sample_depth <- data.frame(
  sample_id=colnames(counts),
  library_size=colSums(counts)
) %>%
  left_join(metadata, by="sample_id")

p_depth <- ggplot(
  sample_depth,
  aes(x=group, y=library_size, fill=group)
) +
  geom_boxplot(
    alpha=0.65,
    outlier.shape=NA,
    width=0.6
  ) +
  geom_jitter(
    aes(color=group),
    width=0.15,
    size=2.5,
    alpha=0.8
  ) +
  scale_y_log10(labels=label_comma()) +
  labs(
    title="Sequencing depth across the 70-sample cohort",
    subtitle="Deblur feature table; each point represents one sample",
    x="Disease group",
    y="Total feature-table reads per sample (log10 scale)",
    fill="Group",
    color="Group"
  ) +
  theme_bw(base_size=12) +
  theme(
    legend.position="none",
    axis.text.x=element_text(angle=15, hjust=1),
    plot.title=element_text(face="bold")
  )

ggsave(
  file.path(out_qc, "01_sequencing_depth_by_group.png"),
  p_depth, width=9, height=6, dpi=300
)

ggsave(
  file.path(out_qc, "01_sequencing_depth_by_group.pdf"),
  p_depth, width=9, height=6
)

# Save the underlying values
write.csv(
  sample_depth,
  file.path(out_qc, "01_sequencing_depth_values.csv"),
  row.names=FALSE
)

# ------------------------------------------------------------
# 3. Raw versus retained read pairs
# ------------------------------------------------------------

retention_file <- file.path(
  project, "quality control/02_trimming_retention_summary.csv"
)

retention <- read.csv(
  retention_file,
  check.names=FALSE
)

required_retention <- c(
  "sample_id", "raw_pairs", "kept_pairs", "pct_retained"
)

stopifnot(all(required_retention %in% names(retention)))
stopifnot(!anyDuplicated(retention$sample_id))

retention <- retention %>%
  left_join(
    metadata %>% select(sample_id, group),
    by="sample_id"
  )

stopifnot(!anyNA(retention$group))

p_retention <- ggplot(
  retention,
  aes(x=raw_pairs, y=kept_pairs, color=group)
) +
  geom_abline(
    intercept=0, slope=1,
    linetype="dashed", color="grey45"
  ) +
  geom_point(size=2.8, alpha=0.85) +
  scale_x_continuous(labels=label_comma()) +
  scale_y_continuous(labels=label_comma()) +
  labs(
    title="Raw versus retained read pairs",
    subtitle="Each point represents one sample; dashed line indicates 100% retention",
    x="Raw read pairs",
    y="Retained read pairs",
    color="Disease group"
  ) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold"))

ggsave(
  file.path(out_qc, "02_raw_vs_retained_read_pairs.png"),
  p_retention, width=9, height=6, dpi=300
)

ggsave(
  file.path(out_qc, "02_raw_vs_retained_read_pairs.pdf"),
  p_retention, width=9, height=6
)

p_retention_pct <- ggplot(
  retention,
  aes(x=group, y=pct_retained, fill=group)
) +
  geom_boxplot(
    alpha=0.65,
    outlier.shape=NA,
    width=0.6
  ) +
  geom_jitter(
    aes(color=group),
    width=0.15,
    size=2.5,
    alpha=0.8
  ) +
  labs(
    title="Read-retention percentage by disease group",
    subtitle="Based on the existing 70-sample trimming summary",
    x="Disease group",
    y="Retained read pairs (%)"
  ) +
  theme_bw(base_size=12) +
  theme(
    legend.position="none",
    axis.text.x=element_text(angle=15, hjust=1),
    plot.title=element_text(face="bold")
  )

ggsave(
  file.path(out_qc, "03_read_retention_by_group.png"),
  p_retention_pct, width=9, height=6, dpi=300
)

ggsave(
  file.path(out_qc, "03_read_retention_by_group.pdf"),
  p_retention_pct, width=9, height=6
)

# ------------------------------------------------------------
# 4. Feature prevalence versus mean relative abundance
# ------------------------------------------------------------

relative_abundance <- sweep(
  counts, 2, colSums(counts), FUN="/"
)

feature_prevalence <- rowSums(counts > 0)

mean_relative_abundance <- rowMeans(relative_abundance)

feature_summary <- data.frame(
  feature_id=rownames(counts),
  prevalence_n=feature_prevalence,
  prevalence_pct=100 * feature_prevalence / ncol(counts),
  mean_relative_abundance=mean_relative_abundance
)

p_prevalence <- ggplot(
  feature_summary,
  aes(
    x=prevalence_pct,
    y=mean_relative_abundance
  )
) +
  geom_point(
    alpha=0.55,
    size=2
  ) +
  scale_y_log10(
    labels=label_percent(accuracy=0.001)
  ) +
  scale_x_continuous(
    breaks=seq(0, 100, by=10),
    limits=c(0, 100)
  ) +
  labs(
    title="Feature prevalence versus mean relative abundance",
    subtitle="Each point represents one Deblur feature across 70 samples",
    x="Prevalence (% of samples containing the feature)",
    y="Mean relative abundance across samples (log10 scale)"
  ) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold"))

ggsave(
  file.path(out_deblur, "01_feature_prevalence_vs_abundance.png"),
  p_prevalence, width=9, height=6, dpi=300
)

ggsave(
  file.path(out_deblur, "01_feature_prevalence_vs_abundance.pdf"),
  p_prevalence, width=9, height=6
)

write.csv(
  feature_summary,
  file.path(out_deblur, "01_feature_prevalence_summary.csv"),
  row.names=FALSE
)

# ------------------------------------------------------------
# 5. Distribution of feature prevalence
# ------------------------------------------------------------

p_prevalence_dist <- ggplot(
  feature_summary,
  aes(x=prevalence_n)
) +
  geom_histogram(
    binwidth=1,
    boundary=0,
    closed="left"
  ) +
  scale_x_continuous(
    breaks=seq(0, 70, by=5)
  ) +
  labs(
    title="Distribution of feature prevalence",
    subtitle="Number of samples in which each feature was detected",
    x="Number of samples containing the feature",
    y="Number of features"
  ) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold"))

ggsave(
  file.path(out_deblur, "02_feature_prevalence_distribution.png"),
  p_prevalence_dist, width=9, height=6, dpi=300
)

ggsave(
  file.path(out_deblur, "02_feature_prevalence_distribution.pdf"),
  p_prevalence_dist, width=9, height=6
)

# ------------------------------------------------------------
# 6. Summary and reproducibility information
# ------------------------------------------------------------

summary_lines <- c(
  "MicrobiomePilot initial visualization run",
  paste("Run date:", Sys.Date()),
  paste("R version:", R.version.string),
  paste("Features:", nrow(counts)),
  paste("Samples:", ncol(counts)),
  paste("Total reads:", sum(counts)),
  paste("Control samples:", sum(metadata$group == "Control")),
  paste("Crohns samples:", sum(metadata$group == "Crohns")),
  paste("UC samples:", sum(metadata$group == "Ulcerative_colitis")),
  paste("Features detected in at least one sample:",
        sum(feature_prevalence > 0)),
  paste("Features detected in all samples:",
        sum(feature_prevalence == ncol(counts))),
  "",
  "Figures use the saved full-cohort Deblur feature table.",
  "Relative abundance was calculated per sample by dividing",
  "each feature count by that sample's total count."
)

writeLines(
  summary_lines,
  file.path(out_deblur, "initial_visualization_run_info.txt")
)

cat("\n========== VISUALIZATION RUN COMPLETE ==========\n")
cat("QC output:", out_qc, "\n")
cat("Deblur output:", out_deblur, "\n")
cat("Generated 5 figures in PNG and PDF formats.\n")

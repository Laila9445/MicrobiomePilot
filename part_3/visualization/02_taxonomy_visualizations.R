suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(scales)
  library(pheatmap)
})

# ============================================================
# 1. PATHS AND INPUTS
# ============================================================

base <- "outputs_deblur_full"
out  <- file.path(base, "visualizations", "03_taxonomy")

dir.create(out, recursive=TRUE, showWarnings=FALSE)

count_file <- file.path(
  base, "tables", "deblur_all_feature_table.tsv"
)

taxonomy_file <- file.path(
  base, "silva", "cohort_70_full_20261212",
  "taxonomy_silva.tsv"
)

metadata_file <- "part_4/sample_metadata.csv"

counts_df <- read.delim(
  count_file,
  check.names=FALSE,
  stringsAsFactors=FALSE
)

tax <- read.delim(
  taxonomy_file,
  check.names=FALSE,
  stringsAsFactors=FALSE
)

metadata <- read.csv(
  metadata_file,
  stringsAsFactors=FALSE
)

# ============================================================
# 2. VALIDATE INPUT STRUCTURE AND MATCHING
# ============================================================

stopifnot("feature_id" %in% names(counts_df))
stopifnot("feature_id" %in% names(tax))

sample_ids <- setdiff(names(counts_df), "feature_id")

if (anyDuplicated(counts_df$feature_id)) {
  stop("Duplicate feature IDs in Deblur table.")
}

if (anyDuplicated(tax$feature_id)) {
  stop("Duplicate feature IDs in taxonomy table.")
}

if (!setequal(counts_df$feature_id, tax$feature_id)) {
  stop("Feature IDs do not match between counts and taxonomy.")
}

if (!setequal(sample_ids, metadata$sample_id)) {
  stop("Sample IDs do not match between counts and metadata.")
}

if (anyDuplicated(metadata$sample_id)) {
  stop("Duplicate sample IDs in metadata.")
}

rank_names <- c(
  "Kingdom", "Phylum", "Class", "Order",
  "Family", "Genus", "Species"
)

if (!all(rank_names %in% names(tax))) {
  stop("One or more expected taxonomy columns are missing.")
}

# Reorder taxonomy to match count-table feature order.
tax <- tax[
  match(counts_df$feature_id, tax$feature_id),
]

# Convert count columns to a numeric matrix.
count_matrix <- as.matrix(
  counts_df[, sample_ids, drop=FALSE]
)

storage.mode(count_matrix) <- "numeric"

if (anyNA(count_matrix) ||
    any(!is.finite(count_matrix)) ||
    any(count_matrix < 0) ||
    any(count_matrix != round(count_matrix))) {
  stop("Count table contains invalid values.")
}

if (any(colSums(count_matrix) == 0)) {
  stop("At least one sample has zero total reads.")
}

cat("Input validation passed.\n")
cat("Features:", nrow(count_matrix), "\n")
cat("Samples:", ncol(count_matrix), "\n")
cat("Total reads:", sum(count_matrix), "\n")

# ============================================================
# 3. TAXONOMIC CLASSIFICATION COMPLETENESS
# ============================================================

rank_summary <- data.frame(
  rank=rank_names,
  classified=sapply(
    rank_names,
    function(r) sum(!is.na(tax[[r]]) & trimws(tax[[r]]) != "")
  )
) %>%
  mutate(
    total_features=nrow(tax),
    unclassified=total_features-classified,
    classified_pct=100*classified/total_features,
    unclassified_pct=100*unclassified/total_features
  )

write.csv(
  rank_summary,
  file.path(out, "01_taxonomic_classification_completeness.csv"),
  row.names=FALSE
)

p_completeness <- ggplot(
  rank_summary,
  aes(x=factor(rank, levels=rank_names), y=classified_pct)
) +
  geom_col(fill="#3977A8", width=0.7) +
  geom_text(
    aes(label=sprintf("%.1f%%", classified_pct)),
    vjust=-0.4,
    size=3.5
  ) +
  scale_y_continuous(
    limits=c(0, 110),
    breaks=seq(0, 100, 20),
    labels=function(x) paste0(x, "%")
  ) +
  labs(
    title="SILVA taxonomic classification completeness",
    subtitle="Percentage of Deblur features assigned at each taxonomic rank",
    x="Taxonomic rank",
    y="Features classified (%)"
  ) +
  theme_minimal(base_size=12) +
  theme(
    axis.text.x=element_text(angle=35, hjust=1),
    plot.title=element_text(face="bold")
  )

ggsave(
  file.path(out, "01_taxonomic_classification_completeness.png"),
  p_completeness, width=9, height=5, dpi=300
)

ggsave(
  file.path(out, "01_taxonomic_classification_completeness.pdf"),
  p_completeness, width=9, height=5
)

# ============================================================
# 4. FEATURE-LEVEL CLASSIFICATION STATUS
# ============================================================

status_long <- tax %>%
  select(feature_id, all_of(rank_names)) %>%
  pivot_longer(
    cols=all_of(rank_names),
    names_to="rank",
    values_to="taxon"
  ) %>%
  mutate(
    rank=factor(rank, levels=rank_names),
    classification=ifelse(
      is.na(taxon) | trimws(taxon) == "",
      "Unclassified",
      "Classified"
    )
  ) %>%
  count(rank, classification, name="feature_count")

p_status <- ggplot(
  status_long,
  aes(x=rank, y=feature_count, fill=classification)
) +
  geom_col(width=0.7) +
  scale_fill_manual(
    values=c(
      "Classified"="#3977A8",
      "Unclassified"="#D9A441"
    )
  ) +
  labs(
    title="Classified and unclassified features by rank",
    x="Taxonomic rank",
    y="Number of features",
    fill="Status"
  ) +
  theme_minimal(base_size=12) +
  theme(
    axis.text.x=element_text(angle=35, hjust=1),
    plot.title=element_text(face="bold")
  )

ggsave(
  file.path(out, "02_classified_vs_unclassified_features.png"),
  p_status, width=9, height=5, dpi=300
)

ggsave(
  file.path(out, "02_classified_vs_unclassified_features.pdf"),
  p_status, width=9, height=5
)

# ============================================================
# 5. PREPARE SAMPLE-LEVEL RELATIVE ABUNDANCE
# ============================================================

metadata$group <- factor(
  metadata$group,
  levels=c("Control", "Crohns", "Ulcerative_colitis")
)

# Each sample is converted to relative abundance independently.
relative_matrix <- sweep(
  count_matrix,
  2,
  colSums(count_matrix),
  FUN="/"
)

# Taxonomic labels preserve unresolved reads.
# Missing rank assignments are labelled using the deepest
# available parent rank rather than being silently discarded.

make_taxon_labels <- function(data, rank) {

  parent_map <- list(
    Phylum="Kingdom",
    Family="Order",
    Genus="Family"
  )

  parent <- parent_map[[rank]]

  assigned <- data[[rank]]
  parent_values <- data[[parent]]

  assigned[is.na(assigned) | trimws(assigned) == ""] <-
    NA_character_

  parent_values[
    is.na(parent_values) | trimws(parent_values) == ""
  ] <- "Unknown parent"

  missing <- is.na(assigned)

  assigned[missing] <- paste0(
    "Unclassified ", rank, " (",
    parent_values[missing], ")"
  )

  assigned
}

# ============================================================
# 6. TAXONOMIC COMPOSITION BY GROUP
# ============================================================

make_composition_plot <- function(rank, top_n) {

  tax_labels <- make_taxon_labels(tax, rank)

  feature_abundance <- as.data.frame(relative_matrix) %>%
    mutate(feature_id=tax$feature_id) %>%
    pivot_longer(
      cols=all_of(sample_ids),
      names_to="sample_id",
      values_to="relative_abundance"
    ) %>%
    mutate(taxon=tax_labels[
      match(feature_id, tax$feature_id)
    ])

  # Aggregate multiple features assigned to the same taxon.
  taxon_sample <- feature_abundance %>%
    group_by(sample_id, taxon) %>%
    summarise(
      relative_abundance=sum(relative_abundance),
      .groups="drop"
    ) %>%
    left_join(
      metadata %>% select(sample_id, group),
      by="sample_id"
    )

  # Equal-weight average across samples within each group.
  group_means <- taxon_sample %>%
    group_by(group, taxon) %>%
    summarise(
      mean_relative_abundance=mean(relative_abundance),
      .groups="drop"
    )

  write.csv(
    group_means,
    file.path(
      out,
      paste0("composition_", tolower(rank), "_group_means.csv")
    ),
    row.names=FALSE
  )

  # Select the most abundant taxa across all groups.
  top_taxa <- group_means %>%
    group_by(taxon) %>%
    summarise(
      overall_mean=mean(mean_relative_abundance),
      .groups="drop"
    ) %>%
    arrange(desc(overall_mean)) %>%
    slice_head(n=top_n) %>%
    pull(taxon)

  plot_data <- group_means %>%
    mutate(
      taxon_plot=ifelse(taxon %in% top_taxa, taxon, "Other taxa")
    ) %>%
    group_by(group, taxon_plot) %>%
    summarise(
      mean_relative_abundance=sum(mean_relative_abundance),
      .groups="drop"
    )

  plot_data$taxon_plot <- factor(
    plot_data$taxon_plot,
    levels=c(
      setdiff(top_taxa, "Other taxa"),
      "Other taxa"
    )
  )

  p <- ggplot(
    plot_data,
    aes(
      x=group,
      y=mean_relative_abundance,
      fill=taxon_plot
    )
  ) +
    geom_col(width=0.72) +
    scale_y_continuous(
      labels=percent_format(accuracy=1),
      expand=expansion(mult=c(0, 0.02))
    ) +
    labs(
      title=paste(rank, "composition by disease group"),
      subtitle=paste(
        "Top", top_n,
        "taxa; remaining taxa combined as Other taxa"
      ),
      x="Group",
      y="Mean sample-level relative abundance",
      fill=rank
    ) +
    theme_minimal(base_size=11) +
    theme(
      plot.title=element_text(face="bold"),
      axis.text.x=element_text(angle=15, hjust=1),
      legend.text=element_text(size=8)
    )

  ggsave(
    file.path(
      out,
      paste0("03_", tolower(rank), "_composition_by_group.png")
    ),
    p, width=11, height=7, dpi=300
  )

  ggsave(
    file.path(
      out,
      paste0("03_", tolower(rank), "_composition_by_group.pdf")
    ),
    p, width=11, height=7
  )

  invisible(list(
    group_means=group_means,
    plot_data=plot_data
  ))
}

phylum_result <- make_composition_plot("Phylum", 10)
family_result <- make_composition_plot("Family", 12)
genus_result  <- make_composition_plot("Genus", 15)

# ============================================================
# 7. ABUNDANT GENERA HEATMAP
# ============================================================

genus_labels <- make_taxon_labels(tax, "Genus")

genus_long <- as.data.frame(relative_matrix) %>%
  mutate(feature_id=tax$feature_id) %>%
  pivot_longer(
    cols=all_of(sample_ids),
    names_to="sample_id",
    values_to="relative_abundance"
  ) %>%
  mutate(
    genus=genus_labels[
      match(feature_id, tax$feature_id)
    ]
  )

genus_sample <- genus_long %>%
  group_by(genus, sample_id) %>%
  summarise(
    relative_abundance=sum(relative_abundance),
    .groups="drop"
  )

top_genera <- genus_sample %>%
  group_by(genus) %>%
  summarise(
    mean_abundance=mean(relative_abundance),
    .groups="drop"
  ) %>%
  arrange(desc(mean_abundance)) %>%
  filter(!grepl("^Unclassified Genus", genus)) %>%
  slice_head(n=25) %>%
  pull(genus)

heat_data <- genus_sample %>%
  filter(genus %in% top_genera) %>%
  select(genus, sample_id, relative_abundance) %>%
  pivot_wider(
    names_from=sample_id,
    values_from=relative_abundance,
    values_fill=0
  )

heat_matrix <- as.matrix(
  heat_data[, sample_ids, drop=FALSE]
)

rownames(heat_matrix) <- heat_data$genus

# Log transform for visualization only.
heat_matrix_log <- log10(heat_matrix + 1e-5)

annotation <- metadata %>%
  select(sample_id, group) %>%
  as.data.frame()

rownames(annotation) <- annotation$sample_id
annotation$sample_id <- NULL

annotation <- annotation[sample_ids, , drop=FALSE]

pheatmap(
  heat_matrix_log,
  scale="row",
  cluster_rows=TRUE,
  cluster_cols=TRUE,
  annotation_col=annotation,
  show_colnames=FALSE,
  fontsize_row=8,
  main="Top 25 assigned genera across samples\nRow-scaled log10 relative abundance",
  filename=file.path(out, "04_top25_genera_heatmap.png"),
  width=13,
  height=9
)

pheatmap(
  heat_matrix_log,
  scale="row",
  cluster_rows=TRUE,
  cluster_cols=TRUE,
  annotation_col=annotation,
  show_colnames=FALSE,
  fontsize_row=8,
  main="Top 25 assigned genera across samples\nRow-scaled log10 relative abundance",
  filename=file.path(out, "04_top25_genera_heatmap.pdf"),
  width=13,
  height=9
)

# Save heatmap input matrix for reproducibility.
write.csv(
  heat_matrix,
  file.path(out, "top25_genera_relative_abundance_matrix.csv")
)

# ============================================================
# 8. RUN INFORMATION
# ============================================================

writeLines(
  c(
    "Taxonomy visualization run",
    paste("Date:", Sys.time()),
    paste("Features:", nrow(count_matrix)),
    paste("Samples:", ncol(count_matrix)),
    paste("Total reads:", sum(count_matrix)),
    "Taxonomy: SILVA 138.2",
    "Classifier: DADA2 assignTaxonomy + addSpecies",
    "Minimum bootstrap: 50",
    "Relative abundance: per-sample counts divided by sample total",
    "Group composition: arithmetic mean of sample-level relative abundances",
    "Unclassified taxa retained using explicit rank/parent labels",
    "Heatmap: top 25 assigned genera; log10 transformation and row scaling for display only",
    "No samples or features removed from the primary count table."
  ),
  file.path(out, "taxonomy_visualization_run_info.txt")
)

cat("\n========== TAXONOMY VISUALIZATION RUN COMPLETE ==========\n")
cat("Classification summary saved.\n")
cat("Phylum, Family, and Genus composition saved.\n")
cat("Top genera heatmap saved.\n")
cat("Output directory:", out, "\n")

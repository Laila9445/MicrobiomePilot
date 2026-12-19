suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
})

out <- "outputs_deblur_full/visualizations/04_diversity"
dir.create(out, recursive=TRUE, showWarnings=FALSE)

counts_df <- read.delim(
  "outputs_deblur_full/tables/deblur_all_feature_table.tsv",
  check.names=FALSE
)

metadata <- read.csv(
  "part_4/sample_metadata.csv",
  stringsAsFactors=FALSE
)

sample_ids <- setdiff(names(counts_df), "feature_id")

stopifnot(setequal(sample_ids, metadata$sample_id))
stopifnot(!anyDuplicated(metadata$sample_id))

metadata <- metadata[match(sample_ids, metadata$sample_id), ]
metadata$group <- factor(
  metadata$group,
  levels=c("Control", "Crohns", "Ulcerative_colitis")
)

counts <- as.matrix(counts_df[, sample_ids, drop=FALSE])
storage.mode(counts) <- "numeric"

if (anyNA(counts) || any(counts < 0) ||
    any(counts != round(counts)) || any(colSums(counts) == 0)) {
  stop("Invalid count matrix.")
}

community <- t(counts)

cat("Input validation passed.\n")
cat("Features:", ncol(community), "\n")
cat("Samples:", nrow(community), "\n")
cat("Total reads:", sum(community), "\n")

# ------------------------------------------------------------
# 1. Alpha diversity
# ------------------------------------------------------------

alpha <- data.frame(
  sample_id=rownames(community),
  observed=specnumber(community),
  shannon=diversity(community, index="shannon"),
  simpson=diversity(community, index="simpson"),
  library_size=rowSums(community)
) %>%
  left_join(
    metadata %>% select(sample_id, group, age_years, sex),
    by="sample_id"
  )

write.csv(
  alpha,
  file.path(out, "01_alpha_diversity_values.csv"),
  row.names=FALSE
)

alpha_long <- alpha %>%
  pivot_longer(
    cols=c(observed, shannon, simpson),
    names_to="metric",
    values_to="value"
  )

p_alpha <- ggplot(alpha_long, aes(group, value, fill=group)) +
  geom_boxplot(outlier.shape=NA, alpha=0.7) +
  geom_jitter(width=0.12, alpha=0.6) +
  facet_wrap(~metric, scales="free_y") +
  labs(
    title="Alpha diversity across disease groups",
    x="Group",
    y="Diversity"
  ) +
  theme_minimal(base_size=12) +
  theme(legend.position="none")

ggsave(file.path(out, "01_alpha_diversity_by_group.png"),
       p_alpha, width=11, height=5, dpi=300)
ggsave(file.path(out, "01_alpha_diversity_by_group.pdf"),
       p_alpha, width=11, height=5)

alpha_global <- bind_rows(lapply(
  c("observed", "shannon", "simpson"),
  function(metric) {
    test <- kruskal.test(
      as.formula(paste(metric, "~ group")),
      data=alpha
    )
    data.frame(
      metric=metric,
      statistic=unname(test$statistic),
      df=unname(test$parameter),
      p_value=test$p.value
    )
  }
)) %>%
  mutate(p_adjusted_BH=p.adjust(p_value, method="BH"))

write.csv(
  alpha_global,
  file.path(out, "02_alpha_global_kruskal_tests.csv"),
  row.names=FALSE
)

alpha_pairwise <- bind_rows(lapply(
  c("observed", "shannon", "simpson"),
  function(metric) {
    test <- pairwise.wilcox.test(
      alpha[[metric]],
      alpha$group,
      p.adjust.method="BH",
      exact=FALSE
    )
    as.data.frame(as.table(test$p.value)) %>%
      filter(!is.na(Freq)) %>%
      transmute(
        metric=metric,
        group1=as.character(Var1),
        group2=as.character(Var2),
        p_adjusted_BH=Freq
      )
  }
))

write.csv(
  alpha_pairwise,
  file.path(out, "03_alpha_pairwise_wilcoxon_tests.csv"),
  row.names=FALSE
)

# ------------------------------------------------------------
# 2. Bray-Curtis dissimilarity
# ------------------------------------------------------------

relative <- decostand(community, method="total")
bray <- vegdist(relative, method="bray")

write.csv(
  as.matrix(bray),
  file.path(out, "04_bray_curtis_distance_matrix.csv")
)

# ------------------------------------------------------------
# 3. PCoA
# ------------------------------------------------------------

ordination <- cmdscale(bray, k=2, eig=TRUE, add=TRUE)

positive_eigen <- ordination$eig[ordination$eig > 0]
variance_pct <- 100 * ordination$eig[1:2] / sum(positive_eigen)

pcoa_df <- data.frame(
  sample_id=rownames(ordination$points),
  PCoA1=ordination$points[,1],
  PCoA2=ordination$points[,2]
) %>%
  left_join(metadata %>% select(sample_id, group), by="sample_id")

write.csv(
  pcoa_df,
  file.path(out, "05_pcoa_coordinates.csv"),
  row.names=FALSE
)

p_pcoa <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color=group)) +
  geom_point(size=3, alpha=0.85) +
  labs(
    title="Bray-Curtis PCoA",
    x=sprintf("PCoA1 (%.1f%%)", variance_pct[1]),
    y=sprintf("PCoA2 (%.1f%%)", variance_pct[2]),
    color="Group"
  ) +
  theme_minimal(base_size=12)

ggsave(file.path(out, "06_bray_curtis_pcoa.png"),
       p_pcoa, width=8, height=6, dpi=300)
ggsave(file.path(out, "06_bray_curtis_pcoa.pdf"),
       p_pcoa, width=8, height=6)

# ------------------------------------------------------------
# 4. Primary PERMANOVA
# ------------------------------------------------------------

set.seed(20261214)

permanova <- adonis2(
  bray ~ group,
  data=metadata,
  permutations=999,
  by="margin"
)

permanova_df <- as.data.frame(permanova)
permanova_df$term <- rownames(permanova_df)
rownames(permanova_df) <- NULL

write.csv(
  permanova_df,
  file.path(out, "07_permanova_group_only.csv"),
  row.names=FALSE
)

# ------------------------------------------------------------
# 5. PERMDISP
# ------------------------------------------------------------

dispersion <- betadisper(
  bray,
  metadata$group,
  type="median",
  bias.adjust=TRUE
)

dispersion_test <- permutest(
  dispersion,
  permutations=999
)

capture.output(
  {
    cat("PERMDISP ANOVA\n")
    print(anova(dispersion))
    cat("\nPERMDISP permutation test\n")
    print(dispersion_test)
  },
  file=file.path(out, "08_permdisp_results.txt")
)

dispersion_df <- data.frame(
  sample_id=names(dispersion$distances),
  distance_to_centroid=dispersion$distances,
  group=dispersion$group
)

p_dispersion <- ggplot(
  dispersion_df,
  aes(group, distance_to_centroid, fill=group)
) +
  geom_boxplot(outlier.shape=NA, alpha=0.7) +
  geom_jitter(width=0.12, alpha=0.6) +
  labs(
    title="Within-group Bray-Curtis dispersion",
    x="Group",
    y="Distance to group centroid"
  ) +
  theme_minimal(base_size=12) +
  theme(legend.position="none")

ggsave(file.path(out, "09_permdisp_by_group.png"),
       p_dispersion, width=8, height=5, dpi=300)
ggsave(file.path(out, "09_permdisp_by_group.pdf"),
       p_dispersion, width=8, height=5)

# ------------------------------------------------------------
# 6. Adjusted PERMANOVA sensitivity analysis
# ------------------------------------------------------------

complete <- complete.cases(
  metadata[, c("age_years", "sex", "group")]
)

adjusted_metadata <- droplevels(metadata[complete, , drop=FALSE])
adjusted_ids <- adjusted_metadata$sample_id

adjusted_bray <- as.dist(
  as.matrix(bray)[adjusted_ids, adjusted_ids]
)

set.seed(20261214)

adjusted_test <- adonis2(
  adjusted_bray ~ group + age_years + sex,
  data=adjusted_metadata,
  permutations=999,
  by="margin"
)

adjusted_df <- as.data.frame(adjusted_test)
adjusted_df$term <- rownames(adjusted_df)
rownames(adjusted_df) <- NULL

write.csv(
  adjusted_df,
  file.path(out, "10_permanova_adjusted_sensitivity.csv"),
  row.names=FALSE
)

# ------------------------------------------------------------
# 7. Run information
# ------------------------------------------------------------

writeLines(
  c(
    paste("Run date:", Sys.time()),
    paste("Features:", ncol(community)),
    paste("Samples:", nrow(community)),
    paste("Total reads:", sum(community)),
    paste("Adjusted complete cases:", sum(complete)),
    "Alpha: Observed features, Shannon, Simpson",
    "Alpha global tests: Kruskal-Wallis",
    "Alpha pairwise tests: Wilcoxon, BH adjustment",
    "Beta: Bray-Curtis on sample-level relative abundance",
    "Ordination: PCoA",
    "Primary PERMANOVA: group-only, 999 permutations",
    "Dispersion: PERMDISP, 999 permutations",
    "Adjusted PERMANOVA: group + age + sex",
    "No samples excluded from primary analysis."
  ),
  file.path(out, "diversity_run_info.txt")
)

cat("\n========== DIVERSITY ANALYSIS COMPLETE ==========\n")
cat("Primary samples:", nrow(metadata), "\n")
cat("Adjusted complete cases:", sum(complete), "\n")
cat("Output directory:", out, "\n")

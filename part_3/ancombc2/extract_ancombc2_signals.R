base <- "outputs_deblur_full/ancombc2/model_comparison_20261213"

global <- read.csv(
  file.path(base, "global_model_comparison.csv"),
  check.names = FALSE
)

main <- read.csv(
  file.path(base, "group_contrast_model_comparison.csv"),
  check.names = FALSE
)

# Identify features significant in at least one global model.
global_q <- c(
  "adjusted__q_val",
  "unadjusted_complete__q_val",
  "unadjusted_all__q_val"
)

global_hits <- global[
  apply(global[, global_q, drop = FALSE], 1, function(x) {
    any(x < 0.05, na.rm = TRUE)
  }),
]

global_hits <- global_hits[
  order(global_hits$adjusted__q_val,
        global_hits$unadjusted_complete__q_val,
        global_hits$unadjusted_all__q_val,
        na.last = TRUE),
]

# Identify features significant in at least one Crohns or UC contrast.
contrast_q <- c(
  "adjusted__q_groupCrohns",
  "unadjusted_complete__q_groupCrohns",
  "unadjusted_all__q_groupCrohns",
  "adjusted__q_groupUlcerative_colitis",
  "unadjusted_complete__q_groupUlcerative_colitis",
  "unadjusted_all__q_groupUlcerative_colitis"
)

contrast_hits <- main[
  apply(main[, contrast_q, drop = FALSE], 1, function(x) {
    any(x < 0.05, na.rm = TRUE)
  }),
]

contrast_hits <- contrast_hits[
  order(
    pmin(
      contrast_hits$adjusted__q_groupCrohns,
      contrast_hits$unadjusted_complete__q_groupCrohns,
      contrast_hits$unadjusted_all__q_groupCrohns,
      contrast_hits$adjusted__q_groupUlcerative_colitis,
      contrast_hits$unadjusted_complete__q_groupUlcerative_colitis,
      contrast_hits$unadjusted_all__q_groupUlcerative_colitis,
      na.rm = TRUE
    )
  ),
]

write.csv(
  global_hits,
  file.path(base, "global_significant_taxa_union.csv"),
  row.names = FALSE
)

write.csv(
  contrast_hits,
  file.path(base, "contrast_significant_taxa_union.csv"),
  row.names = FALSE
)

cat("\nGLOBAL SIGNIFICANT TAXA UNION\n")
cat("Features:", nrow(global_hits), "\n")
print(global_hits[, c(
  "taxon",
  global_q,
  "adjusted__diff_abn",
  "unadjusted_complete__diff_abn",
  "unadjusted_all__diff_abn",
  "adjusted__passed_ss",
  "unadjusted_complete__passed_ss",
  "unadjusted_all__passed_ss",
  "adjusted__diff_robust_abn",
  "unadjusted_complete__diff_robust_abn",
  "unadjusted_all__diff_robust_abn",
  "assigned_taxonomy",
  "resolution"
)], row.names = FALSE)

cat("\nGROUP CONTRAST SIGNIFICANT TAXA UNION\n")
cat("Features:", nrow(contrast_hits), "\n")
print(contrast_hits[, c(
  "taxon",
  "adjusted__lfc_groupCrohns",
  "adjusted__q_groupCrohns",
  "unadjusted_complete__lfc_groupCrohns",
  "unadjusted_complete__q_groupCrohns",
  "unadjusted_all__lfc_groupCrohns",
  "unadjusted_all__q_groupCrohns",
  "adjusted__lfc_groupUlcerative_colitis",
  "adjusted__q_groupUlcerative_colitis",
  "unadjusted_complete__lfc_groupUlcerative_colitis",
  "unadjusted_complete__q_groupUlcerative_colitis",
  "unadjusted_all__lfc_groupUlcerative_colitis",
  "unadjusted_all__q_groupUlcerative_colitis",
  "assigned_taxonomy",
  "resolution"
)], row.names = FALSE)

cat("\nSaved:\n")
cat("global_significant_taxa_union.csv\n")
cat("contrast_significant_taxa_union.csv\n")

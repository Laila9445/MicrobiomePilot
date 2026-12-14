# MicrobiomePilot: restore core differential-abundance R packages
#
# Target:
#   R 4.6.x
#   Bioconductor 3.24
#
# Core packages:
#   ANCOMBC 2.16.0
#   Maaslin2 1.28.0
#   mia 1.22.1
#   TreeSummarizedExperiment 2.22.0
#
# Run inside the microbiome_da Conda environment:
#   Rscript part_3/environment/install_microbiome_da.R

options(
  repos = c(CRAN = "https://cloud.r-project.org")
)

# Install BiocManager only if it is missing.
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Select the Bioconductor release used by this project.
BiocManager::install(
  version = "3.24",
  ask = FALSE
)

# Configure CRAN and Bioconductor repositories.
options(
  repos = BiocManager::repositories()
)

# Expected core package versions from the analysis environment.
expected <- c(
  ANCOMBC = "2.16.0",
  Maaslin2 = "1.28.0",
  mia = "1.22.1",
  TreeSummarizedExperiment = "2.22.0"
)

# Install core packages and their dependencies.
BiocManager::install(
  names(expected),
  ask = FALSE,
  update = FALSE
)

# Verify the installed versions.
actual <- vapply(
  names(expected),
  function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      return(NA_character_)
    }

    as.character(packageVersion(pkg))
  },
  character(1)
)

verification <- data.frame(
  Package = names(expected),
  Expected = unname(expected),
  Installed = unname(actual),
  Match = unname(actual) == unname(expected),
  stringsAsFactors = FALSE
)

cat("\n===== CORE PACKAGE VERIFICATION =====\n")
print(verification, row.names = FALSE)

cat("\nR version:", R.version.string, "\n")
cat(
  "Bioconductor version:",
  as.character(BiocManager::version()),
  "\n"
)

# Stop if the requested Bioconductor release or package versions differ.
if (as.character(BiocManager::version()) != "3.24") {
  stop("Bioconductor version does not match the project specification.")
}

if (any(is.na(actual)) || any(actual != expected)) {
  stop(
    paste(
      "Package version mismatch.",
      "The configured repositories may no longer provide",
      "the exact versions used in the original analysis."
    )
  )
}

cat("\nCore package verification passed.\n")

cat("\n===== SESSION INFORMATION =====\n")
print(sessionInfo())

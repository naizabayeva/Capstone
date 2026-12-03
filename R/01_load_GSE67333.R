# 01_load_GSE67333.R
# Dataset: GSE67333 (hippocampus)

# 0. Setup
source("R/00_setup.R")

# Store the GEO dataset accession number so that it can be reused
acc <- "GSE67333"


# 1. Load gene expression counts
# Load the NCBI-generated RNA-seq counts based on the
# GRCh38.p13 human reference genome
x <- read_ncbi_counts(acc)


# 2. Load and align sample metadata
# Load the sample information from the locally saved
# GEO series matrix file.
pd <- read_series_matrix(need_file(file.path(raw_dir(acc), "GSE67333_series_matrix.txt.gz")))

# Rearrange the metadata rows to match the order of samples
# (columns) in the gene expression count matrix.
# This ensures that each sample is paired with its own metadata.
pd <- pd[match(colnames(x$counts), pd$geo_accession), ]

# Stop the script if any sample in the count matrix
# could not be matched to its GEO metadata.
stopifnot(!anyNA(pd$geo_accession))


# 3. Assign diagnostic groups and collect sample information
# Extract the original diagnostic group from the GEO metadata.
grp <- pd[["subject group:ch1"]]

# Create a sample metadata table containing:
# - Unique GEO sample identifier
# - Original sample title
# - Diagnostic group (AD or Control)
# - Age and sex
# - APOE genotype
# - Braak stage (measure of neurofibrillary tangle progression)
samples <- data.frame(sample_id = colnames(x$counts), title = pd$title,
                      group = ifelse(grepl("^LOAD", grp), "AD", "Control"), # LOAD stands for late-onset AD
                      age = pd[["age (yrs):ch1"]], sex = pd[["gender:ch1"]],
                      apoe = pd[["apoe genotype:ch1"]], braak = pd[["braak stage:ch1"]])

# Cross-check the assigned diagnostic groups against the original GEO sample titles.
# Stop the script if the two sources disagree.
stopifnot(all(grepl("^LOAD", samples$title) == (samples$group == "AD")))

# Convert the diagnostic group into a categorical variable.
samples$group <- factor(samples$group, levels = c("Control", "AD"))


# 4. Save the loaded data and quality-control results
save_loaded(acc, x$counts, x$genes, samples, notes = c(
  paste("Genes without NCBI symbol:", sum(is.na(x$genes$symbol))),
  paste("Duplicated symbols:", sum(duplicated(na.omit(x$genes$symbol)))),
  "One control is aged '>90' (GEO caps ages); kept as text here."))
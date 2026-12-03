# 03_load_GSE159699.R
# Dataset: GSE159699 (lateral temporal cortex)
# Expected samples according to Shah et al. (Table 1):
# 12 Alzheimer's disease (AD) and 18 controls.

# 0. Setup
source("R/00_setup.R")

acc <- "GSE159699"


# 1. Load gene expression counts -------------------------------

# This dataset uses the original authors' count table generated using STAR
# This is the count file used by Shah et al.
f <- need_file(file.path(raw_dir(acc), "GSE159699_summary_count.star.txt.gz"))
tab <- read.delim(f, check.names = FALSE)

# Remove unnecessary whitespace from column names.
colnames(tab) <- trimws(colnames(tab))

# Convert the count table into a matrix.
# The first column contains gene identifiers, while all
#remaining columns contain expression counts for each sample.
# Use the gene identifiers as the matrix row names.
counts <- as.matrix(tab[, -1]); rownames(counts) <- tab[[1]]


# 2. Record gene identifiers

# Create a gene annotation table using the identifiers
# provided in the original count file.
genes <- data.frame(gene_id = tab[[1]], symbol = tab[[1]])

# Count repeated gene symbols for transparency.
dup_n <- sum(duplicated(genes$symbol))


# 3. Load sample metadata
pd <- read_series_matrix(need_file(file.path(raw_dir(acc), "GSE159699_series_matrix.txt.gz")))

# Remove the trailing " [RNA-seq]" text from GEO sample titles.
# This makes the sample identifiers comparable to the
# column names in the gene expression count matrix.
pd$sample_id <- sub(" \\[RNA-seq\\]$", "", pd$title)


# 4. Assign diagnostic groups and collect sample information
samples <- data.frame(sample_id = colnames(counts))

# Extract the final part of each sample name.
# The expected subgroups are:
# AD    = Alzheimer's disease
# Old   = older control
# Young = younger control
samples$subgroup <- sub(".*-", "", samples$sample_id)

# Standardise the diagnostic labels.
# AD samples are labelled AD, while both older and younger labelled Control.
samples$group <- ifelse(samples$subgroup == "AD", "AD", "Control")

# Extract the A or T letter embedded in the sample identifier.
samples$tissue_code <- sub("^[0-9]+-[0-9]+([AT])-.*", "\\1", samples$sample_id)

# Match each sample to its original GEO accession number
samples$geo_accession <- pd$geo_accession[match(samples$sample_id, pd$sample_id)]
samples$geo_age <- pd[["age:ch1"]][match(samples$sample_id, pd$sample_id)]


# 5. Check sample alignment and diagnostic information
stopifnot(!anyNA(samples$geo_accession))

# Identify the samples assigned to the control group.
ctl <- samples$group == "Control"

# Verify that the age category recorded in GEO agrees
# with the subgroup extracted from each control sample name.
stopifnot(all(tolower(samples$geo_age[ctl]) == tolower(samples$subgroup[ctl])))


# 6. Select which control samples to include
# If the selected rule is "older_only", exclude younger controls
# while retaining AD samples and older controls.

# Apply the same selection to both the sample metadata and
# count matrix so that the samples remain correctly aligned.

if (CFG[[acc]]$choice_controls == "older_only") {
  keep <- samples$subgroup != "Young"
  samples <- samples[keep, ]; counts <- counts[, keep]
}

# Convert the diagnostic group into a categorical variable.
# Place Control first so that it serves as the reference group
# under standard treatment coding in later statistical analyses.
samples$group <- factor(samples$group, levels = c("Control", "AD"))


# 7. Save the loaded data and quality-control results
save_loaded(acc, counts, genes, samples, notes = c(
  paste("Controls used:", CFG[[acc]]$choice_controls),
  paste("Subgroups:", paste(names(table(samples$subgroup)), table(samples$subgroup), collapse = ", ")),
  paste("Duplicated gene symbols:", dup_n),
  "Sample names end in A or T after the number; meaning not stated on GEO (see A/T check)."))
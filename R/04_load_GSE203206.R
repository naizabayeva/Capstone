# 04_load_GSE203206.R
# Dataset: GSE203206 (occipital lobe)

# 0. Setup
source("R/00_setup.R")
acc <- "GSE203206"


# 1. Load gene expression counts
f <- need_file(file.path(raw_dir(acc), "GSE203206_Subramaniam.ADRC_brain.counts.tsv.gz"))
tab <- read.delim(f, check.names = FALSE)

colnames(tab)[1] <- "gene_id"

counts <- as.matrix(tab[, -1]); rownames(counts) <- tab$gene_id


# 2. Record gene identifiers
genes <- data.frame(gene_id = tab$gene_id, symbol = NA_character_)


# 3. Load sample metadata

# Load the separate metadata table provided by the original authors
meta <- read.delim(need_file(file.path(raw_dir(acc), "GSE203206_Subramaniam.ADRC_brain.metadata.tsv.gz")),
                   check.names = FALSE)

# Load the GEO series matrix
pd <- read_series_matrix(need_file(file.path(raw_dir(acc), "GSE203206_series_matrix.txt.gz")))

# Rearrange the authors' metadata rows to match the order
# of samples in the gene expression count matrix.
m <- meta[match(colnames(counts), meta$SampleID), ]

stopifnot(!anyNA(m$SampleID))


# 4. Assign diagnostic groups and collect sample information

# Create a sample metadata table containing:
# - Unique sample identifier
# - Diagnostic group (AD or Control)
# - Disease onset category
# - Age and sex
# - Braak stage
# - RNA integrity number (RIN)
# - Post-mortem interval in hours (PMI)
# - APOE genotype

# Use the PATHDX field to assign diagnostic labels.

# Extract the first letter of each sample identifier
# to retain the original onset category:
# E = early-onset Alzheimer's disease
# L = late-onset Alzheimer's disease
# C = control

samples <- data.frame(sample_id = colnames(counts),
                      group = ifelse(m$PATHDX == "Alzheimers", "AD", "Control"),
                      onset = substr(colnames(counts), 1, 1),
                      age = m$AGE, sex = m$SEX, braak = m$BRAAK1,
                      rin = m$RIN, pmi = m$PMHOURS, apoe = m$APOE)


samples$geo_accession <- pd$geo_accession[match(samples$sample_id, pd$description)]


# 5. Check sample alignment and diagnostic information

# Stop the script if any sample could not be matched
stopifnot(!anyNA(samples$geo_accession))

# Cross-check diagnostic labels against the sample name prefix.
stopifnot(all((samples$onset == "C") == (samples$group == "Control")))


# 6. Select which samples to include

# Record the total number of samples in the original matrix
n_all <- ncol(counts)

# Primary run: leave out L_5017_OL_RNA_S87 (46 samples).
# Branch "all": keep all 47. Reasoning and evidence: see process notes, "GSE203206: 46 vs 47".
if (CFG[[acc]]$choice_samples == "primary") {
  keep <- samples$sample_id != "L_5017_OL_RNA_S87"
  samples <- samples[keep, ]; counts <- counts[, keep]
}

# Convert the diagnostic group into a categorical variable.
samples$group <- factor(samples$group, levels = c("Control", "AD"))


# 7. Save the loaded data and quality-control results
save_loaded(acc, counts, genes, samples, notes = c(
  paste("Samples in count file:", n_all, "| used:", ncol(counts)),
  paste("Non-integer values:", round(100 * mean(counts != round(counts)), 1),
        "% of entries (estimated counts); used as-is.")))
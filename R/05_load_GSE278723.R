# 05_load_GSE278723.R
# Dataset: GSE278723 (hippocampus CA1-CA4 + entorhinal cortex) 
# up to 5 samples per donor

# 0. Setup
source("R/00_setup.R")
acc <- "GSE278723"


# 1. Load gene expression counts
# Columns are named donor.region, e.g. "01.CA1"; "NX" in the file = entorhinal cortex (EC)
f <- need_file(file.path(raw_dir(acc), "GSE278723_Counts.txt.gz"))
tab <- read.delim(f, check.names = FALSE, row.names = NULL)
gene_ids <- tab[[1]]
counts <- as.matrix(tab[, -1]); rownames(counts) <- gene_ids


# 2. Record gene identifiers (the file already uses gene symbols)
genes <- data.frame(gene_id = gene_ids, symbol = gene_ids)


# 3. Split each column name into donor and brain region
donor  <- sub("\\..*", "", colnames(counts))
region <- sub(".*\\.", "", colnames(counts))

# The count file names donor 45 as "451" (sequence runs 44, 451, 46; no "451" in
# GEO's sample information). Correct it so every donor can be matched to a diagnosis.
donor[donor == "451"] <- "45"

# 4. Assign diagnostic groups from GEO's sample information file
# GEO provides one diagnosis per donor (NC, AD, CAA, AD+CAA); no age, sex or PMI.
geo_lab <- read.delim(need_file(file.path(raw_dir(acc), "GSE278723_sample_information.txt.gz")),
                      colClasses = "character")
samples <- data.frame(sample_id = colnames(counts), donor = donor, region = region,
                      label = geo_lab$Group[match(donor, geo_lab$Sample.ID)])

# Stop if any donor has no diagnosis on GEO
stopifnot(!anyNA(samples$label))


# 5. Keep AD and control donors only (drop CAA and AD+CAA)
keep <- samples$label %in% c("NC", "AD")
samples <- samples[keep, ]; counts <- counts[, keep]

# Convert the diagnostic group into a categorical variable.
samples$group <- factor(ifelse(samples$label == "AD", "AD", "Control"), levels = c("Control", "AD"))

# Check that each donor has exactly one diagnosis across its regions
don <- unique(samples[, c("donor", "group")])
stopifnot(!any(duplicated(don$donor)))


# 6. Save the loaded data and quality-control results
# donor = ... makes the summary count donors, not samples
save_loaded(acc, counts, genes, samples, donor = samples$donor, notes = c(
  paste("Samples AD / Control:", sum(samples$group == "AD"), "/", sum(samples$group == "Control")),
  paste("Samples per region:", paste(names(table(samples$region)), table(samples$region), collapse = ", "),
        "(NX = entorhinal cortex)"),
  "Diagnosis from GEO sample information; no age, sex or PMI available on GEO."))
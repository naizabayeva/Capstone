# 02_load_GSE95587.R
# Dataset: GSE95587 (fusiform gyrus)
# 84 Alzheimer's disease (AD) and 33 controls.

# 0. Setup
source("R/00_setup.R")

acc <- "GSE95587"


# 1. Load gene expression counts
x <- read_ncbi_counts(acc)


# 2. Load and align sample metadata
pd <- read_series_matrix(need_file(file.path(raw_dir(acc), "GSE95587_series_matrix.txt.gz")))

pd <- pd[match(colnames(x$counts), pd$geo_accession), ]

stopifnot(!anyNA(pd$geo_accession))


# 3. Assign diagnostic groups and collect sample information
dx <- pd[["diagnosis:ch1"]]


samples <- data.frame(sample_id = colnames(x$counts),
                      group = ifelse(grepl("alzheimer", dx, ignore.case = TRUE), "AD", "Control"),
                      age = as.numeric(pd[["age at death:ch1"]]), sex = pd[["Sex:ch1"]],
                      braak = pd[["braak score:ch1"]], rin = as.numeric(pd[["rin_score:ch1"]]),
                      pmi = as.numeric(pd[["post_mortem_interval:ch1"]]),
                      case_id = pd[["caseid:ch1"]])

stopifnot(all(dx %in% c("Alzheimer's disease", "control")))

samples$group <- factor(samples$group, levels = c("Control", "AD"))


# 4. Save the loaded data and quality-control results ----------
save_loaded(acc, x$counts, x$genes, samples, notes = c(
  paste("Genes without NCBI symbol:", sum(is.na(x$genes$symbol))),
  paste("Duplicated symbols:", sum(duplicated(na.omit(x$genes$symbol)))),
  paste("Unique case IDs:", length(unique(samples$case_id)))))
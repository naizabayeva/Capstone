# 00_setup.R -- shared paths and helpers. Sourced by every script.
#It defines file paths, loads dataset settings and provides reusable functions for loading, saving, etc. 

# Load the package used to read the YAML configuration file
suppressPackageStartupMessages({
  library(yaml)
})

# 1. Find the Capstone project folder and read its configuration
# Start in the current working directory and move up one folder at a time
#until config/datasets.yaml is found. Stop if the file cannot be located.
find_root <- function() {
  d <- normalizePath(getwd())
  while (!file.exists(file.path(d, "config", "datasets.yaml"))) {
    up <- dirname(d)
    if (up == d) stop("Run from inside the Capstone project folder.")
    d <- up
  }
  d
}
ROOT <- find_root()
CFG  <- yaml::read_yaml(file.path(ROOT, "config", "datasets.yaml"))

# 2. Select the sample inclusion rule for each dataset
# By default, use the settings in datasets.yaml. An environment variable
#such as CHOICE_GSE203206=all can override the sample selection for a run.
for (a in grep("^GSE", names(CFG), value = TRUE)) {
  k <- grep("^choice_", names(CFG[[a]]), value = TRUE)
  v <- Sys.getenv(paste0("CHOICE_", a), "")
  if (length(k) && nzchar(v)) CFG[[a]][[k]] <- v
}
# Return an empty label for the Shah selection, or the alternative choice name.
choice_tag <- function(acc) {            # "" for the primary choice, else the branch value
  k <- grep("^choice_", names(CFG[[acc]]), value = TRUE)
  if (!length(k) || CFG[[acc]][[k]] == "primary") "" else CFG[[acc]][[k]]
}
# Add an underscore before the alternative choice name for use in filenames.
sfx <- function(acc) {
  t <- choice_tag(acc)
  if (nzchar(t)) paste0("_", t) else ""
}
# Construct the path for the saved R dataset object (.rds).
loaded_file <- function(acc) {
  file.path(ROOT, "data", "processed", acc,
            paste0(acc, "_loaded", sfx(acc), ".rds"))
}

# 3. Define standard folders for each GEO accession (acc)
# Raw data are downloaded separately. Create processed and results folders automatically when needed.
raw_dir <- function(acc) {
  file.path(ROOT, "data", "raw", acc)
}
proc_dir <- function(acc) {
  p <- file.path(ROOT, "data", "processed", acc)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}
res_dir <- function(acc) {
  p <- file.path(ROOT, "results", acc)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

# Stop if a required input file is missing and show where to place it.
need_file <- function(path) {
  if (!file.exists(path)) stop("Missing raw file: ", path,
                               "\nDownload it from GEO into ", dirname(path))
  path
}

# 4. Read sample metadata from a locally downloaded GEO series matrix
# Return the sample information table, rather than the expression matrix.
read_series_matrix <- function(path) {
  suppressPackageStartupMessages(library(GEOquery))
  gse <- GEOquery::getGEO(filename = path, getGPL = FALSE)
  Biobase::pData(gse)
}

# 5. Compare sample or donor counts with Shah et al. (Table 1)
# Use the reference AD and control counts stored in datasets.yaml.
# If donor IDs are supplied, keep the first entry for each donor so that
# repeated tissue samples do not count as separate people.
check_vs_shah <- function(acc, group, donor = NULL) {
  ref <- CFG[[acc]]
  if (!is.null(donor)) {
    u <- !duplicated(donor)
    group <- group[u]
  }
  ours <- c(ad = sum(group == "AD"), control = sum(group == "Control"))
  data.frame(dataset = acc, unit = if (is.null(donor)) "samples" else "donors",
             ad_ours = ours[["ad"]], ad_shah = ref$ad,
             control_ours = ours[["control"]], control_shah = ref$control,
             match = ours[["ad"]] == ref$ad && ours[["control"]] == ref$control)
}

# 6. Save the loaded dataset and document the loading step
# Inputs: count matrix (genes x samples), gene annotations, sample metadata, optional notes, and optional donor IDs.
# Save the loaded object + a short text summary + session info + QC figure
save_loaded <- function(acc, counts, genes, samples, notes = character(), donor = NULL) {
  stopifnot(identical(colnames(counts), samples$sample_id),
            nrow(counts) == nrow(genes))
  obj <- list(counts = counts, genes = genes, samples = samples,
              created = format(Sys.time(), tz = "UTC", usetz = TRUE))
  proc_dir(acc); saveRDS(obj, loaded_file(acc))
  
  g <- if (is.null(donor)) samples$group else samples$group[!duplicated(donor)]
  lines <- c(
    paste("Dataset:", acc, "-", CFG[[acc]]$region),
    paste("Genes x samples:", nrow(counts), "x", ncol(counts)),
    paste0("AD / Control (", if (is.null(donor)) "samples" else "donors", "): ",
           sum(g == "AD"), " / ", sum(g == "Control")),
    paste("Integer counts:", all(counts == round(counts))),
    if (length(notes)) c("Notes:", paste("-", notes)))
  writeLines(lines, file.path(res_dir(acc), paste0("load_summary", sfx(acc), ".txt")))
  writeLines(capture.output(sessionInfo()), file.path(res_dir(acc), "sessionInfo_load.txt"))
  cat(lines, sep = "\n"); cat("\n")
  plot_load_qc(acc, counts, genes, samples)
  invisible(obj)
}

# Read NCBI-generated GEO counts (GeneID x GSM) and attach NCBI gene symbols
read_ncbi_counts <- function(acc) {
  f <- need_file(file.path(raw_dir(acc), paste0(acc, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")))
  a <- file.path(raw_dir(acc), "Human.GRCh38.p13.annot.tsv.gz")
  if (!file.exists(a)) a <- need_file(file.path(ROOT, "data", "raw", "Human.GRCh38.p13.annot.tsv.gz"))
  tab <- read.delim(f, check.names = FALSE)
  ann <- read.delim(a, quote = "", check.names = FALSE)
  counts <- as.matrix(tab[, -1]); rownames(counts) <- tab$GeneID
  genes <- data.frame(gene_id = as.character(tab$GeneID),
                      symbol  = ann$Symbol[match(tab$GeneID, ann$GeneID)],
                      gene_type = ann$GeneType[match(tab$GeneID, ann$GeneID)])
  list(counts = counts, genes = genes)
}
# 8. Shared figure settings
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })
COL_GROUP <- c(Control = "#257de0", AD = "#f47230") # Diagnosis: control = blue, AD = orange.
COL_DIR   <- c(Up = "#dc3c3d", Down = "#2370cd", "Not DEG" = "#c4c4c4") 
# Differential expression: up = red, down = blue, not DEG = grey.
COL_SEX   <- c(female = "#00b894", male = "#6a4ce2") # Sex check: female = green, male = purple.
theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec"),
                  strip.text = element_text(face = "bold"), legend.position = "bottom",
                  plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "#666666")))
save_fig <- function(p, dir, name, w, h) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, name), p, width = w, height = h, dpi = 200, bg = "white")
}
# 9. Define analysis units and plot labels
UNITS <- data.frame(acc  = c("GSE67333","GSE95587","GSE159699","GSE203206", rep("GSE278723", 5)),
                    unit = c("GSE67333","GSE95587","GSE159699","GSE203206","CA1","CA2","CA3","CA4","NX"))
UNITS$label <- ifelse(UNITS$acc == UNITS$unit, UNITS$unit,
                      paste("GSE278723", ifelse(UNITS$unit == "NX", "EC", UNITS$unit)))
# Convert analysis unit IDs to display labels in a consistent plotting order.
lab_of <- function(u) factor(UNITS$label[match(u, UNITS$unit)], levels = UNITS$label)
# Plot individual observations and a boxplot for each diagnosis group.
jitter_by_group <- function(d, y, ylab) ggplot(d, aes(group, .data[[y]], colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "#9c9c9c") +
  geom_jitter(width = 0.15, height = 0, size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = COL_GROUP) + labs(x = NULL, y = ylab, colour = NULL)

# 10. Check agreement between recorded sex and Y-linked gene expression
Y_GENES <- c(RPS4Y1 = "ENSG00000129824", DDX3Y = "ENSG00000067048", KDM5D = "ENSG00000012817",
             UTY = "ENSG00000183878", EIF1AY = "ENSG00000198692")
sex_check <- function(counts, genes, samples) {
  ids <- sub("\\..*", "", ifelse(is.na(genes$symbol), genes$gene_id, genes$symbol))
  # Convert raw counts to log2 counts per million (CPM) for this QC check.
  lc <- edgeR::cpm(counts, log = TRUE)
  yi <- which(ids %in% c(names(Y_GENES), Y_GENES))
  # Read the first character of the recorded sex field, if available.
  rec <- if ("sex" %in% names(samples)) toupper(substr(samples$sex, 1, 1)) else rep(NA, ncol(lc))
  d <- data.frame(sample_id = samples$sample_id, group = samples$group,
                  recorded = ifelse(is.na(rec), "not recorded", ifelse(rec == "F", "female", "male")),
                  y_score = colMeans(lc[yi, , drop = FALSE]), n_y_genes = length(yi))
  # Apply the current screening threshold to the mean Y-gene log2 CPM.
  d$from_expression <- ifelse(d$y_score > 1, "male", "female")
  d$mismatch <- d$recorded != "not recorded" & d$recorded != d$from_expression
  d
}

# 11. Create quality-control figures for each loaded dataset
plot_load_qc <- function(acc, counts, genes, samples) {
  out <- file.path(res_dir(acc), "figures")
  # Calculate total counts per sample in millions as a library-size measure.
  s <- samples
  s$lib_m <- colSums(counts, na.rm = TRUE) / 1e6
  p1 <- jitter_by_group(s, "lib_m", "Library size (million reads)") +
    (if ("region" %in% names(s)) facet_wrap(~ region, nrow = 1) else NULL) +
    labs(title = "Sequencing depth")
  # Save the sample-level sex-marker screening results and plot the scores.
  sx <- sex_check(counts, genes, samples)
  write.csv(sx, file.path(res_dir(acc), paste0("sex_check", sfx(acc), ".csv")), row.names = FALSE)
  n_bad <- sum(sx$mismatch)
  p2 <- ggplot(sx, aes(recorded, y_score, colour = from_expression)) +
    geom_hline(yintercept = 1, linetype = 2, colour = "#9c9c9c") +
    geom_jitter(aes(shape = mismatch), width = 0.2, height = 0, size = 2, alpha = 0.85) +
    scale_colour_manual(values = COL_SEX) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), labels = c("agrees", "disagrees"), drop = FALSE) +
    labs(x = "Recorded sex", y = "Y-gene score (mean log2 CPM)", colour = "Sex from expression", shape = NULL,
         title = "Sex check", subtitle = if (all(sx$recorded == "not recorded")) "No sex on GEO"
         else paste(n_bad, "of", nrow(sx), "samples disagree"))
  # Plot available age, RNA integrity number (RIN), and postmortem interval (PMI) values by diagnosis to inspect potential group differences.
  cov <- intersect(c("age", "rin", "pmi"), names(s))
  ps <- list(p1, p2)
  if (length(cov)) {
    # If donor IDs exist, use the first sample per donor for these plots.
    d <- s
    if ("donor" %in% names(d)) d <- d[!duplicated(d$donor), ]
    # Convert covariates to numeric values. A value such as >90 becomes 90;
    cv <- do.call(rbind, lapply(cov, function(v) data.frame(group = d$group, variable = toupper(v),
                                                            value = suppressWarnings(as.numeric(sub(">", "", d[[v]]))))))
    cv <- cv[!is.na(cv$value), ]
    ps[[3]] <- jitter_by_group(cv, "value", NULL) + facet_wrap(~ variable, scales = "free_y", nrow = 1) +
      labs(title = "Covariates by diagnosis")
  }
  # Combine the available QC panels and save one figure for this selection.
  p <- wrap_plots(ps, nrow = 1, widths = c(if ("region" %in% names(s)) 2.5 else 1, 1, length(cov))[seq_along(ps)]) +
    plot_annotation(title = paste(acc, "- loaded data check", if (nzchar(sfx(acc))) paste0("(", choice_tag(acc), ")") else ""),
                    subtitle = "Check: no sample with unusual depth; AD and controls similar in depth and covariates; recorded sex matches expression")
  save_fig(p, out, paste0("load_qc", sfx(acc), ".png"), 4 + 3.5 * length(ps) + 2 * length(cov), 4.5)
}
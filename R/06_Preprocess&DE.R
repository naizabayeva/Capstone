# 06_preprocess_de.R 

# Prepare each discovery dataset for differential expression (DE).
# Compare AD with controls using limma-voom; analyse GSE278723 by region.

source("R/00_setup.R")
suppressPackageStartupMessages({ library(edgeR); library(limma) })
DE <- CFG$de

# Use the DE settings in datasets.yaml unless overridden for this run.
# Save the main analysis and alternative settings in separate folders.
DE$filter <- Sys.getenv("DE_FILTER", DE$filter)       # allow command-line override for branches
DE$design <- Sys.getenv("DE_DESIGN", DE$design)

# By default run all five datasets; DE_DATASETS can select a subset.
ALL <- c("GSE67333", "GSE95587", "GSE159699", "GSE203206", "GSE278723")
datasets <- strsplit(Sys.getenv("DE_DATASETS", paste(ALL, collapse = ",")), ",")[[1]]
setting <- paste0("filter-", DE$filter, "_design-", DE$design)
choices <- Filter(nzchar, sapply(ALL, choice_tag))            # sample-choice branches in use
if (length(choices)) setting <- paste0(setting, "_", paste0(names(choices), "-", choices, collapse = "_"))
primary <- DE$filter == "shah" && DE$design == "diagnosis" && !length(choices)
out_root <- if (primary) file.path(ROOT, "results", "de") else file.path(ROOT, "results", "de_branches", setting)

# Use gene symbols when available, otherwise keep the original gene IDs.
# Add suffixes to repeated names so every row has a unique label; do not merge genes.
row_names <- function(x) {
  ids <- ifelse(is.na(x$genes$symbol), x$genes$gene_id, x$genes$symbol)
  make.unique(as.character(ids))
}

# Clean, filter, normalise, fit one count matrix
run_de <- function(counts, samples, tag) {
  # Clean: missing counts -> 0 (Shah does the same; our files have none)
  n_na <- sum(is.na(counts)); counts[is.na(counts)] <- 0
  # Covariate branch: drop samples with a missing covariate before anything else
  if (DE$design == "covariates") {
    cd <- covariate_design(samples, samples$group)
    ok <- complete.cases(cd$df)
    samples <- samples[ok, ]; counts <- counts[, ok]
  }
  group <- droplevels(samples$group)
  dge <- DGEList(counts = counts, group = group)
  dge <- calcNormFactors(dge, method = "TMM")
  
  # Filter low-expression genes
  if (DE$filter == "shah") {
    lcpm <- cpm(dge, log = TRUE, prior.count = 1)
    keep <- rowSums(lcpm > 1) >= min(table(group))
  } else if (DE$filter == "paper_text") {
    # Methods 2.2 wording: log2(CPM + 1) >= 1 (Shah's code uses the rule above)
    keep <- rowSums(log2(cpm(dge) + 1) >= 1) >= min(table(group))
  } else {
    keep <- filterByExpr(dge, group = group)
  }
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")     # Recalculate TMM factors using the retained genes
  
  # Choose whether to compare diagnoses alone or also adjust for available covariates.
  cd <- covariate_design(samples, group)
  design <- if (DE$design == "diagnosis") model.matrix(~ group) else model.matrix(cd$formula, data = cd$df)
  
  # voom estimates how expression variability depends on average expression.
  # limma fits a model for each gene and eBayes moderates the variance estimates.
  # Extract the AD-versus-control results and save the trend for plotting.
  v   <- voom(dge, design, save.plot = TRUE)
  fit <- eBayes(lmFit(v, design))
  tt  <- topTable(fit, coef = "groupAD", number = Inf, sort.by = "P")
  tt$SE <- abs(tt$logFC / tt$t)                    # moderated SE, used by the meta-analysis
  tt[] <- lapply(tt, function(v) if (is.numeric(v)) signif(v, 10) else v)  # stable across computers
  tt <- cbind(gene = rownames(tt), tt)
  
  # Apply Shah's per-study screen using raw p-values and absolute log2 fold changes.
  deg <- tt$P.Value < DE$deg_p & abs(tt$logFC) > DE$deg_lfc
  # QC record for 08_plots.R: what the filter/normalisation/voom steps did
  dens <- function(m) lapply(seq_len(ncol(m)), function(j) {
    d <- density(m[, j], n = 256, from = -6, to = 16); data.frame(x = d$x, y = d$y) })
  lc0 <- cpm(DGEList(counts), log = TRUE, prior.count = 1)
  mds <- plotMDS(v, top = 500, plot = FALSE)
  qc <- list(samples = samples, lib_raw = colSums(counts), norm_factors = dge$samples$norm.factors,
             dens_before = dens(lc0), dens_after = dens(v$E), covariates = colnames(design)[-(1:2)],
             voom_xy = v$voom.xy, voom_line = v$voom.line,
             mds = data.frame(dim1 = mds$x, dim2 = mds$y), mds_var = mds$var.explained[1:2])
  list(table = tt, qc = qc, n_in = nrow(counts), n_kept = sum(keep), n_na = n_na,
       up = sum(deg & tt$logFC > 0), down = sum(deg & tt$logFC < 0),
       n_ad = sum(group == "AD"), n_ctrl = sum(group == "Control"))
}

# Covariate branch: age + sex (+ RIN, PMI when >= 90% present); complete cases only.
# A dataset with no covariates on GEO (GSE159699) falls back to ~ group.
covariate_design <- function(samples, group) {
  cov <- c("age", "sex", "rin", "pmi")
  cov <- cov[cov %in% names(samples)]
  cov <- cov[vapply(cov, function(v) mean(!is.na(samples[[v]])) >= 0.9, logical(1))]
  df <- data.frame(group = group, samples[cov])
  if ("age" %in% cov) df$age <- suppressWarnings(as.numeric(sub(">", "", df$age)))
  list(df = df, formula = as.formula(paste("~", paste(c("group", cov), collapse = " + "))))
}

summ <- list(); qc_all <- list()
# Save each complete DE table and collect the summary and QC information.
save_one <- function(res, acc, tag) {
  d <- file.path(out_root, acc); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  f <- if (tag == acc) "full_DE_results.csv" else paste0("full_DE_results_", tag, ".csv")
  write.csv(res$table, file.path(d, f), row.names = FALSE)
  qc_all[[tag]] <<- res$qc
  summ[[tag]] <<- data.frame(dataset = acc, unit = tag, ad = res$n_ad, control = res$n_ctrl,
                             genes_in = res$n_in, genes_kept = res$n_kept,
                             deg_up = res$up, deg_down = res$down)
  cat(sprintf("%-14s kept %5d of %5d genes | DEGs up %4d down %4d\n",
              tag, res$n_kept, res$n_in, res$up, res$down))
}

# Read the saved loading-stage objects using the current sample-selection settings.
for (acc in datasets) {
  x <- readRDS(loaded_file(acc))
  rownames(x$counts) <- row_names(x)
  if (acc != "GSE278723") {
    save_one(run_de(x$counts, x$samples, acc), acc, acc)
  } else {
    # Each region separately: one sample per donor within a region
    for (r in c("CA1", "CA2", "CA3", "CA4", "NX")) {
      i <- x$samples$region == r
      save_one(run_de(x$counts[, i], x$samples[i, ], r), acc, r)
    }
  }
}

s <- do.call(rbind, summ)
s$setting <- setting
write.csv(s, file.path(out_root, "de_summary.csv"), row.names = FALSE)
# QC objects for the figures (local only, like all of data/)
qd <- file.path(ROOT, "data", "processed", "de_qc"); dir.create(qd, recursive = TRUE, showWarnings = FALSE)
saveRDS(qc_all, file.path(qd, paste0(setting, ".rds")))
writeLines(capture.output(sessionInfo()), file.path(out_root, "sessionInfo_de.txt"))


#Plot
fig_out <- file.path(out_root, "figures")
units <- names(qc_all); n_row <- if (length(units) > 4) 2 else 1
long <- function(f) do.call(rbind, lapply(units, function(u) { d <- f(qc_all[[u]], u); d$unit <- lab_of(u); d }))

# 1. Compare expression distributions before filtering and after filtering/TMM/voom.
dens <- long(function(q, u) {
  f <- function(L, stage) do.call(rbind, Map(function(d, g, j) data.frame(d, group = g, sample = j, stage = stage),
                                             L, q$samples$group, seq_along(L)))
  rbind(f(q$dens_before, "1. Raw (all genes)"), f(q$dens_after, "2. Filtered + TMM (voom input)")) })
p <- ggplot(dens, aes(x, y, group = interaction(sample, stage), colour = group)) +
  geom_line(linewidth = 0.3, alpha = 0.6) + geom_vline(xintercept = 1, linetype = 2, colour = "#666666") +
  facet_grid(stage ~ unit, scales = "free_y") + scale_colour_manual(values = COL_GROUP) +
  coord_cartesian(xlim = c(-5, 15)) +
  labs(x = "log2 CPM", y = "Density", colour = NULL, title = "Expression distributions before and after filtering",
       subtitle = "Dashed line = log-CPM 1. Check: the low-count spike on the left disappears and samples line up after TMM")
save_fig(p, fig_out, "01_logcpm_density.png", max(8, 2 * length(units) + 2), 6)

# 2. MDS: samples with similar expression profiles tend to be close together.
# Label samples involved in earlier cohort decisions (Young, donor 14, L_5017).
flag <- function(s) if ("subgroup" %in% names(s)) ifelse(s$subgroup == "Young", "young", NA) else
  if ("donor" %in% names(s)) ifelse(s$donor == "14", "donor 14", NA) else
    ifelse(s$sample_id == "L_5017_OL_RNA_S87", "L_5017", NA)
md <- long(function(q, u) data.frame(dim1 = q$mds$dim1, dim2 = q$mds$dim2, group = q$samples$group,
                                     label = flag(q$samples), axis = sprintf("Dim 1 %.0f%%, Dim 2 %.0f%%", 100 * q$mds_var[1], 100 * q$mds_var[2])))
md$facet <- factor(paste0(md$unit, "\n", md$axis), levels = unique(paste0(md$unit, "\n", md$axis)[order(md$unit)]))
p <- ggplot(md, aes(dim1, dim2, colour = group)) + geom_point(size = 1.8, alpha = 0.85) +
  geom_text_repel(aes(label = label), size = 2.6, colour = "#191919", na.rm = TRUE, min.segment.length = 0, max.overlaps = 30) +
  facet_wrap(~ facet, nrow = n_row, scales = "free") + scale_colour_manual(values = COL_GROUP) +
  labs(x = "MDS dimension 1", y = "MDS dimension 2", colour = NULL, title = "Sample similarity (MDS, top 500 genes)",
       subtitle = "Check: no sample far from all others. Labels: young controls (GSE159699), donor 14 (GSE278723), L_5017 (GSE203206)")
save_fig(p, fig_out, "02_mds.png", max(8, min(16, 3.2 * ceiling(length(units) / n_row) + 1)), 4 * n_row)

# 3. Voom trend: inspect how expression variability changes with average expression.
vm <- long(function(q, u) { i <- unique(round(seq(1, length(q$voom_xy$x), length.out = min(4000, length(q$voom_xy$x)))))
data.frame(x = q$voom_xy$x[i], y = q$voom_xy$y[i]) })
vl <- long(function(q, u) data.frame(x = q$voom_line$x, y = q$voom_line$y))
p <- ggplot(vm, aes(x, y)) + geom_point(size = 0.3, alpha = 0.25, colour = "#666666") +
  geom_line(data = vl, colour = "#dc3c3d", linewidth = 0.8) + facet_wrap(~ unit, nrow = n_row) +
  labs(x = "log2 (count size + 0.5)", y = "Sqrt (standard deviation)", title = "voom mean-variance trend",
       subtitle = "Check: a smooth curve falling from left to right before flattening; a dip at the far left means too many low-count genes kept")
save_fig(p, fig_out, "03_voom_trend.png", max(8, min(16, 3 * ceiling(length(units) / n_row) + 1)), 3.3 * n_row)

# 4. Volcano plots: show the direction, size and p-value of each gene's difference.
# 5. P-value histograms: inspect the overall distribution of unadjusted p-values.
res <- do.call(rbind, lapply(units, function(u) {
  acc <- UNITS$acc[UNITS$unit == u]
  d <- read.csv(file.path(out_root, acc, if (u == acc) "full_DE_results.csv" else paste0("full_DE_results_", u, ".csv")))
  d$unit <- lab_of(u); d }))
res$dir <- factor(ifelse(!(res$P.Value < DE$deg_p & abs(res$logFC) > DE$deg_lfc), "Not DEG",
                         ifelse(res$logFC > 0, "Up", "Down")), levels = names(COL_DIR))
cnt <- aggregate(cbind(up = dir == "Up", down = dir == "Down") ~ unit, res, sum)
p <- ggplot(res, aes(logFC, -log10(P.Value), colour = dir)) + geom_point(size = 0.4, alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1) * DE$deg_lfc, linetype = 2, colour = "#666666") +
  geom_hline(yintercept = -log10(DE$deg_p), linetype = 2, colour = "#666666") +
  geom_text(data = cnt, aes(x = Inf, y = Inf, label = paste0("up ", up, "\ndown ", down)),
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.3, size = 2.8, colour = "#191919") +
  facet_wrap(~ unit, nrow = n_row, scales = "free") + scale_colour_manual(values = COL_DIR) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = "log2 fold change (AD vs control)", y = "-log10 p-value", colour = NULL, title = paste("Volcano plots:", setting),
       subtitle = sprintf("DEG = p < %.2f and |log2FC| > %.2f (Shah's per-study screen)", DE$deg_p, DE$deg_lfc))
save_fig(p, fig_out, "04_volcano.png", max(8, min(16, 3.2 * ceiling(length(units) / n_row) + 1)), 3.8 * n_row)
p <- ggplot(res, aes(P.Value)) +
  geom_histogram(breaks = seq(0, 1, 0.025), fill = "#257de0", colour = "white", linewidth = 0.2) +
  facet_wrap(~ unit, nrow = n_row, scales = "free_y") +
  labs(x = "p-value", y = "Genes", title = "p-value histograms",
       subtitle = "Check: flat floor with a spike near 0. A hump in the middle or a rise near 1 means a mis-specified model")
save_fig(p, fig_out, "05_pvalue_histograms.png", max(8, min(16, 3 * ceiling(length(units) / n_row) + 1)), 3 * n_row)

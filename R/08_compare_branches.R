# 08_compare_branches.R
# How much does each preprocessing / DE decision change the results?
# Part A runs every branch that is not on disk yet (each branch changes ONE decision).
# Part B compares every branch with the primary run (results/de).

# 0. Setup
source("R/00_Setup.R")
DE <- CFG$de
RERUN <- FALSE      # TRUE = run every branch again, even if its folder already exists

PRIMARY <- "filter-shah_design-diagnosis"
SETTINGS <- c("filter-shah_design-diagnosis"                      = "Primary run",
              "filter-paper_text_design-diagnosis"                = "Filter: paper wording",
              "filter-filterByExpr_design-diagnosis"              = "Filter: edgeR filterByExpr",
              "filter-shah_design-covariates"                     = "Design: + age, sex, RIN, PMI",
              "filter-shah_design-diagnosis_GSE159699-older_only" = "GSE159699: older controls only",
              "filter-shah_design-diagnosis_GSE203206-all"        = "GSE203206: keep all 47 samples")
setting_dir <- function(s) if (s == PRIMARY) file.path(ROOT, "results", "de") else file.path(ROOT, "results", "de_branches", s)
if (!file.exists(file.path(setting_dir(PRIMARY), "de_summary.csv"))) stop("Run R/06_Preprocess&DE.R first.")


#Part A: run the branches that are missing
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(script, env) {
  cat("\n=====", script, paste(env, collapse = " "), "=====\n")
  st <- system2(rscript, shQuote(file.path(ROOT, "R", script)), env = env)
  if (st != 0) stop("Failed: ", script, " ", paste(env, collapse = " "))
}
need <- function(s) RERUN || !file.exists(file.path(setting_dir(s), "de_summary.csv"))

# Analysis branches: all five datasets
if (need("filter-paper_text_design-diagnosis"))   run("06_Preprocess&DE.R", "DE_FILTER=paper_text")   # Methods 2.2 wording
if (need("filter-filterByExpr_design-diagnosis")) run("06_Preprocess&DE.R", "DE_FILTER=filterByExpr") # edgeR default
if (need("filter-shah_design-covariates"))        run("06_Preprocess&DE.R", "DE_DESIGN=covariates")   # ~ group + covariates

# Sample-choice branches: reload one dataset with the other choice, then run DE on that dataset only
sample_branches <- c(GSE159699 = "older_only", GSE203206 = "all")
loaders <- c(GSE159699 = "03_load_GSE159699.R", GSE203206 = "04_load_GSE203206.R")
for (acc in names(sample_branches)) {
  s <- paste0(PRIMARY, "_", acc, "-", sample_branches[[acc]])
  if (!need(s)) next
  env <- paste0("CHOICE_", acc, "=", sample_branches[[acc]])
  run(loaders[[acc]], env)
  run("06_Preprocess&DE.R", c(env, paste0("DE_DATASETS=", acc)))
}


#Part B: compare every branch with the primary run
out <- file.path(ROOT, "results", "de_branches")
out_fig <- file.path(out, "figures")
COL_AGREE <- c("DEG in both" = "#257de0", "Primary only" = "#f47230", "Branch only" = "#00b894", "Neither" = "#d0d0d0")

read_de <- function(s, acc, unit) {
  f <- file.path(setting_dir(s), acc, if (unit == acc) "full_DE_results.csv" else paste0("full_DE_results_", unit, ".csv"))
  if (file.exists(f)) read.csv(f) else NULL
}
is_deg <- function(d) d$P.Value < DE$deg_p & abs(d$logFC) > DE$deg_lfc

# Table: DEG counts and agreement with the primary run, per branch and analysis unit
cmp <- do.call(rbind, lapply(names(SETTINGS), function(s) do.call(rbind, Map(function(acc, u) {
  b <- read_de(s, acc, u); if (is.null(b)) return(NULL)        # sample branches only hold their own dataset
  a <- read_de(PRIMARY, acc, u); g <- intersect(a$gene, b$gene)
  da <- a$gene[is_deg(a)]; db <- b$gene[is_deg(b)]
  data.frame(setting = s, label = SETTINGS[[s]], unit = u, genes_kept = nrow(b),
             up = sum(is_deg(b) & b$logFC > 0), down = sum(is_deg(b) & b$logFC < 0),
             rho = cor(a$logFC[match(g, a$gene)], b$logFC[match(g, b$gene)], method = "spearman"),
             jaccard = length(intersect(da, db)) / length(union(da, db)))
}, UNITS$acc, UNITS$unit))))
cmp[c("rho", "jaccard")] <- lapply(cmp[c("rho", "jaccard")], round, 4)
write.csv(cmp, file.path(out, "branch_comparison.csv"), row.names = FALSE)
print(cmp[, -1], row.names = FALSE)
cmp$unit <- lab_of(cmp$unit); cmp$label <- factor(cmp$label, levels = rev(SETTINGS))

# Figure 1: genes kept by each low-expression filter
gk <- cmp[cmp$setting %in% names(SETTINGS)[1:3], ]
gk$label <- factor(gk$label, levels = SETTINGS[1:3])
p <- ggplot(gk, aes(unit, genes_kept, fill = label)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c("#257de0", "#f47230", "#00b894")) + scale_y_continuous(labels = scales::comma) +
  labs(x = NULL, y = "Genes kept", fill = NULL, title = "Genes kept by each low-expression filter",
       subtitle = "The paper wording and filterByExpr keep more genes than the filter in Shah's code") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p, out_fig, "01_filter_genes_kept.png", 11, 5.5)

# Figure 2: DEG counts under every setting
long <- rbind(data.frame(cmp[, c("label", "unit")], dir = "Up", n = cmp$up),
              data.frame(cmp[, c("label", "unit")], dir = "Down", n = cmp$down))
long$dir <- factor(long$dir, levels = c("Up", "Down"))
p <- ggplot(long, aes(n, label, colour = dir)) +
  geom_vline(data = long[long$label == SETTINGS[[PRIMARY]], ], aes(xintercept = n, colour = dir),
             linetype = 3, linewidth = 0.4, show.legend = FALSE) +
  geom_point(size = 2.2) + facet_wrap(~ unit, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = COL_DIR[c("Up", "Down")]) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = 0.12)) +
  labs(x = "DEGs (p < 0.05, |log2FC| > 0.58)", y = NULL, colour = NULL, title = "How many DEGs each decision gives",
       subtitle = "Dotted lines = primary run. Sample-choice branches only change their own dataset")
save_fig(p, out_fig, "02_deg_counts_by_setting.png", 16, 7)

# Figure 3: agreement with the primary run (log2FC rank correlation and DEG-list overlap)
br <- cmp[cmp$setting != PRIMARY, ]
heat <- function(v, title, sub) ggplot(br, aes(unit, label, fill = .data[[v]])) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", .data[[v]]), colour = .data[[v]] < 0.75), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "#191919", `FALSE` = "#ffffff")) +
  scale_fill_gradient(low = "#cce3fd", high = "#0e3d7e", limits = c(min(0.3, min(br[[v]])), 1)) +
  labs(x = NULL, y = NULL, fill = NULL, title = title, subtitle = sub) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.position = "right")
p <- heat("rho", "Spearman correlation of log2FC with the primary run",
          "1 = same gene ranking. GSE159699 and GSE278723 have no covariates on GEO, so their covariate branch equals the primary run") /
  heat("jaccard", "DEG overlap with the primary run (Jaccard)", "1 = identical DEG list; blank = branch does not touch this dataset")
save_fig(p, out_fig, "03_agreement_with_primary.png", 11, 8)

# Figure 4: one page per branch, primary vs branch log2FC per gene, coloured by DEG agreement
for (s in names(SETTINGS)[-1]) {
  d <- do.call(rbind, Map(function(acc, u) {
    b <- read_de(s, acc, u); if (is.null(b)) return(NULL)
    a <- read_de(PRIMARY, acc, u); g <- intersect(a$gene, b$gene)
    x <- data.frame(unit = lab_of(u), primary = a$logFC[match(g, a$gene)], branch = b$logFC[match(g, b$gene)],
                    deg_a = is_deg(a)[match(g, a$gene)], deg_b = is_deg(b)[match(g, b$gene)])
    x$status <- ifelse(x$deg_a & x$deg_b, "DEG in both", ifelse(x$deg_a, "Primary only", ifelse(x$deg_b, "Branch only", "Neither")))
    x }, UNITS$acc, UNITS$unit))
  d$status <- factor(d$status, levels = names(COL_AGREE)); d <- d[order(d$status != "Neither"), ]
  n_units <- length(unique(d$unit))
  p <- ggplot(d, aes(primary, branch, colour = status)) + geom_abline(colour = "#9c9c9c") +
    geom_point(size = 0.4, alpha = 0.6) + facet_wrap(~ unit, nrow = if (n_units > 4) 2 else 1, scales = "free") +
    scale_colour_manual(values = COL_AGREE, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = "log2FC, primary run", y = "log2FC, branch", colour = NULL, title = paste("Primary run vs branch:", SETTINGS[[s]]),
         subtitle = "On the diagonal = the decision changes nothing. Orange/green = genes that leave or enter the DEG list")
  save_fig(p, out_fig, paste0("04_scatter_", sub("^filter-shah_design-diagnosis_", "", s), ".png"),
           if (n_units > 4) 14 else 4 * n_units + 1, if (n_units > 4) 6.5 else 4.2)
}
cat("Branch comparison written to results/de_branches/\n")

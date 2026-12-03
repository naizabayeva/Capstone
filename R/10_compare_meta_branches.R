# 10_compare_meta_branches.R -- how each decision changes the consensus genes.
source("R/00_Setup.R")
RERUN <- FALSE

#Part A: run the meta-analysis branches that are missing
# Each changes ONE decision; the primary run is R/09_meta_analysis.R (results/meta).
if (!file.exists(file.path(ROOT, "results", "meta", "meta_results.csv"))) stop("Run R/09_meta_analysis.R first.")
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(env, tag) {
  if (!RERUN && file.exists(file.path(ROOT, "results", "meta_branches", tag, "meta_results.csv"))) return(invisible())
  cat("\n===== 09_meta_analysis.R", env, "=====\n")
  st <- system2(rscript, shQuote(file.path(ROOT, "R", "09_meta_analysis.R")), env = env)
  if (st != 0) stop("Failed: 09_meta_analysis.R ", env)
}
for (s in c("none", "fdr", "lfc1", "lfc025"))                        # paper's sensitivity analyses
  run(paste0("META_SCREEN=", s), paste0("screen-", s, "_stouffer-shah_code"))
run("META_STOUFFER=paper", "screen-shah_stouffer-paper")              # sqrt(n) weights, all studies
de_br <- c("filter-paper_text_design-diagnosis", "filter-filterByExpr_design-diagnosis", "filter-shah_design-covariates",
           "filter-shah_design-diagnosis_GSE159699-older_only", "filter-shah_design-diagnosis_GSE203206-all")
for (d in de_br) {                                                     # DE branches (from 08) as input
  if (!dir.exists(file.path(ROOT, "results", "de_branches", d))) { cat("Skipping DE branch (run 08 first):", d, "\n"); next }
  run(paste0("META_DE=", d), paste0("screen-shah_stouffer-shah_code_de-", d))
}

#Part B: compare every branch with the primary run
SIG37 <- c("CHML","KANK2","PRELP","HSPB1","PIK3R5","AEBP1","GFAP","ITFG1","TCEA3","CCDC102A","ELOVL4",
           "KLF15","NAP1L5","NEUROD6","HPRT1","NRN1","MAS1","RPH3A","HSPB7","NUPR1","ADAM33","COL25A1",
           "RAB3C","SERPINI1","STAT4","SCG2","TMPRSS5","RGS4","PRX","RAB3B","NCALD","OPN3","CLDN9",
           "TRIM36","GAD2","MRGPRF","GAD1")
nice <- function(tag) {
  lab <- c("screen-none" = "Screen: none", "screen-fdr" = "Screen: FDR", "screen-lfc1" = "Screen: |log2FC| > 1",
           "screen-lfc025" = "Screen: |log2FC| > 0.25", "stouffer-paper" = "Stouffer: sqrt(n), all studies",
           "de-filter-paper_text_design-diagnosis" = "DE: filter paper wording", "de-filter-filterByExpr_design-diagnosis" = "DE: filterByExpr",
           "de-filter-shah_design-covariates" = "DE: + covariates", "de-filter-shah_design-diagnosis_GSE159699-older_only" = "DE: GSE159699 older controls",
           "de-filter-shah_design-diagnosis_GSE203206-all" = "DE: GSE203206 all 47")
  parts <- strsplit(tag, "_(?=screen-|stouffer-|de-)", perl = TRUE)[[1]]
  changed <- parts[!parts %in% c("screen-shah", "stouffer-shah_code")]
  if (!length(changed)) return("Primary")
  paste(ifelse(changed %in% names(lab), lab[changed], changed), collapse = " + ")
}
runs <- c(Primary = file.path(ROOT, "results", "meta"))
bd <- list.dirs(file.path(ROOT, "results", "meta_branches"), recursive = FALSE)
bd <- bd[basename(bd) != "figures"]
runs <- c(runs, setNames(bd, vapply(basename(bd), nice, "")))
res <- lapply(runs, function(d) read.csv(file.path(d, "meta_results.csv")))
prim_paper <- res$Primary$symbol[res$Primary$consensus_paper]

tab <- do.call(rbind, Map(function(r, nm) data.frame(branch = nm, genes_tested = nrow(r),
                                                     consensus_code = sum(r$consensus_code), consensus_paper = sum(r$consensus_paper),
                                                     shah37_code = sum(SIG37 %in% r$symbol[r$consensus_code]), shah37_paper = sum(SIG37 %in% r$symbol[r$consensus_paper]),
                                                     jaccard_paper_vs_primary = round(length(intersect(r$symbol[r$consensus_paper], prim_paper)) /
                                                                                        length(union(r$symbol[r$consensus_paper], prim_paper)), 3)), res, names(res)))
out <- file.path(ROOT, "results", "meta_branches"); dir.create(out, showWarnings = FALSE)
write.csv(tab, file.path(out, "meta_branch_comparison.csv"), row.names = FALSE)
print(tab, row.names = FALSE)

# Figure 1: how many consensus genes, and how many of Shah's 37, under each decision
lv <- rev(tab$branch)
long <- rbind(data.frame(branch = tab$branch, what = "Consensus genes (paper rule)", n = tab$consensus_paper),
              data.frame(branch = tab$branch, what = "of which in Shah's 37", n = tab$shah37_paper))
long$branch <- factor(long$branch, levels = lv)
p1 <- ggplot(long, aes(n, branch, fill = what)) + geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.75), hjust = -0.2, size = 2.8) +
  geom_vline(xintercept = 37, linetype = 2, colour = "#666666") +
  scale_fill_manual(values = c("#84b9f3", "#0e3d7e")) + scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Genes", y = NULL, fill = NULL, title = "Consensus genes under each decision",
       subtitle = "Paper rule: >= 4 studies, same direction, all 3 FDR <= 0.05, I2 < 40%, LOO p < 0.05. Dashed = 37")
# Figure 2: each of the 37 genes under each decision
st <- do.call(rbind, Map(function(r, nm) { i <- match(SIG37, r$symbol)
data.frame(branch = nm, gene = SIG37, status = ifelse(is.na(i), "Not tested (< 3 studies)",
                                                      ifelse(r$consensus_paper[i], "Paper rule", ifelse(r$consensus_code[i], "Code rule only", "Fails both")))) }, res, names(res)))
st$branch <- factor(st$branch, levels = tab$branch)
ord <- names(sort(tapply(st$status == "Paper rule", st$gene, sum)))
st$gene <- factor(st$gene, levels = ord)
st$status <- factor(st$status, levels = c("Paper rule", "Code rule only", "Fails both", "Not tested (< 3 studies)"))
p2 <- ggplot(st, aes(branch, gene, fill = status)) + geom_tile(colour = "white") +
  scale_fill_manual(values = c("Paper rule" = "#0e3d7e", "Code rule only" = "#84b9f3", "Fails both" = "#f9b2b2",
                               "Not tested (< 3 studies)" = "#e6e6e6"), drop = FALSE) +
  labs(x = NULL, y = NULL, fill = NULL, title = "Shah's 37 genes under each decision",
       subtitle = "Code rule: >= 3 studies, all 3 FDR <= 0.05, |log2FC| >= 0.3, LOO p < 0.05 (Shah's code)") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(), legend.position = "right")
save_fig(p1, file.path(out, "figures"), "01_consensus_counts_by_branch.png", 10, 6)
save_fig(p2, file.path(out, "figures"), "02_shah37_by_branch.png", 11, 10)

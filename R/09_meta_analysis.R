# 09_meta_analysis.R -- combine the per-study DE results into consensus genes.

source("R/00_Setup.R")
for (p in c("metafor")) if (!requireNamespace(p, quietly = TRUE))
  stop("Package ", p, " is missing. Install it once with: install.packages(\"", p, "\")")
M <- CFG$meta
M$screen   <- Sys.getenv("META_SCREEN", M$screen)
M$stouffer <- Sys.getenv("META_STOUFFER", M$stouffer)
de_setting <- Sys.getenv("META_DE", "")                       # "" = primary DE run
de_dir <- if (nzchar(de_setting)) file.path(ROOT, "results", "de_branches", de_setting) else file.path(ROOT, "results", "de")
tag <- paste0("screen-", M$screen, "_stouffer-", M$stouffer, if (nzchar(de_setting)) paste0("_de-", de_setting))
primary <- M$screen == "shah" && M$stouffer == "shah_code" && !nzchar(de_setting)
out <- if (primary) file.path(ROOT, "results", "meta") else file.path(ROOT, "results", "meta_branches", tag)
fig_out <- file.path(out, "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cat("Meta-analysis:", tag, "->", out, "\n")

SIG37 <- c("CHML","KANK2","PRELP","HSPB1","PIK3R5","AEBP1","GFAP","ITFG1","TCEA3","CCDC102A","ELOVL4",
           "KLF15","NAP1L5","NEUROD6","HPRT1","NRN1","MAS1","RPH3A","HSPB7","NUPR1","ADAM33","COL25A1",
           "RAB3C","SERPINI1","STAT4","SCG2","TMPRSS5","RGS4","PRX","RAB3B","NCALD","OPN3","CLDN9",
           "TRIM36","GAD2","MRGPRF","GAD1")                   # Shah Table / code (hard-coded there)

#1. Harmonise
ens_to_symbol <- function(ens) {
  ens <- sub("\\.\\d+$", "", ens)
  if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    m <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ens),
                                                keytype = "ENSEMBL", columns = "SYMBOL"))
    attr(m, "source") <- "org.Hs.eg.db"
  } else {
    a <- read.delim(file.path(ROOT, "data", "raw", "Human.GRCh38.p13.annot.tsv.gz"), quote = "")
    a <- a[a$EnsemblGeneID != "", ]
    m <- data.frame(ENSEMBL = a$EnsemblGeneID, SYMBOL = a$Symbol)
    m <- m[m$ENSEMBL %in% ens, ]; attr(m, "source") <- "NCBI annotation table"
  }
  m   # one row per Ensembl-symbol pair (an Ensembl ID can map to several symbols, as in Shah)
}
passes_screen <- function(d) switch(M$screen,
                                    shah   = d$P.Value < 0.05 & abs(d$logFC) > 0.58,       # Shah's significant_DEGs_unadjusted.csv
                                    none   = rep(TRUE, nrow(d)),                            # paper sensitivity 1
                                    fdr    = d$adj.P.Val < 0.05 & abs(d$logFC) > 0.58,      # paper sensitivity 2
                                    lfc1   = d$P.Value <= 0.05 & abs(d$logFC) > 1,          # paper sensitivity 3a
                                    lfc025 = d$P.Value <= 0.05 & abs(d$logFC) > 0.25,       # paper sensitivity 3b
                                    stop("Unknown screen: ", M$screen))

read_unit <- function(acc, unit) {
  f <- if (unit == acc) "full_DE_results.csv" else paste0("full_DE_results_", unit, ".csv")
  # sample-choice DE branches hold only their own dataset; the other datasets come from the primary run
  path <- file.path(de_dir, acc, f); if (!file.exists(path)) path <- file.path(ROOT, "results", "de", acc, f)
  d <- read.csv(path)
  if (all(grepl("^ENSG", d$gene))) {                      # GSE203206 has Ensembl IDs
    m <- ens_to_symbol(d$gene); map_source <<- attr(m, "source")
    d$ENSEMBL <- sub("\\.\\d+$", "", d$gene)
    d <- merge(d, m, by = "ENSEMBL", all.x = TRUE)        # left join, as Shah
    d$symbol <- d$SYMBOL
  } else d$symbol <- d$gene
  d$symbol <- toupper(d$symbol)
  d <- d[!is.na(d$symbol) & d$symbol != "" & passes_screen(d), ]
  if (!nrow(d)) { cat(unit, ": no genes pass the screen\n"); return(NULL) }
  # one row per symbol: lowest p, ties -> largest |logFC|
  d <- d[order(d$symbol, d$P.Value, -abs(d$logFC)), ]
  d <- d[!duplicated(d$symbol), ]
  data.frame(symbol = d$symbol, unit = unit, study = acc, logFC = d$logFC, SE = d$SE, P = d$P.Value)
}
map_source <- NA
harm <- do.call(rbind, Map(read_unit, UNITS$acc, UNITS$unit)); rownames(harm) <- NULL
write.csv(harm, file.path(out, "harmonised_inputs.csv"), row.names = FALSE)
cat("GSE203206 symbol mapping:", map_source, "\n")

#2. GSE278723: region heterogeneity and pooling
ivw <- function(y, se) { w <- 1 / se^2; b <- sum(w * y) / sum(w); s <- sqrt(1 / sum(w))
Q <- sum(w * (y - b)^2); list(b = b, se = s, Q = Q, df = length(y) - 1) }
reg <- harm[harm$study == "GSE278723", ]
het <- do.call(rbind, lapply(split(reg, reg$symbol), function(d) {
  if (nrow(d) < 2) return(NULL); f <- ivw(d$logFC, d$SE)
  data.frame(symbol = d$symbol[1], m_regions = nrow(d), beta = f$b, se = f$se, Q = f$Q, Q_df = f$df,
             Q_p = pchisq(f$Q, f$df, lower.tail = FALSE), I2 = if (f$Q > 0) max(0, (f$Q - f$df) / f$Q) * 100 else 0)
}))
het$Q_FDR <- p.adjust(het$Q_p, "BH")
write.csv(het, file.path(out, "GSE278723_region_heterogeneity.csv"), row.names = FALSE)
pooled <- do.call(rbind, lapply(split(reg, reg$symbol), function(d) { f <- ivw(d$logFC, d$SE)
data.frame(symbol = d$symbol[1], unit = "pooled", study = "GSE278723", logFC = f$b, SE = f$se,
           P = 2 * pnorm(abs(f$b / f$se), lower.tail = FALSE)) }))
study <- rbind(harm[harm$study != "GSE278723", ], pooled)      # one row per gene per study
study_n <- c(GSE67333 = 8, GSE95587 = 117, GSE159699 = 30, GSE203206 = 46, GSE278723 = 28)  # samples / donors
write.csv(study, file.path(out, "study_level_inputs.csv"), row.names = FALSE)
by_gene <- split(study, study$symbol)

#3a. Direction-aware Stouffer
# shah_code: majority direction only, studies in the minority dropped, equal weights (Shah's code)
# paper:     every study with its sign, weights sqrt(n) (as the paper's Methods describe)
stouffer <- do.call(rbind, lapply(by_gene, function(d) {
  s <- sign(d$logFC); z <- qnorm(pmin(pmax(d$P, .Machine$double.eps), 1) / 2, lower.tail = FALSE)
  if (M$stouffer == "shah_code") {
    maj <- if (sum(s == 1) >= sum(s == -1)) 1 else -1
    keep <- s == maj; w <- rep(1, sum(keep))
  } else { keep <- s != 0; w <- sqrt(study_n[d$study[keep]]) }
  Z <- sum(w * s[keep] * z[keep]) / sqrt(sum(w^2))
  data.frame(symbol = d$symbol[1], K = nrow(d), K_used = sum(keep), Z = Z, P = 2 * pnorm(abs(Z), lower.tail = FALSE))
}))
stouffer$FDR <- p.adjust(stouffer$P, "BH")

#3b. DerSimonian-Laird random effects (genes in >= 3 studies)
# Closed-form DL, checked against metafor::rma(method = "DL") below.
dl <- function(y, v) {
  w <- 1 / v; k <- length(y); b0 <- sum(w * y) / sum(w); Q <- sum(w * (y - b0)^2)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  ws <- 1 / (v + tau2); b <- sum(ws * y) / sum(ws); se <- sqrt(1 / sum(ws))
  c(est = b, se = se, z = b / se, p = 2 * pnorm(abs(b / se), lower.tail = FALSE), tau2 = tau2,
    I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0)
}
re_genes <- by_gene[vapply(by_gene, nrow, 1L) >= M$min_studies]
re <- do.call(rbind, lapply(re_genes, function(d) { r <- dl(d$logFC, d$SE^2)
data.frame(symbol = d$symbol[1], k = nrow(d), logFC = r[["est"]], se = r[["se"]], z = r[["z"]], p = r[["p"]],
           tau2 = r[["tau2"]], I2 = r[["I2"]], same_direction = length(unique(sign(d$logFC))) == 1) }))
re$FDR <- p.adjust(re$p, "BH")
chk <- head(re_genes, 25)                                     # agreement with metafor
dev <- max(vapply(chk, function(d) { f <- metafor::rma.uni(yi = d$logFC, vi = d$SE^2, method = "DL")
abs(as.numeric(f$b) - dl(d$logFC, d$SE^2)[["est"]]) + abs(f$I2 - dl(d$logFC, d$SE^2)[["I2"]]) }, 0))
stopifnot(dev < 1e-8)

#4. Leave-one-study-out
loo <- do.call(rbind, lapply(re_genes, function(d) {
  p <- vapply(seq_len(nrow(d)), function(i) dl(d$logFC[-i], d$SE[-i]^2)[["p"]], 0)
  data.frame(symbol = d$symbol[1], max_loo_p = max(p), worst_omitted = d$study[which.max(p)]) }))

#3c. MetaVolcano combining method (Fisher p + mean fold change)
mv_genes <- by_gene[vapply(by_gene, nrow, 1L) >= M$min_studies]
mv <- do.call(rbind, lapply(mv_genes, function(d) {
  p <- d$P[is.finite(d$P) & d$P > 0 & d$P <= 1]
  data.frame(symbol = d$symbol[1], k_valid = nrow(d), metafc = mean(d$logFC),
             metap = pchisq(-2 * sum(log(p)), df = 2 * length(p), lower.tail = FALSE)) }))
mv$FDR <- p.adjust(mv$metap, "BH")

#5. Consensus calls
res <- merge(re, loo, by = "symbol")
res <- merge(res, setNames(stouffer[, c("symbol", "Z", "K_used", "FDR")], c("symbol", "stouffer_Z", "stouffer_K_used", "stouffer_FDR")), by = "symbol")
res <- merge(res, setNames(mv[, c("symbol", "metafc", "FDR")], c("symbol", "mv_fc", "mv_FDR")), by = "symbol")
res$all_three_sig <- res$FDR <= 0.05 & res$stouffer_FDR <= 0.05 & res$mv_FDR <= 0.05
# Rule in Shah's code (logfc_threshold_sensitivity README): >= 3 studies, RE FDR and |logFC| >= 0.3,
# Stouffer FDR, MetaVolcano FDR, max LOO p < 0.05. I2 is reported, not used.
res$consensus_code  <- res$k >= 3 & res$all_three_sig & abs(res$logFC) >= 0.3 & res$max_loo_p < 0.05
# Rule in Shah's paper (Methods 2.3): >= 4 datasets, consistent direction, all three FDR <= 0.05,
# I2 < 40%, max LOO p < 0.05.
res$consensus_paper <- res$k >= 4 & res$same_direction & res$all_three_sig & res$I2 < 40 & res$max_loo_p < 0.05
res$in_shah_37 <- res$symbol %in% SIG37
res <- res[order(res$p), ]
num <- vapply(res, is.numeric, TRUE); res[num] <- lapply(res[num], signif, 8)
write.csv(res, file.path(out, "meta_results.csv"), row.names = FALSE)
write.csv(stouffer, file.path(out, "stouffer_all_genes.csv"), row.names = FALSE)

summ <- data.frame(
  item = c("genes entering (after screen)", "genes in >= 3 studies", "genes in >= 4 studies",
           "consensus, code rule", "consensus, paper rule", "Shah 37 found in code-rule set",
           "Shah 37 found in paper-rule set", "paper-rule genes not in Shah 37", "Shah 37 not tested (< 3 studies)"),
  value = c(length(by_gene), nrow(re), sum(re$k >= 4), sum(res$consensus_code), sum(res$consensus_paper),
            sum(SIG37 %in% res$symbol[res$consensus_code]), sum(SIG37 %in% res$symbol[res$consensus_paper]),
            sum(res$consensus_paper & !res$in_shah_37), sum(!SIG37 %in% res$symbol)))
write.csv(summ, file.path(out, "consensus_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
cat("Paper-rule genes not in Shah 37:", paste(res$symbol[res$consensus_paper & !res$in_shah_37], collapse = ", "), "\n")
cat("Shah 37 missing from paper rule:", paste(setdiff(SIG37, res$symbol[res$consensus_paper]), collapse = ", "), "\n")

#Plots
# 1. How many studies each gene reaches after the screen
kk <- as.data.frame(table(k = vapply(by_gene, nrow, 1L)))
p1 <- ggplot(kk, aes(k, Freq)) + geom_col(fill = "#257de0", width = 0.7) +
  geom_text(aes(label = Freq), vjust = -0.4, size = 3) +
  labs(x = "Studies in which the gene passes the screen", y = "Genes", title = "Genes per number of studies",
       subtitle = sprintf("Screen: %s. Random effects and MetaVolcano use genes in >= %d studies", M$screen, M$min_studies))
# 2. GSE278723 region heterogeneity
p2 <- ggplot(het, aes(I2)) + geom_histogram(binwidth = 5, boundary = 0, fill = "#257de0", colour = "white") +
  geom_vline(xintercept = 40, linetype = 2, colour = "#666666") +
  labs(x = "I2 across the 5 GSE278723 regions (%)", y = "Genes", title = "Do the GSE278723 regions agree?",
       subtitle = sprintf("Median I2 = %.0f%%; %.1f%% of genes below 40%% (paper: median 0%%, 99.2%%)",
                          median(het$I2), 100 * mean(het$I2 < 40)))
save_fig(p1 + p2, fig_out, "01_inputs_and_region_heterogeneity.png", 11, 4.5)

# 3. The three meta-analyses side by side, consensus genes highlighted
vol <- rbind(data.frame(method = "Random effects (DL)", symbol = re$symbol, x = re$logFC, y = -log10(re$FDR)),
             data.frame(method = "Stouffer Z", symbol = stouffer$symbol, x = stouffer$Z, y = -log10(stouffer$FDR)),
             data.frame(method = "MetaVolcano (Fisher)", symbol = mv$symbol, x = mv$metafc, y = -log10(mv$FDR)))
vol$y <- pmin(vol$y, 40)
vol$class <- ifelse(vol$symbol %in% res$symbol[res$consensus_paper], "Consensus (paper rule)",
                    ifelse(vol$symbol %in% res$symbol[res$consensus_code], "Consensus (code rule only)", "Other genes"))
vol$class <- factor(vol$class, levels = c("Other genes", "Consensus (code rule only)", "Consensus (paper rule)"))
vol <- vol[order(vol$class), ]
vol$method <- factor(vol$method, levels = c("Random effects (DL)", "Stouffer Z", "MetaVolcano (Fisher)"))
p <- ggplot(vol, aes(x, y, colour = class)) + geom_point(size = 0.9, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "#666666") +
  facet_wrap(~ method, scales = "free_x") +
  scale_colour_manual(values = c("Other genes" = "#c4c4c4", "Consensus (code rule only)" = "#84b9f3",
                                 "Consensus (paper rule)" = "#0e3d7e")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  labs(x = "Effect (pooled log2FC, signed Z, or mean log2FC)", y = "-log10 FDR (capped at 40)", colour = NULL,
       title = "Three meta-analyses", subtitle = "Dashed line = FDR 0.05. Inputs are pre-screened (p < 0.05 in each study), so almost every gene passes Stouffer")
save_fig(p, fig_out, "02_three_meta_analyses.png", 14, 5)

# 4. Shah's 37 genes: per-study log2FC (study level) and which consensus criteria each passes
g37 <- intersect(SIG37, names(by_gene))
hm <- do.call(rbind, lapply(by_gene[g37], function(d) d[, c("symbol", "study", "logFC")]))
ord <- res$symbol[match(g37, res$symbol)][order(res$logFC[match(g37, res$symbol)])]
hm$symbol <- factor(hm$symbol, levels = ord); hm$study <- factor(hm$study, levels = names(study_n))
lim <- max(abs(hm$logFC))
ph <- ggplot(hm, aes(study, symbol, fill = logFC)) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#2370cd", mid = "#efefef", high = "#dc3c3d", limits = c(-lim, lim)) +
  labs(x = NULL, y = NULL, fill = "log2FC", title = "Shah's 37 genes across studies",
       subtitle = "Blank = gene did not pass the screen in that study") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.position = "right")
cr <- res[match(g37, res$symbol), ]
crit <- data.frame(symbol = rep(cr$symbol, 6),
                   criterion = rep(c(">= 4 studies", "Same direction", "All 3 FDR <= 0.05", "I2 < 40%", "LOO p < 0.05", "Paper rule"), each = nrow(cr)),
                   pass = c(cr$k >= 4, cr$same_direction, cr$all_three_sig, cr$I2 < 40, cr$max_loo_p < 0.05, cr$consensus_paper))
crit$symbol <- factor(crit$symbol, levels = ord)
crit$criterion <- factor(crit$criterion, levels = unique(crit$criterion))
pc <- ggplot(crit, aes(criterion, symbol, fill = pass)) + geom_tile(colour = "white") +
  scale_fill_manual(values = c(`TRUE` = "#0e3d7e", `FALSE` = "#f9b2b2"), labels = c(`TRUE` = "passes", `FALSE` = "fails")) +
  labs(x = NULL, y = NULL, fill = NULL, title = "Paper's consensus criteria",
       subtitle = sprintf("%d of %d genes pass all", sum(cr$consensus_paper), nrow(cr))) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), axis.text.y = element_blank(),
        panel.grid = element_blank(), legend.position = "right")
save_fig(ph + pc + plot_layout(widths = c(1.2, 1.4)), fig_out, "03_shah37_by_study_and_criteria.png", 11, 9)

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_meta.txt"))

# 11_prepare_validation.R -- GSE125583 (fusiform gyrus) prepared for the Python validation scripts.
# Follows the validation set-up described by Shah et al.:
#   samples : the 200 whose GEO description is "repeated in GSE95587: NA" (the other 89 are
#             GSE95587 discovery samples sequenced again, so they are left out) -> 158 AD / 42 control
#   values  : NCBI counts, Shah's DE filter (log2-CPM, prior 1, > 1 in >= 42 samples), TMM,
#             log2-CPM (prior 1).
source("R/00_Setup.R")
suppressPackageStartupMessages(library(edgeR))
acc <- "GSE125583"
V <- CFG$validation
out <- file.path(ROOT, "results", "validation"); fig <- file.path(out, "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(file.path(ROOT, "results", "meta", "meta_results.csv"))) stop("Run R/09_meta_analysis.R first.")

#1. Samples
x  <- read_ncbi_counts(acc)
pd <- read_series_matrix(need_file(file.path(raw_dir(acc), "GSE125583_series_matrix.txt.gz")))
pd <- pd[pd$description == "repeated in GSE95587: NA", ]          # drop the 89 samples repeated in GSE95587
dx <- pd[["diagnosis:ch1"]]
stopifnot(all(dx %in% c("Alzheimer's disease", "control")))
samples <- data.frame(sample_id = pd$geo_accession,
                      group = factor(ifelse(dx == "control", "Control", "AD"), levels = c("Control", "AD")),
                      age = suppressWarnings(as.numeric(pd[["age:ch1"]])), sex = pd[["Sex:ch1"]],
                      braak = pd[["braak.score:ch1"]], case_id = pd[["case id:ch1"]])
samples$label <- as.integer(samples$group == "AD")                 # 1 = AD, as in Shah's Python
counts <- x$counts[, samples$sample_id]
chk <- check_vs_shah(acc, samples$group)

#2. Filter + TMM + log2-CPM
d  <- DGEList(counts)
kf <- rowSums(cpm(d, log = TRUE, prior.count = 1) > 1) >= V$filter_min_n
d  <- calcNormFactors(d[kf, , keep.lib.sizes = FALSE])
lc <- cpm(d, log = TRUE, prior.count = 1)
genes <- x$genes[match(rownames(lc), x$genes$gene_id), ]
# Symbol rows: Shah sums counts per symbol before this step; after the filter no symbol is
# duplicated among kept genes with a symbol, so we keep GeneID rows and attach symbols.
has_sym <- !is.na(genes$symbol) & genes$symbol != ""
stopifnot(!any(duplicated(genes$symbol[has_sym])))
lc <- lc[has_sym, ]; rownames(lc) <- genes$symbol[has_sym]

#3. Signatures
meta <- read.csv(file.path(ROOT, "results", "meta", "meta_results.csv"))
SIG37 <- c("CHML","KANK2","PRELP","HSPB1","PIK3R5","AEBP1","GFAP","ITFG1","TCEA3","CCDC102A","ELOVL4",
           "KLF15","NAP1L5","NEUROD6","HPRT1","NRN1","MAS1","RPH3A","HSPB7","NUPR1","ADAM33","COL25A1",
           "RAB3C","SERPINI1","STAT4","SCG2","TMPRSS5","RGS4","PRX","RAB3B","NCALD","OPN3","CLDN9",
           "TRIM36","GAD2","MRGPRF","GAD1")                        # same list as 09_meta_analysis.R
sig <- rbind(data.frame(signature = "shah37", symbol = SIG37),
             data.frame(signature = "ours_paper", symbol = meta$symbol[meta$consensus_paper]),
             data.frame(signature = "ours_code",  symbol = meta$symbol[meta$consensus_code]))
sig$meta_logFC <- meta$logFC[match(sig$symbol, meta$symbol)]
sig$direction  <- ifelse(sig$meta_logFC > 0, "up", "down")
sig$in_GSE125583 <- sig$symbol %in% rownames(lc)
write.csv(sig, file.path(out, "signatures.csv"), row.names = FALSE)

#4. Save
pdir <- proc_dir(acc)
z <- gzfile(file.path(pdir, "GSE125583_validation_logcpm.csv.gz"), "w")
write.csv(data.frame(symbol = rownames(lc), signif(lc, 8), check.names = FALSE), z, row.names = FALSE); close(z)
write.csv(samples, file.path(pdir, "GSE125583_validation_samples.csv"), row.names = FALSE)

s37 <- sig[sig$signature == "shah37", ]
lines <- c(paste("GSE125583 validation input --", format(Sys.Date())),
           paste0("Samples: ", nrow(samples), " (AD ", chk$ad_ours, " / control ", chk$control_ours,
                  "); Shah: ", chk$ad_shah, " / ", chk$control_shah, " -> match: ", chk$match),
           paste("Genes after filter (with symbol):", nrow(lc), "of", nrow(counts)),
           paste("Shah 37 measured:", sum(s37$in_GSE125583), "-- missing:",
                 paste(s37$symbol[!s37$in_GSE125583], collapse = ", ")),
           paste("Our paper-rule signature measured:", sum(sig$in_GSE125583[sig$signature == "ours_paper"]),
                 "of", sum(sig$signature == "ours_paper")))
writeLines(lines, file.path(out, "prep_summary.txt")); cat(lines, sep = "\n")

#5. Figure: is the validation input sound?
s <- samples; s$lib_m <- colSums(counts) / 1e6
p1 <- jitter_by_group(s, "lib_m", "Library size (million reads)") + labs(title = "A. Sequencing depth")
sx <- sex_check(counts, x$genes, samples)
p2 <- ggplot(sx, aes(recorded, y_score, colour = from_expression)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "#9c9c9c") +
  geom_jitter(aes(shape = mismatch), width = 0.2, height = 0, size = 1.6, alpha = 0.8) +
  scale_colour_manual(values = COL_SEX) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), labels = c("agrees", "disagrees"), drop = FALSE) +
  labs(x = "Recorded sex", y = "Y-gene score", colour = "From expression", shape = NULL,
       title = "B. Sex check", subtitle = paste(sum(sx$mismatch), "of", nrow(sx), "disagree"))
gm <- intersect(s37$symbol, rownames(lc))
long <- data.frame(gene = rep(gm, each = ncol(lc)), group = rep(samples$group, length(gm)),
                   value = as.vector(t(lc[gm, ])))
long$z <- ave(long$value, long$gene, FUN = function(v) (v - mean(v)) / sd(v))
dirn <- s37$direction[match(gm, s37$symbol)]
long$gene <- factor(long$gene, levels = gm[order(dirn, gm)])
long$dir  <- factor(paste("Meta-analysis:", s37$direction[match(long$gene, s37$symbol)]))
p3 <- ggplot(long, aes(gene, z, fill = group)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.25, position = position_dodge(0.8), width = 0.7) +
  facet_grid(~ dir, scales = "free_x", space = "free_x") + scale_fill_manual(values = COL_GROUP) +
  labs(x = NULL, y = "z-score (log2 CPM)", fill = NULL,
       title = "C. Signature genes in GSE125583 (before any model)",
       subtitle = "Each gene should shift in the same direction as in the meta-analysis") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
p <- (p1 | p2) / p3 + plot_layout(heights = c(1, 1.3)) +
  plot_annotation(title = "GSE125583 validation input",
                  subtitle = paste0(nrow(samples), " samples (", chk$ad_ours, " AD, ", chk$control_ours,
                                    " control); ", length(gm), " of 37 signature genes measured"))
save_fig(p, fig, "01_prep_qc.png", 13, 9)

#6. Discovery data for the external-validation branch
# Signature genes in each discovery dataset, normalised exactly as for DE (Shah's filter, TMM,
# log2-CPM prior 1), so Python can train on discovery data and test on GSE125583 untouched.
sig_genes <- unique(sig$symbol)
disc <- lapply(c("GSE67333", "GSE95587", "GSE159699", "GSE203206", "GSE278723"), function(a) {
  o <- readRDS(loaded_file(a)); s <- o$samples
  sym <- o$genes$symbol
  if (all(is.na(sym))) {                                     # GSE203206: Ensembl IDs -> NCBI symbols
    an <- read.delim(file.path(ROOT, "data", "raw", "Human.GRCh38.p13.annot.tsv.gz"), quote = "")
    an <- an[an$EnsemblGeneID != "", ]
    sym <- an$Symbol[match(sub("\\.\\d+$", "", o$genes$gene_id), an$EnsemblGeneID)]
  }
  dg <- DGEList(o$counts)
  k  <- rowSums(cpm(dg, log = TRUE, prior.count = 1) > 1) >= min(table(s$group))
  dg <- calcNormFactors(dg[k, , keep.lib.sizes = FALSE])
  m  <- cpm(dg, log = TRUE, prior.count = 1); sy <- sym[k]
  ok <- !is.na(sy) & sy %in% sig_genes & !duplicated(sy)
  m  <- m[ok, , drop = FALSE]; rownames(m) <- sy[ok]
  out_df <- data.frame(study = a, sample_id = s$sample_id,
                       donor = if ("donor" %in% names(s)) paste0(a, "_", s$donor) else s$sample_id,
                       region = if ("region" %in% names(s)) s$region else CFG[[a]]$region,
                       label = as.integer(s$group == "AD"))
  cbind(out_df, t(m)[, intersect(sig_genes, rownames(m)), drop = FALSE])
})
allg <- unique(unlist(lapply(disc, function(d) names(d)[-(1:5)])))
disc <- do.call(rbind, lapply(disc, function(d) { d[setdiff(allg, names(d))] <- NA; d[c(names(d)[1:5], allg)] }))
write.csv(disc, file.path(pdir, "..", "validation_discovery_signature.csv"), row.names = FALSE)
cov37 <- sapply(split(disc, disc$study), function(d) sum(colSums(!is.na(d[intersect(SIG37, names(d))])) > 0))
cat("Discovery export: Shah-37 genes measured per study:", paste(names(cov37), cov37, sep = "=", collapse = ", "), "\n")

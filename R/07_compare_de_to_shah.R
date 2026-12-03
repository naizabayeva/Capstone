# 07_compare_de_to_shah.R
# Compare our DEG counts with the counts Shah et al. report in Table 1.

# 0. Setup
source("R/00_Setup.R")
f_sum <- file.path(ROOT, "results", "de", "de_summary.csv")
if (!file.exists(f_sum)) stop("Run R/06_Preprocess&DE.R first (", f_sum, " is missing).")


# 1. Shah's Table 1: DEGs up / down (p < 0.05 and |log2FC| > 0.58), typed from the paper
table1 <- data.frame(unit    = c("GSE67333","GSE95587","GSE159699","GSE203206","CA1","CA2","CA3","CA4","NX"),
                     t1_up   = c(326, 459, 869, 753, 2259, 1954, 2044, 1594, 2163),
                     t1_down = c(261, 746, 316, 941, 1857, 2023, 1815, 1286, 1881))


# 2. Put our counts next to Shah's
ours <- read.csv(f_sum)
cmp <- merge(ours[, c("dataset", "unit", "ad", "control", "genes_kept", "deg_up", "deg_down")],
             table1, by = "unit", sort = FALSE)
cmp <- cmp[match(table1$unit, cmp$unit), ]                    # keep Table 1 order
cmp$diff_up   <- cmp$deg_up - cmp$t1_up
cmp$diff_down <- cmp$deg_down - cmp$t1_down
cmp$exact_match <- cmp$diff_up == 0 & cmp$diff_down == 0
write.csv(cmp, file.path(ROOT, "results", "de", "comparison_with_table1.csv"), row.names = FALSE)
print(cmp[, c("unit", "ad", "control", "deg_up", "t1_up", "deg_down", "t1_down", "exact_match")], row.names = FALSE)
cat(sum(cmp$exact_match), "of", nrow(cmp), "datasets/regions match Table 1 exactly\n")
# Expected with GEO labels for GSE278723: 5 of 9 (CA2, CA3, CA4, NX differ because GEO lists
# donor 14 as a control while the paper counts that donor as AD; donor 14 has no CA1 sample).


# 3. Figure: our counts vs Table 1 (on the dashed line = exact match)
long <- rbind(data.frame(unit = cmp$unit, dir = "Up",   shah = cmp$t1_up,   ours = cmp$deg_up,   exact = cmp$diff_up == 0),
              data.frame(unit = cmp$unit, dir = "Down", shah = cmp$t1_down, ours = cmp$deg_down, exact = cmp$diff_down == 0))
long$label <- lab_of(long$unit)
long$dir <- factor(long$dir, levels = c("Up", "Down"))
p <- ggplot(long, aes(shah, ours, colour = dir)) +
  geom_abline(linetype = 2, colour = "#9c9c9c") +
  geom_point(aes(shape = exact), size = 2.6) +
  geom_text_repel(data = long[!long$exact, ], aes(label = label), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = COL_DIR[c("Up", "Down")]) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "exact match", `FALSE` = "differs")) +
  scale_x_continuous(labels = scales::comma) + scale_y_continuous(labels = scales::comma) +
  labs(x = "DEGs in Shah et al. Table 1", y = "DEGs in this replication", colour = NULL, shape = NULL,
       title = "DEG counts: this replication vs Shah et al. Table 1",
       subtitle = sprintf("%d of %d datasets/regions match exactly; labelled points differ", sum(cmp$exact_match), nrow(cmp)))
save_fig(p, file.path(ROOT, "results", "de", "figures"), "06_ours_vs_table1.png", 6.5, 5.5)

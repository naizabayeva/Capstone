"""13_signature_tests.py

Test whether the gene signature performs better than simpler alternatives.

Branch 1: Random gene sets
Compare the signature against 1000 random gene sets of the same size.
Test both randomly selected genes and genes with similar average expression
levels, since highly expressed genes tend to be measured with less noise.

Branch 2: Cell-type composition
Compare the signature against expression scores for six brain cell types.
AD tissue loses neurons and shows changes in glial cells, so the signature
may partly reflect differences in cell composition.

Branch 3: Score without model training
Calculate a simple score using the expression direction of each gene
from the meta-analysis. No classification model is trained on GSE125583.
Also calculate the AUC of each gene individually.
"""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import roc_auc_score

from common import (COL, OUT, SIGNATURE, donor_bootstrap, grouped_cv, load_expression, load_gse, plt,
                    save_fig, signature_table, write_csv)

# Load the data and calculate the signature's original AUC for comparison
N_RANDOM = 1000
X, y, groups = load_gse()
expr = load_expression().loc[X.index]
sig = signature_table().set_index("symbol")
k = X.shape[1]
auc_obs = roc_auc_score(y, grouped_cv(X, y, groups)["proba"])
print(f"Observed 5-fold AUC ({SIGNATURE}, {k} genes): {auc_obs:.3f}")

# Branch 1: Compare the signature with random gene sets

# Exclude signature genes from the pool of possible random genes
pool = expr.columns.difference(X.columns)

# Divide genes into 10 groups based on their average expression levels
mean_expr = expr[pool].mean()
dec = pd.qcut(mean_expr, 10, labels=False)
sig_dec = pd.qcut(expr.mean(), 10, labels=False)[X.columns]

def one_null(i, matched):
    # Some random gene sets reach the iteration limit
    # Keep Shah's original model settings for a consistent comparison
    import warnings; warnings.filterwarnings("ignore")
    rng = np.random.default_rng(1000 + i)

    if matched:   # Select the same number of genes from each expression group as in the signature
        genes = np.concatenate([rng.choice(dec.index[dec == d], size=n, replace=False)
                                for d, n in sig_dec.value_counts().items()])
    else:
        # Select random genes without matching expression levels
        genes = rng.choice(pool, size=k, replace=False)

    # Evaluate the random gene set using the same model and cross-validation
    return roc_auc_score(y, grouped_cv(expr[genes], y, groups)["proba"])

# Run 1000 tests for each random gene selection method
# Use parallel processing to reduce computation time
null = pd.DataFrame({m: Parallel(n_jobs=-1)(delayed(one_null)(i, m == "expression_matched") for i in range(N_RANDOM))
                     for m in ["any_gene", "expression_matched"]})
write_csv(null, "null_random_signatures.csv", index=False)

# Summarize the distribution of random AUC values
# The empirical p-value measures how often random sets perform as well
# as or better than the signature, with a correction for finite simulations
null_sum = pd.DataFrame([{"null": m, "n": N_RANDOM, "median_auc": null[m].median(),
                          "p95_auc": null[m].quantile(0.95), "observed_auc": auc_obs,
                          "empirical_p": (1 + (null[m] >= auc_obs).sum()) / (N_RANDOM + 1)} for m in null])
write_csv(null_sum, "null_summary.csv", index=False)
print(null_sum.round(3).to_string(index=False))

# Branch 2: Compare the signature with cell-type expression scores

# Marker genes associated with six major brain cell types
# OPCs are oligodendrocyte precursor cells
MARKERS = {"Neurons": ["SNAP25", "SYT1", "RBFOX3", "STMN2", "SYN1", "GABRA1", "VSNL1"],
           "Astrocytes": ["AQP4", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1", "SOX9"],
           "Microglia": ["CX3CR1", "P2RY12", "CSF1R", "C1QA", "C1QB", "TMEM119", "AIF1"],
           "Oligodendrocytes": ["MBP", "MOG", "PLP1", "MOBP", "MAG", "CLDN11"],
           "OPCs": ["PDGFRA", "VCAN", "CSPG4", "OLIG2"],
           "Endothelial": ["CLDN5", "FLT1", "VWF", "PECAM1", "ABCB1"]}

# Standardize each gene's expression across all samples
z = (expr - expr.mean()) / expr.std()

# Keep available marker genes and exclude genes already in the signature
used = {c: [g for g in m if g in expr.columns and g not in X.columns] for c, m in MARKERS.items()}

# Calculate each cell-type score as the average standardized expression
# of its marker genes. These scores are not direct cell proportion estimates.
cells = pd.DataFrame({c: z[g].mean(axis=1) for c, g in used.items()})

# Compare three models:
# Signature genes only, cell-type scores only, and both combined
cell_rows = []
for name, data in [("Signature only", X), ("Cell-type scores only", cells),
                   ("Signature + cell-type scores", pd.concat([X, cells], axis=1))]:
    r = grouped_cv(data, y, groups)
    ci = donor_bootstrap(y, r["pred"], r["proba"], groups, fun=lambda a, b, c: {"AUC": roc_auc_score(a, c)})["AUC"]
    cell_rows.append({"model": name, "n_features": data.shape[1], "auc": roc_auc_score(y, r["proba"]),
                      "ci_low": ci[0], "ci_high": ci[1]})

# Save model performance and the marker genes used for each cell type
cell_tab = pd.DataFrame(cell_rows)
write_csv(cell_tab, "cell_composition_baseline.csv", index=False)
write_csv(pd.DataFrame([{"cell_type": c, "markers_used": ";".join(g)} for c, g in used.items()]),
          "cell_markers_used.csv", index=False)
print(cell_tab.round(3).to_string(index=False))

# Calculate the Pearson correlation between each signature gene
# and each cell-type score
corr = pd.DataFrame({c: X.apply(lambda g: np.corrcoef(g, cells[c])[0, 1]) for c in cells})
write_csv(corr.rename_axis("gene"), "signature_vs_cell_scores_correlation.csv")

# Branch 3: Evaluate the signature without training a classifier

# Standardize the signature genes across all validation samples
zx = (X - X.mean()) / X.std()

# Separate upregulated and downregulated genes using the meta-analysis results
up, down = [g for g in X.columns if sig.direction[g] == "up"], [g for g in X.columns if sig.direction[g] == "down"]

# Calculate a score for each sample:
# Average expression of upregulated genes minus that of downregulated genes
score = zx[up].mean(axis=1) - zx[down].mean(axis=1)

# Calculate the score's AUC and its 95% bootstrap confidence interval
auc_score = roc_auc_score(y, score)
ci = donor_bootstrap(y, y, score.to_numpy(), groups, fun=lambda a, b, c: {"AUC": roc_auc_score(a, c)})["AUC"]

# Calculate the AUC of each gene individually
# Reverse the expression values of downregulated genes so that
# an AUC above 0.5 indicates agreement with the expected direction
gene_auc = pd.DataFrame({"gene": X.columns, "direction": [sig.direction[g] for g in X.columns],
                         "auc_oriented": [roc_auc_score(y, X[g] if sig.direction[g] == "up" else -X[g]) for g in X.columns]})

# Save the simple score results and individual gene AUCs
write_csv(pd.DataFrame([{"score": "mean z(up) - mean z(down)", "n_up": len(up), "n_down": len(down),
                         "auc": auc_score, "ci_low": ci[0], "ci_high": ci[1], "model_auc": auc_obs}]),
          "no_training_score.csv", index=False)
write_csv(gene_auc, "single_gene_auc.csv", index=False)
print(f"No-training score AUC {auc_score:.3f} ({ci[0]:.3f}-{ci[1]:.3f}); "
      f"genes with oriented AUC < 0.5: {(gene_auc.auc_oriented < 0.5).sum()}")

# Plot the results of all three branches

# Create a figure with five panels
fig = plt.figure(figsize=(13, 9.5))
gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.35)

# Panel A: Distribution of AUC values from random gene sets
a = fig.add_subplot(gs[0, 0:2])
bins = np.linspace(0.6, 1.0, 41)
for m, c, lab in [("any_gene", "#c4c4c4", "Random genes"), ("expression_matched", "#7d7d7d", "Expression-matched random genes")]:
    a.hist(null[m], bins=bins, color=c, alpha=0.8, label=f"{lab} (median {null[m].median():.3f})")

# Mark the signature's observed AUC and show both empirical p-values
a.axvline(auc_obs, color=COL["ours"], lw=2)
a.text(auc_obs, a.get_ylim()[1] * 0.92, f"  signature {auc_obs:.3f}\n  empirical p = {null_sum.empirical_p.min():.3f} / {null_sum.empirical_p.max():.3f}",
       color=COL["ours"], va="top", fontsize=8.5)
a.set(xlabel="5-fold CV AUC", ylabel=f"Random gene sets (of {N_RANDOM})",
      title=f"A. Random {k}-gene sets in the same model and folds"); a.legend(loc="upper left")

# Panel B: Compare the AUCs of the three cell-type baseline models
# Error bars show the 95% bootstrap confidence intervals
a = fig.add_subplot(gs[0, 2])
yy = np.arange(len(cell_tab))[::-1]
a.errorbar(cell_tab.auc, yy, xerr=[cell_tab.auc - cell_tab.ci_low, cell_tab.ci_high - cell_tab.auc],
           fmt="o", color=COL["ours"], capsize=0, lw=1.5)
for xv, yv in zip(cell_tab.auc, yy):
    a.text(xv, yv + 0.18, f"{xv:.3f}", ha="center", fontsize=8)
a.set_yticks(yy, [m.replace(" + ", "\n+ ") for m in cell_tab.model]); a.set_xlim(0.5, 1.0); a.set_ylim(-0.6, len(yy) - 0.4)
a.set(xlabel="5-fold CV AUC (95% CI)", title="B. Cell-type mix as a baseline")

# Panel C: Compare the simple expression score between AD and controls
# Each point represents one sample, and boxplots summarize each group
a = fig.add_subplot(gs[1, 0])
for lab, v, c in [("Control", 0, COL["control"]), ("AD", 1, COL["ad"])]:
    vals = score[y == v]
    a.scatter(np.full(len(vals), v) + np.random.default_rng(1).uniform(-0.18, 0.18, len(vals)), vals, s=9, color=c, alpha=0.7)
    a.boxplot(vals, positions=[v], widths=0.5, showfliers=False, medianprops=dict(color="#333333"),
              boxprops=dict(color="#9c9c9c"), whiskerprops=dict(color="#9c9c9c"), capprops=dict(color="#9c9c9c"))
a.set_xticks([0, 1], ["Control", "AD"])
a.set(ylabel="mean z(up genes) - mean z(down genes)",
      title=f"C. No-training score: AUC {auc_score:.3f}\n({ci[0]:.3f}-{ci[1]:.3f}); model: {auc_obs:.3f}")
a.title.set_fontsize(9.5)

# Panel D: Show how well each gene separates AD from controls on its own
# An AUC of 0.5 represents chance-level discrimination
# Red = upregulated genes, blue = downregulated genes
a = fig.add_subplot(gs[1, 1])
ga = gene_auc.sort_values("auc_oriented")
a.barh(range(len(ga)), ga.auc_oriented - 0.5, left=0.5, height=0.7,
       color=[COL["up"] if d == "up" else COL["down"] for d in ga.direction])
a.axvline(0.5, color="#9c9c9c", lw=0.8)
a.set_yticks(range(len(ga)), ga.gene, fontsize=6.5)
a.set(xlabel="AUC of the gene alone, in its meta-analysis direction",
      title="D. Each gene alone (red up, blue down)")

# Panel E: Heatmap of correlations between signature genes and cell-type scores
# Red indicates positive correlation, blue indicates negative correlation
a = fig.add_subplot(gs[1, 2])
cc = corr.loc[ga.gene[::-1]]
im = a.imshow(cc.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
a.set_xticks(range(cc.shape[1]), [c[:5] for c in cc.columns], rotation=45, ha="right")
a.set_yticks(range(len(cc)), cc.index, fontsize=6.5); a.grid(False)
a.set_title("E. Gene vs cell-type score (r)")
fig.colorbar(im, ax=a, fraction=0.05, pad=0.02)

# Save the complete five-panel figure
save_fig(fig, "03_signature_vs_alternatives.png", "Is the signature better than simple alternatives?",
         f"GSE125583, {SIGNATURE}; same elastic-net model, folds and seed as Shah unless stated")
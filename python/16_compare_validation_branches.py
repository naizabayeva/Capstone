"""16_compare_validation_branches.py

Compare the main validation results across three gene signatures:
- shah37: Shah's original 37-gene signature (primary analysis)
- ours_paper: our consensus signature using the rules from Shah's paper
- ours_code: our consensus signature using the rules from Shah's code

Combine results from the previous validation scripts into one summary
table and figure to show how performance differs across signatures.

Outputs:
results/validation_branches/validation_branch_comparison.csv
results/validation_branches/figures/01_branches.png
"""
import pandas as pd

from common import ROOT, plt, COL

# 1. Set up paths

# Create the output folder for comparison figures
BR = ROOT / "results" / "validation_branches"
FIGD = BR / "figures"; FIGD.mkdir(parents=True, exist_ok=True)

# Locate the saved validation results for each signature
dirs = {"shah37": ROOT / "results" / "validation", "ours_paper": BR / "signature_ours_paper",
        "ours_code": BR / "signature_ours_code"}

# 2. Collect validation results for each signature

rows = []
for sig, d in dirs.items():

    # Skip signatures that do not have saved cross-validation metrics
    if not (d / "grouped_cv_metrics.csv").exists():
        continue

    # Helper function to read result tables for the current signature
    r = lambda f: pd.read_csv(d / f)

    # Load results from the previous validation scripts:
    # Cross-validation and leave-one-out cross-validation
    # Random gene sets, cell-type scores, and the no-training score
    # External tests and stability across random seeds
    cv, lo, nul, cell, nt, ext, seed = (r("grouped_cv_metrics.csv"), r("loocv_metrics.csv"), r("null_summary.csv"),
                                        r("cell_composition_baseline.csv"), r("no_training_score.csv"),
                                        r("external_validation.csv"), r("seed_stability_summary.csv"))

    # Load the average AUC of each model across the 10 outer CV seeds
    m = r("model_classes_summary.csv").set_index("model")["mean"]

    # Collect the main results for this signature in one row
    # Use the expression-matched random gene sets as the random baseline
    # Use the best average AUC among models other than Shah's fixed model
    # Use per-cohort standardization for both external test results
    rows.append({"signature": sig, "n_genes": int(pd.read_json(d / "grouped_cv_manifest.json", typ="series")["n_genes"]),
                 "AUC 5-fold CV (seed 42)": cv.value[0], "AUC LOOCV": lo.value[0],
                 "AUC median of 100 fold seeds": seed["median"][0],
                 "Random-gene null median": nul.median_auc[1], "Null empirical p": nul.empirical_p[1],
                 "AUC cell-type scores only": cell.auc[1], "AUC no-training score": nt.auc[0],
                 "AUC best other model (nested)": m.drop("Elastic net, fixed (Shah)").max(),
                 "AUC external, GSE95587-trained": ext.AUC[(ext.train.str.startswith("GSE95587")) & (ext.scaling == "per-cohort z")].iloc[0],
                 "AUC external, all-discovery-trained": ext.AUC[(ext.train.str.startswith("All")) & (ext.scaling == "per-cohort z")].iloc[0]})

# 3. Save the comparison table

# Combine the results into one table, with one row per signature
tab = pd.DataFrame(rows)
tab.to_csv(BR / "validation_branch_comparison.csv", index=False)

# Print the table with signatures as columns for easier comparison
print(tab.round(3).T.to_string())

# 4. Plot the validation results across signatures

# Select AUC results and the random-gene baseline for the figure
cols = [c for c in tab.columns if c.startswith("AUC") or c.startswith("Random")]
fig, a = plt.subplots(figsize=(9, 5.5))

# Assign a different color to each signature
# Orange = Shah's original signature
# Blue = our signature based on the paper
# Purple = our signature based on the code
pal = {"shah37": COL["ad"], "ours_paper": COL["down"], "ours_code": "#6a4ce2"}

# Plot each signature's results
# Slightly separate the points vertically so they are easier to compare
# Include the number of measured genes in the legend
for i, row in tab.iterrows():
    a.scatter(row[cols], [j + (i - 1) * 0.18 for j in range(len(cols))], s=45, color=pal[row.signature],
              label=f"{row.signature} ({row.n_genes} genes)", zorder=3, alpha=0.9)

# Add axis labels, legend, and figure title
a.set_yticks(range(len(cols)), cols); a.invert_yaxis(); a.set_xlabel("AUC in GSE125583")
a.legend(loc="upper center", bbox_to_anchor=(0.4, -0.1), ncol=3, fontsize=8)
a.set_title("Validation results by signature", loc="left")

# Save the comparison figure and print its location
fig.savefig(FIGD / "01_branches.png", dpi=200, bbox_inches="tight", facecolor="white")
print("  figure:", (FIGD / "01_branches.png").relative_to(ROOT))
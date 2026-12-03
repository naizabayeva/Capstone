"""12_validate_shah.py

Reproduce Shah et al.'s validation of the gene signature in GSE125583.

Use the same elastic net logistic regression model and settings as
Shah's 05_grouped_validation.py:
- L1 ratio = 0.5, C = 1, balanced class weights
- Standardize expression values within each training fold

The analysis includes:
1. Stratified 5-fold cross-validation
2. Leave-one-out cross-validation (LOOCV)
3. 95% confidence intervals using 1000 donor bootstrap samples

Each donor has one sample in GSE125583.

Compare our AUC values with those reported by Shah et al.
Save results in results/validation/ or validation_branches/signature_<x>/
depending on the selected signature.
"""
import json
import platform

import numpy as np
import pandas as pd
import sklearn
from sklearn.metrics import roc_curve

from common import (COL, OUT, SIGNATURE, grouped_cv, load_gse, logo_cv, plt, report,
                    save_fig, signature_table, write_csv)

# 1. Load the data and check sample and gene counts

X, y, groups = load_gse()
print(f"GSE125583: {X.shape[0]} samples ({y.sum()} AD / {(y == 0).sum()} control), "
      f"{X.shape[1]} genes, signature = {SIGNATURE}")

# 2. Run cross-validation and calculate performance metrics

# Run 5-fold cross-validation and calculate metrics with confidence intervals
cv = grouped_cv(X, y, groups)
cv_tab = report(y, cv["pred"], cv["proba"], groups)

# Repeat using leave-one-out cross-validation
lo = logo_cv(X, y, groups)
lo_tab = report(y, lo["pred"], lo["proba"], groups)

# Calculate the average weight of each gene across the five folds
coef = cv["coef"].mean().rename("coef").to_frame()
print("  5-fold AUC %.3f (folds %s) | LOOCV AUC %.3f" %
      (cv_tab.value[0], ", ".join(f"{a:.3f}" for a in cv["fold_auc"]), lo_tab.value[0]))

# Save performance metrics, individual sample predictions, and gene weights
write_csv(cv_tab, "grouped_cv_metrics.csv", index=False)
write_csv(lo_tab, "loocv_metrics.csv", index=False)
write_csv(pd.DataFrame({"sample_id": X.index, "label": y, "proba": cv["proba"], "pred": cv["pred"],
                        "fold": cv["fold"], "proba_loocv": lo["proba"]}), "grouped_cv_predictions.csv", index=False)
write_csv(coef.rename_axis("gene"), "grouped_cv_coefficients.csv")

# 3. Compare our results with Shah et al.

# Reported AUC values for the 37-gene signature in GSE125583
# Verify both values against the paper before citing them
SHAH_REPORTED = {"5-fold CV": 0.861, "LOOCV": 0.888}
rows = []

# Only make a direct comparison when using Shah's original gene signature
if SIGNATURE == "shah37":
    cmp = pd.DataFrame([{"mode": m, "auc_ours": round(t.value[0], 3), "auc_shah": SHAH_REPORTED[m],
                         "diff": round(t.value[0] - SHAH_REPORTED[m], 3) + 0.0}
                        for m, t in [("5-fold CV", cv_tab), ("LOOCV", lo_tab)]])
    print(cmp.to_string(index=False))
    write_csv(cmp, "comparison_with_shah.csv", index=False)
    rows = [SHAH_REPORTED["5-fold CV"], SHAH_REPORTED["LOOCV"]]

# Record the signature, sample counts, genes, fold AUCs, and software versions
# This helps reproduce the analysis and trace differences between runs
json.dump({"signature": SIGNATURE, "n_samples": int(len(y)), "n_ad": int(y.sum()), "n_genes": int(X.shape[1]),
           "genes": list(X.columns), "fold_aucs": cv["fold_auc"], "python": platform.python_version(),
           "numpy": np.__version__, "pandas": pd.__version__, "scikit_learn": sklearn.__version__},
          open(OUT / "grouped_cv_manifest.json", "w"), indent=2)

# 4. Plot the validation results

# Load the expression direction of each gene from the meta-analysis
sig = signature_table().set_index("symbol")

# Create a figure with four panels
fig, ax = plt.subplots(2, 2, figsize=(12, 9), gridspec_kw=dict(hspace=0.45, wspace=0.3))

# Panel A: ROC curves for both cross-validation methods
# Use predictions made on samples excluded from model training
a = ax[0, 0]
for (lab, p, auc, ls) in [("5-fold CV", cv["proba"], cv_tab.value[0], "-"), ("LOOCV", lo["proba"], lo_tab.value[0], "--")]:
    f, t, _ = roc_curve(y, p)
    a.plot(f, t, ls, color=COL["ours"], lw=2, label=f"{lab}: AUC {auc:.3f}")

# Add a diagonal line representing random classification
a.plot([0, 1], [0, 1], ":", color=COL["grey"], lw=1)

# Display Shah's reported AUC values when using the original signature
if rows:
    a.text(0.98, 0.04, f"Shah reports: 5-fold {rows[0]:.3f}, LOOCV {rows[1]:.3f}",
           ha="right", color=COL["sub"], fontsize=8)
a.set(xlabel="False positive rate (1 - specificity)", ylabel="True positive rate (sensitivity)",
      title="A. ROC, out-of-fold predictions"); a.legend(loc="center right")

# Panel B: Compare all performance metrics between the two methods
# Error bars show the 95% confidence intervals from donor bootstrapping
a = ax[0, 1]
mets = list(cv_tab.metric)
yy = np.arange(len(mets))
for t, lab, c, off in [(cv_tab, "5-fold CV", COL["ours"], -0.15), (lo_tab, "LOOCV", COL["shah"], 0.15)]:
    a.errorbar(t.value, yy + off, xerr=[t.value - t.ci_low, t.ci_high - t.value], fmt="o", ms=5,
               color=c, lw=1.5, capsize=0, label=lab)
a.set_yticks(yy, mets); a.invert_yaxis(); a.set_xlim(0.4, 1.0)
a.set(xlabel="Value (95% donor-bootstrap CI)", title="B. All metrics with 95% CIs"); a.legend(loc="lower left")

# Panel C: Average logistic regression coefficient for each gene
# Positive coefficients increase predicted AD probability
# Negative coefficients decrease predicted AD probability
a = ax[1, 0]
c = coef["coef"].reindex(sig.index).sort_values()

# Color genes by their expression direction in the meta-analysis
# Red = upregulated in AD, blue = downregulated in AD
cols = [COL["up"] if sig.direction[g] == "up" else COL["down"] for g in c.index]
a.barh(range(len(c)), c.values, color=cols, height=0.7)
a.axvline(0, color="#9c9c9c", lw=0.8)
a.set_yticks(range(len(c)), c.index, fontsize=6.5)

# Count genes whose coefficient sign is opposite to their meta-analysis direction
n_against = int(((c > 0) & (sig.direction[c.index] == "down") | (c < 0) & (sig.direction[c.index] == "up")).sum())
a.set(xlabel="Mean coefficient over the 5 folds (per SD)",
      title=f"C. Gene weights (red = up in AD, blue = down)\n{(c == 0).sum()} set to zero, "
            f"{n_against} against the meta-analysis direction")
a.title.set_fontsize(9.5)

# Panel D: Distribution of predicted AD probabilities for both groups
# Check how well the model separates AD samples from controls
a = ax[1, 1]
for lab, v, col in [("Control", 0, COL["control"]), ("AD", 1, COL["ad"])]:
    a.hist(cv["proba"][y == v], bins=np.linspace(0, 1, 21), alpha=0.75, color=col, label=f"{lab} (n={int((y == v).sum())})")

# Mark the classification threshold of 0.5
a.axvline(0.5, color="#333333", ls="--", lw=1)
a.set(xlabel="Predicted probability of AD (out-of-fold)", ylabel="Samples",
      title="D. Separation of the two groups (threshold 0.5)"); a.legend()

# Save the complete four-panel figure
save_fig(fig, "02_shah_model.png", "Shah's elastic-net model on GSE125583",
         f"{len(y)} samples, {X.shape[1]} genes ({SIGNATURE}); same settings and seed as Shah")
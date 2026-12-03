"""15_external_and_calibration.py

Test how well the model transfers to another dataset and how reliable
its predicted probabilities are.

Branch 7: Train on discovery data and test on GSE125583
Unlike Shah's within-cohort cross-validation, this approach trains the
model on discovery data and applies it to GSE125583 without refitting.

Compare two training datasets:
1. GSE95587: same brain region (fusiform gyrus), laboratory, and pipeline
2. All five discovery datasets combined

Compare two normalization approaches:
1. Train scaler: use the training data's mean and standard deviation
   to standardize both training and test data.
2. Per-cohort z-score: standardize each gene separately within each
   cohort without using diagnosis labels.

Only use genes available in all selected training datasets and GSE125583.

Branch 8: Precision-recall and calibration
Evaluate the quality of predicted probabilities from cross-validation
and the external tests.

Since 79% of GSE125583 samples are AD, the baseline for average
precision is 0.79 rather than 0.5.

Balanced class weights can affect how well predicted probabilities
reflect the actual proportion of AD samples.
Use calibration curves and Brier scores to evaluate this.
"""
import warnings

import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.metrics import average_precision_score, brier_score_loss, precision_recall_curve, roc_auc_score, roc_curve

from common import (COL, OUT, PROC, SIGNATURE, load_gse, make_pipeline, metrics, donor_bootstrap, plt, save_fig,
                    write_csv)

# Load the validation and discovery datasets
warnings.filterwarnings("ignore")
X, y, groups = load_gse()
disc = pd.read_csv(PROC / "validation_discovery_signature.csv")

# Branch 7: Train on discovery data and test on GSE125583

def zc(df):
    # Standardize each gene to have a mean of 0 and standard deviation of 1
    return (df - df.mean()) / df.std()

# Store performance metrics and predicted probabilities for each experiment
ext_rows, ext_pred = [], {}

# Compare training on GSE95587 alone with training on all five discovery datasets
for train_name, studies in [("GSE95587 (same region)", ["GSE95587"]),
                            ("All 5 discovery datasets", sorted(disc.study.unique()))]:
    d = disc[disc.study.isin(studies)]

    # Keep signature genes available in both the training and test data
    # Exclude genes with missing expression values in the training data
    genes = [g for g in X.columns if g in d.columns and d[g].notna().all()]

    # Test two ways of standardizing expression across datasets
    for scaling in ["train scaler", "per-cohort z"]:
        if scaling == "train scaler":
            # Let the model pipeline standardize both datasets
            # using the training data's mean and standard deviation
            Xtr, Xte = d[genes], X[genes]
        else:
            # Standardize each discovery dataset separately
            # Standardize GSE125583 using its own expression distribution
            # Diagnosis labels are not used in this step
            Xtr = d.groupby("study")[genes].transform(lambda v: (v - v.mean()) / v.std())
            Xte = zc(X[genes])

        # Train Shah's fixed model using discovery data only
        model = make_pipeline().fit(Xtr, d.label.to_numpy())

        # Predict AD probabilities in GSE125583 without refitting the model
        # Classify samples as AD when the probability is at least 0.5
        p = model.predict_proba(Xte)[:, 1]; pr = (p >= 0.5).astype(int)

        # Calculate performance metrics and bootstrap confidence intervals
        m, ci = metrics(y, pr, p), donor_bootstrap(y, pr, p, groups)

        # Store predictions for later plots and calibration analysis
        key = f"{train_name} | {scaling}"
        ext_pred[key] = p

        # Record training sample counts, donor counts, genes, and performance
        ext_rows.append({"train": train_name, "scaling": scaling, "n_train": len(d),
                         "n_train_donors": d.donor.nunique(), "n_genes": len(genes),
                         **{k: v for k, v in m.items()}, "AUC_ci_low": ci["AUC"][0], "AUC_ci_high": ci["AUC"][1],
                         "PR_AUC": average_precision_score(y, p)})

# Save and display the results of all four training and scaling combinations
ext = pd.DataFrame(ext_rows)
write_csv(ext, "external_validation.csv", index=False)
print(ext[["train", "scaling", "n_genes", "AUC", "AUC_ci_low", "AUC_ci_high", "Sensitivity", "Specificity"]]
      .round(3).to_string(index=False))

# Branch 8: Evaluate precision-recall and calibration

# Load the out-of-fold predictions saved by 12_validate_shah.py
pp = pd.read_csv(OUT / "grouped_cv_predictions.csv")

# Check that the saved diagnosis labels match the current labels in order
assert (pp.label.to_numpy() == y).all()

# Calculate the proportion of AD samples in GSE125583
# This is the baseline for average precision
prev = y.mean()

# Evaluate predictions from 5-fold CV, LOOCV, and all four external tests
cal_rows = []
for name, p in [("5-fold CV (Shah's model)", pp.proba.to_numpy()), ("LOOCV (Shah's model)", pp.proba_loocv.to_numpy())] + \
               [(f"External: {k}", v) for k, v in ext_pred.items()]:

    # Calculate a 95% bootstrap confidence interval for average precision
    ci = donor_bootstrap(y, y, p, groups, fun=lambda a, b, c: {"pr": average_precision_score(a, c)})["pr"]

    # Record discrimination and probability quality:
    # AUC measures how well predictions distinguish AD from controls
    # Average precision summarizes precision and recall
    # Brier score measures squared error in predicted probabilities (lower is better)
    # Compare the Brier score against predicting the AD prevalence for every sample
    # Compare the average predicted probability with the observed AD proportion
    cal_rows.append({"predictions": name, "AUC": roc_auc_score(y, p), "PR_AUC": average_precision_score(y, p),
                     "PR_AUC_ci_low": ci[0], "PR_AUC_ci_high": ci[1], "PR_AUC_baseline": prev,
                     "brier": brier_score_loss(y, p), "brier_baseline": brier_score_loss(y, np.full(len(y), prev)),
                     "mean_predicted": p.mean(), "observed_AD_rate": prev})

# Save and display the precision-recall and calibration results
cal = pd.DataFrame(cal_rows)
write_csv(cal, "pr_auc_and_calibration.csv", index=False)
print(cal[["predictions", "AUC", "PR_AUC", "brier", "brier_baseline", "mean_predicted"]].round(3).to_string(index=False))

# Plot the results of both branches

# Create a figure with four panels
fig, ax = plt.subplots(2, 2, figsize=(12, 9.5), gridspec_kw=dict(hspace=0.42, wspace=0.3))

# Blue = trained on GSE95587
# Purple = trained on all five discovery datasets
# Solid line = training-based scaling
# Dashed line = separate standardization within each cohort
styles = {"GSE95587 (same region) | train scaler": ("#2370cd", "-"), "GSE95587 (same region) | per-cohort z": ("#2370cd", "--"),
          "All 5 discovery datasets | train scaler": ("#6a4ce2", "-"), "All 5 discovery datasets | per-cohort z": ("#6a4ce2", "--")}

# Panel A: Compare ROC curves from within-cohort CV and external tests
a = ax[0, 0]

# Plot Shah's within-cohort cross-validation result as a reference
f, t, _ = roc_curve(y, pp.proba); a.plot(f, t, color=COL["shah"], lw=2, label=f"Within-cohort 5-fold CV: {roc_auc_score(y, pp.proba):.3f}")

# Add ROC curves for each training dataset and scaling combination
for k, p in ext_pred.items():
    f, t, _ = roc_curve(y, p); c, ls = styles[k]
    a.plot(f, t, ls, color=c, lw=1.6, label=f"Trained on {k.replace(' | ', ', ')}: {roc_auc_score(y, p):.3f}")

# Add a diagonal line representing random classification
a.plot([0, 1], [0, 1], ":", color=COL["grey"])
a.set(xlabel="False positive rate", ylabel="True positive rate", title="A. External test: train on discovery, test on GSE125583")
a.legend(fontsize=7, loc="lower right")

# Panel B: Compare sensitivity and specificity for the external models
# Sensitivity = proportion of AD samples correctly classified
# Specificity = proportion of control samples correctly classified
a = ax[0, 1]
e = ext.copy(); e["lab"] = e.train + "\n" + e.scaling
yy = np.arange(len(e))[::-1]

# Plot both metrics using a classification threshold of 0.5
for col, c, off in [("Sensitivity", COL["ad"], 0.12), ("Specificity", COL["control"], -0.12)]:
    a.scatter(e[col], yy + off, color=c, s=30, label=col)
a.axvline(0.5, color=COL["grey"], lw=0.8)
a.set_yticks(yy, e.lab, fontsize=7.5); a.set_xlim(0, 1)
a.set(xlabel="At the 0.5 threshold", title="B. External test: errors by class")
a.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2)
a.set_ylim(-0.5, len(e) - 0.2)

# Panel C: Precision-recall curves
# Compare within-cohort CV with the two external models using per-cohort scaling
a = ax[1, 0]
for name, p, c in [("5-fold CV", pp.proba, COL["shah"])] + [(k, v, styles[k][0]) for k, v in ext_pred.items() if "per-cohort" in k]:
    pr, rc, _ = precision_recall_curve(y, p)
    a.plot(rc, pr, color=c, lw=1.8, label=f"{name}: PR-AUC {average_precision_score(y, p):.3f}")

# Add the no-skill baseline based on the proportion of AD samples
a.axhline(prev, color="#333333", ls=":", lw=1); a.text(0.35, prev - 0.025, f"no-skill baseline = AD share ({prev:.2f})", fontsize=7.5)
a.set(xlabel="Recall (sensitivity)", ylabel="Precision", ylim=(0.5, 1.02), title="C. Precision-recall (AD = positive)")
a.legend(fontsize=7, loc="lower left")

# Panel D: Calibration of predicted AD probabilities
# A well-calibrated model should predict probabilities that agree with
# the observed proportion of AD samples
a = ax[1, 1]
for name, p, c in [("5-fold CV", pp.proba, COL["shah"])] + [(k, v, styles[k][0]) for k, v in ext_pred.items() if "per-cohort" in k]:

    # Divide predictions into eight groups with approximately equal sample counts
    # Compare the average predicted probability with the actual AD proportion
    fo, mp = calibration_curve(y, p, n_bins=8, strategy="quantile")
    a.plot(mp, fo, "o-", color=c, ms=4, lw=1.5, label=f"{name}: Brier {brier_score_loss(y, p):.3f}")

# The diagonal line represents perfect calibration
# Points above the line indicate underestimation of AD probability
# Points below the line indicate overestimation of AD probability
a.plot([0, 1], [0, 1], ":", color=COL["grey"])
a.set(xlabel="Mean predicted probability of AD (bins of equal size)", ylabel="Observed share AD",
      title=f"D. Calibration (Brier if always predicting {prev:.2f}: {brier_score_loss(y, np.full(len(y), prev)):.3f})")
a.legend(fontsize=7, loc="upper left")

# Save the complete four-panel figure
save_fig(fig, "05_external_and_calibration.png", "External test and probability quality",
         f"GSE125583 (n=200), {SIGNATURE}; external models never see GSE125583 labels")
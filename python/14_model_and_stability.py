"""14_model_and_stability.py

Test how sensitive the validation results are to the choice of model,
the random seed, and the samples used for training.

Branch 4: Compare different models using nested cross-validation
Repeat 5-fold cross-validation with 10 different seeds.
For models that require tuning, use another 5-fold cross-validation
within each training fold to select the best parameters.
Compare Shah's fixed elastic net with tuned elastic net, ridge and lasso
logistic regression, linear and RBF SVM, and random forest.
This tests whether changing the model or tuning its parameters improves AUC.

Branch 5: Stability across random seeds
Run Shah's model with 100 different cross-validation seeds.
Check how much the AUC changes when samples are assigned to different folds,
and where Shah's seed of 42 falls within this distribution.

Branch 6: Stability of gene selection
Refit Shah's model on 500 bootstrap samples.
Check how often each gene receives a non-zero coefficient and whether
its coefficient sign agrees with its expression direction in the meta-analysis.
"""
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from common import (COL, RANDOM_STATE, SIGNATURE, grouped_cv, load_gse, make_pipeline, plt, save_fig,
                    signature_table, write_csv)

# Load the validation data and the expression direction of each signature gene
warnings.filterwarnings("ignore")
X, y, groups = load_gse()
sig = signature_table().set_index("symbol")

# Set the number of repetitions for each branch
N_OUTER_SEEDS, N_SEEDS, N_BOOT_FIT = 10, 100, 500

# Branch 4: Compare different models using nested cross-validation

# Standardize expression values before fitting the classifier
def pipe(clf):
    return Pipeline([("scaler", StandardScaler()), ("clf", clf)])

# Define the parameter values to test during tuning
Cs = [0.01, 0.1, 1, 10]

# Shared settings for the logistic regression models
LR = dict(solver="saga", class_weight="balanced", max_iter=10000, random_state=RANDOM_STATE)

# Define seven models and their parameter grids
# Shah's original model keeps its fixed settings without tuning
MODELS = {
    "Elastic net, fixed (Shah)": (make_pipeline(), None),
    "Elastic net, tuned": (pipe(LogisticRegression(l1_ratio=0.5, **LR)),
                           {"clf__C": Cs, "clf__l1_ratio": [0.1, 0.5, 0.9]}),
    "Logistic L2 (ridge), tuned": (pipe(LogisticRegression(l1_ratio=0, **LR)), {"clf__C": Cs}),
    "Logistic L1 (lasso), tuned": (pipe(LogisticRegression(l1_ratio=1, **LR)), {"clf__C": Cs}),
    "Linear SVM, tuned": (pipe(SVC(kernel="linear", probability=True, class_weight="balanced",
                                   random_state=RANDOM_STATE)), {"clf__C": [0.001, 0.01, 0.1, 1]}),
    "RBF SVM, tuned": (pipe(SVC(kernel="rbf", probability=True, class_weight="balanced",
                                random_state=RANDOM_STATE)),
                       {"clf__C": [0.1, 1, 10], "clf__gamma": ["scale", 0.01, 0.001]}),
    "Random forest, tuned": (pipe(RandomForestClassifier(n_estimators=500, class_weight="balanced",
                                                         random_state=RANDOM_STATE, n_jobs=1)),
                             {"clf__max_features": ["sqrt", 0.5], "clf__min_samples_leaf": [1, 5]}),
}

def nested(name, seed):
    # Evaluate one model using one cross-validation seed
    import warnings; warnings.filterwarnings("ignore")
    est, grid = MODELS[name]

    # If the model has no parameter grid, use its fixed settings
    # Otherwise, use inner 5-fold cross-validation to find the best parameters
    # based on AUC, using only the outer training fold
    make = (lambda: clone(est)) if grid is None else (lambda: GridSearchCV(
        clone(est), grid, scoring="roc_auc", cv=StratifiedKFold(5, shuffle=True, random_state=seed)))

    # Evaluate the model on the outer test folds
    # Calculate AUC using predictions from samples excluded from training
    r = grouped_cv(X, y, groups, make=make, seed=seed)
    return {"model": name, "outer_seed": seed, "auc": roc_auc_score(y, r["proba"])}

# Use Shah's seed of 42 and nine additional seeds
seeds = [RANDOM_STATE] + list(range(1, N_OUTER_SEEDS))

# Evaluate every model with the same 10 seeds
# Run the comparisons in parallel to reduce computation time
mc = pd.DataFrame(Parallel(n_jobs=-1)(delayed(nested)(m, s) for m in MODELS for s in seeds))
write_csv(mc, "model_classes_nested_cv.csv", index=False)

# Summarize the average AUC, standard deviation, and range for each model
mc_sum = mc.groupby("model", sort=False).auc.agg(["mean", "std", "min", "max"]).reset_index()

# Keep the AUC from seed 42 separately for comparison
mc_sum["auc_seed42"] = mc[mc.outer_seed == RANDOM_STATE].set_index("model").auc.reindex(mc_sum.model).values
write_csv(mc_sum, "model_classes_summary.csv", index=False)
print(mc_sum.round(3).to_string(index=False))

# Branch 5: Check stability across random seeds

def seed_auc(s):
    # Run Shah's fixed model with a different seed for assigning samples to folds
    import warnings; warnings.filterwarnings("ignore")
    return roc_auc_score(y, grouped_cv(X, y, groups, seed=s)["proba"])

# Repeat cross-validation using seeds 0 through 99
sd = pd.DataFrame({"seed": range(N_SEEDS)})
sd["auc"] = Parallel(n_jobs=-1)(delayed(seed_auc)(s) for s in sd.seed)

# Calculate the AUC using Shah's original seed
auc42 = seed_auc(RANDOM_STATE)
write_csv(sd, "seed_stability.csv", index=False)

# Summarize how much the AUC varies across seeds
# Calculate the percentage of seeds that produce a lower AUC than seed 42
seed_sum = {"n_seeds": N_SEEDS, "median": sd.auc.median(), "min": sd.auc.min(), "max": sd.auc.max(),
            "seed42_auc": auc42, "seed42_percentile": (sd.auc < auc42).mean() * 100}
write_csv(pd.DataFrame([seed_sum]), "seed_stability_summary.csv", index=False)
print("Seeds: median %.3f, range %.3f-%.3f; seed 42 = %.3f (percentile %.0f)" %
      (seed_sum["median"], seed_sum["min"], seed_sum["max"], auc42, seed_sum["seed42_percentile"]))

# Branch 6: Check stability of gene selection

def boot_coef(i):
    import warnings; warnings.filterwarnings("ignore")

    # Randomly sample with replacement, keeping the original sample size
    # Some samples may appear multiple times, while others may be left out
    idx = np.random.default_rng(i).choice(len(y), len(y), replace=True)

    # Refit Shah's model and return the coefficient of each gene
    return make_pipeline().fit(X.iloc[idx], y[idx])[-1].coef_[0]

# Repeat the bootstrap fitting 500 times and store all gene coefficients
B = pd.DataFrame(Parallel(n_jobs=-1)(delayed(boot_coef)(i) for i in range(N_BOOT_FIT)), columns=X.columns)

# Fit the model on the full validation dataset for comparison
full = make_pipeline().fit(X, y)[-1].coef_[0]

# Expected coefficient signs based on the meta-analysis
# Upregulated genes = positive, downregulated genes = negative
expected = np.where(sig.direction.reindex(X.columns) == "up", 1, -1)

# Summarize coefficient stability for each gene:
# Coefficient from the full dataset
# Median coefficient and central 95% range across bootstrap fits
# Fraction of fits with a non-zero coefficient
# Fraction of fits with a sign matching or opposing the meta-analysis
sel = pd.DataFrame({"gene": X.columns, "direction": sig.direction.reindex(X.columns).values,
                    "coef_full_data": full, "coef_median": B.median().values,
                    "coef_ci_low": B.quantile(0.025).values, "coef_ci_high": B.quantile(0.975).values,
                    "freq_nonzero": (B != 0).mean().values,
                    "freq_sign_matches_meta": (np.sign(B) == expected).mean().values,
                    "freq_sign_against_meta": (np.sign(B) == -expected).mean().values})

# Classify genes based on their coefficient signs across bootstrap fits
# With meta direction: matches the expected sign in at least 50% of fits
# Against meta direction: has the opposite sign in at least 50% of fits
# Unstable: neither direction reaches 50%
# If both reach exactly 50%, the first condition takes priority
sel["call"] = np.select([sel.freq_sign_matches_meta >= 0.5, sel.freq_sign_against_meta >= 0.5],
                        ["with meta direction", "against meta direction"], "unstable (often zero or flips)")
write_csv(sel.sort_values("coef_median"), "selection_stability.csv", index=False)

# Count how many genes fall into each category
calls = sel.call.value_counts()
n_rev = int(calls.get("against meta direction", 0))
print("Selection calls:", calls.to_dict())

# Plot the results of all three branches

# Create a figure with three panels
fig = plt.figure(figsize=(13, 9.5))
gs = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.45, width_ratios=[1.1, 1])

# Panel A: Compare performance across different models
# Sort models by their average AUC
a = fig.add_subplot(gs[0, 0])
order = mc_sum.sort_values("mean").model

# Each dot represents the AUC from one seed
# The black vertical line shows the average AUC for each model
# Highlight Shah's original model in orange
for i, m in enumerate(order):
    v = mc.auc[mc.model == m]
    a.scatter(v, np.full(len(v), i) + np.random.default_rng(i).uniform(-0.12, 0.12, len(v)), s=12,
              color=COL["shah"] if "Shah" not in m else COL["ad"], alpha=0.7)
    a.plot([v.mean()] * 2, [i - 0.3, i + 0.3], color="#333333", lw=2)
a.set_yticks(range(len(order)), order)
a.set(xlabel=f"5-fold CV AUC (dots: {N_OUTER_SEEDS} outer seeds; bar: mean)",
      title="A. Model classes with nested tuning")

# Panel B: Distribution of AUC values across 100 random seeds
# The orange line shows the result obtained using Shah's seed of 42
a = fig.add_subplot(gs[0, 1])
a.hist(sd.auc, bins=20, color=COL["shah"])
a.axvline(auc42, color=COL["ad"], lw=2)
a.text(0.02, 0.97, f"seed 42 (Shah): {auc42:.3f}\npercentile {seed_sum['seed42_percentile']:.0f} of {N_SEEDS}",
       transform=a.transAxes, color=COL["ad"], va="top", fontsize=8.5)
a.set(xlabel="5-fold CV AUC", ylabel=f"Fold seeds (of {N_SEEDS})",
      title=f"B. Same model, different fold seeds\nmedian {seed_sum['median']:.3f}, "
            f"range {seed_sum['min']:.3f}-{seed_sum['max']:.3f}")
a.title.set_fontsize(9.5)

# Panel C: Stability of gene coefficients across bootstrap fits
# Sort genes by their median coefficient
a = fig.add_subplot(gs[1, :])
s = sel.sort_values("coef_median").reset_index(drop=True)

# Color genes by their expression direction in the meta-analysis
# Red = upregulated in AD, blue = downregulated in AD
cols = [COL["up"] if d == "up" else COL["down"] for d in s.direction]

# Each dot shows the median coefficient across 500 bootstrap fits
# Vertical lines show the central 95% range of coefficients
a.vlines(range(len(s)), s.coef_ci_low, s.coef_ci_high, color=cols, lw=1.5)
a.scatter(range(len(s)), s.coef_median, color=cols, s=18, zorder=3)

# Add a reference line at zero to separate positive and negative coefficients
a.axhline(0, color="#9c9c9c", lw=0.8)
a.set_xticks(range(len(s)), s.gene, rotation=60, ha="right", fontsize=7.5)

# Leave space below the plot for the sign agreement percentages
lo_ = s.coef_ci_low.min() - 0.6
a.set_ylim(lo_ - 0.1, None)

# Show the percentage of bootstrap fits in which each gene's coefficient
# matches its expected direction from the meta-analysis
for i, f in enumerate(s.freq_sign_matches_meta):
    a.text(i, lo_, f"{f:.0%}", ha="center", va="center", fontsize=6.5, color="#666666")
a.set(ylabel=f"Weight per SD (median, 95% range over {N_BOOT_FIT} bootstraps)",
      title=f"C. Gene weights across bootstrap refits (red = up in AD, blue = down; grey % = sign matches meta-analysis)\n"
            f"In most refits: {calls.get('with meta direction', 0)} genes weighted with their meta-analysis direction, "
            f"{n_rev} against it, {calls.get('unstable (often zero or flips)', 0)} unstable")
a.title.set_fontsize(9.5)

# Save the complete three-panel figure
save_fig(fig, "04_model_and_stability.png", "Does the AUC depend on the model, the fold seed, or the sample?",
         f"GSE125583, {SIGNATURE}")
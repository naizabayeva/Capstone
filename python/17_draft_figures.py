import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from common import COL, OUT, ROOT, plt

D = OUT / "figures_draft"
D.mkdir(parents=True, exist_ok=True)
r = lambda f: pd.read_csv(OUT / f)
SHAH = {"5-fold CV": 0.861, "LOOCV": 0.888}      # AUCs Shah et al. report (same as in 12_validate_shah.py)


def save(fig, name):
    fig.savefig(D / name, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  figure:", (D / name).relative_to(ROOT))


#  1. ROC curve: reproduction of Shah's result 
pp = r("grouped_cv_predictions.csv")
cv, lo = r("grouped_cv_metrics.csv"), r("loocv_metrics.csv")
fig, ax = plt.subplots(figsize=(5, 5))
for col, lab, auc, ls in [("proba", "5-fold CV", cv.value[0], "-"), ("proba_loocv", "Leave-one-out CV", lo.value[0], "--")]:
    f, t, _ = roc_curve(pp.label, pp[col])
    ax.plot(f, t, ls, color=COL["ours"], lw=2, label=f"{lab}: AUC {auc:.3f}")
ax.plot([0, 1], [0, 1], ":", color=COL["grey"], lw=1, label="Chance: AUC 0.5")
ax.set(xlabel="False positive rate (controls called AD)", ylabel="True positive rate (AD called AD)",
       title="Shah's 37-gene model on GSE125583")
ax.text(0.98, 0.04, f"Shah et al. report {SHAH['5-fold CV']:.3f} and {SHAH['LOOCV']:.3f}",
        ha="right", color=COL["sub"], fontsize=8.5, transform=ax.transAxes)
ax.legend(loc="center right")
save(fig, "1_roc_reproduction.png")


#  2. One AUC summary: signature vs alternatives vs external tests 
null = r("null_random_signatures.csv")["any_gene"]
cell = r("cell_composition_baseline.csv").set_index("model")
nt = r("no_training_score.csv").iloc[0]
ext = r("external_validation.csv")
ext = ext[ext.scaling == "train scaler"].set_index("train")          # Shah's way of scaling a new cohort
rows = [  # label, AUC, CI low, CI high, group
    ("Signature, 5-fold CV (Shah's test)", cv.value[0], cv.ci_low[0], cv.ci_high[0], "Signature, tested within GSE125583"),
    ("Signature, leave-one-out CV", lo.value[0], lo.ci_low[0], lo.ci_high[0], "Signature, tested within GSE125583"),
    ("Random 36-gene sets (median)", null.median(), null.quantile(0.025), null.quantile(0.975), "Simple alternatives"),
    ("6 cell-type scores only", *cell.loc["Cell-type scores only", ["auc", "ci_low", "ci_high"]], "Simple alternatives"),
    ("Up minus down genes, no model", nt.auc, nt.ci_low, nt.ci_high, "Simple alternatives"),
    ("Trained on GSE95587 (same region)", *ext.loc["GSE95587 (same region)", ["AUC", "AUC_ci_low", "AUC_ci_high"]],
     "Signature, trained elsewhere, tested once on GSE125583"),
    ("Trained on all 5 discovery cohorts", *ext.loc["All 5 discovery datasets", ["AUC", "AUC_ci_low", "AUC_ci_high"]],
     "Signature, trained elsewhere, tested once on GSE125583"),
]
t = pd.DataFrame(rows, columns=["label", "auc", "lo", "hi", "group"])
colors = {"Signature, tested within GSE125583": COL["ours"], "Simple alternatives": "#9c9c9c",
          "Signature, trained elsewhere, tested once on GSE125583": COL["ad"]}
fig, ax = plt.subplots(figsize=(8, 4.6))
y = np.arange(len(t))[::-1]
for g, c in colors.items():
    m = t.group == g
    ax.errorbar(t.auc[m], y[m], xerr=[t.auc[m] - t.lo[m], t.hi[m] - t.auc[m]], fmt="o", ms=7, color=c,
                lw=2, capsize=0, label=g)
for yi, a in zip(y, t.auc):
    ax.text(a, yi + 0.25, f"{a:.2f}", ha="center", fontsize=8.5, color=COL["text"])
ax.axvline(0.5, color=COL["grey"], ls=":", lw=1)
ax.set_yticks(y, t.label)
ax.set_xlim(0.45, 1.0)
ax.set(xlabel="AUC (95% interval)    0.5 = chance, 1.0 = perfect",
       title="How well does the signature separate AD from controls in GSE125583?")
ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.15), ncol=1, fontsize=8.5)
save(fig, "2_auc_summary.png")


#  3. Random gene sets 
ns = r("null_summary.csv").set_index("null").loc["any_gene"]
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(null, bins=30, color="#c4c4c4", edgecolor="white")
ax.axvline(ns.observed_auc, color=COL["ours"], lw=2.5)
ax.text(ns.observed_auc + 0.003, ax.get_ylim()[1] * 0.9,
        f"Shah's signature\n(36 of 37 genes)\nAUC {ns.observed_auc:.3f}\n{100 * ns.empirical_p:.1f}% of random\nsets do as well",
        color=COL["ours"], fontsize=8.5, va="top")
ax.set(xlabel="AUC of a random set of 36 genes (same model, same folds)",
       ylabel="Number of random gene sets (of 1000)",
       title=f"Random 36-gene sets reach a median AUC of {ns.median_auc:.2f}")
save(fig, "3_random_gene_sets.png")


#  4. Fold-seed stability 
sd, ss = r("seed_stability.csv"), r("seed_stability_summary.csv").iloc[0]
fig, ax = plt.subplots(figsize=(6, 4))
ax.hist(sd.auc, bins=20, color="#c4c4c4", edgecolor="white")
ax.axvline(ss.seed42_auc, color=COL["ad"], lw=2.5)
ax.axvline(ss["median"], color=COL["text"], lw=1.2, ls="--")
ax.text(ss.seed42_auc - 0.002, ax.get_ylim()[1] * 0.9, f"Shah's split (seed 42)\nAUC {ss.seed42_auc:.3f}",
        color=COL["ad"], fontsize=8.5, ha="right", va="top")
ax.text(ss["median"] + 0.002, ax.get_ylim()[1] * 0.9, f"median of 100 splits\nAUC {ss['median']:.3f}",
        color=COL["text"], fontsize=8.5, va="top")
ax.set(xlabel="5-fold CV AUC", ylabel="Number of random splits (of 100)",
       title=f"Same model, 100 different random fold splits: AUC {ss['min']:.2f} to {ss['max']:.2f}")
save(fig, "4_fold_seed_stability.png")

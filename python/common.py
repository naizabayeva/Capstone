#Shared functions for loading data, training models, calculating metrics,
#and creating plots for the validation scripts.

import os
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)   
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, average_precision_score, balanced_accuracy_score,
                             confusion_matrix, f1_score, precision_score, roc_auc_score)
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 1. Paths and settings
def find_root():
    # Find the main project folder by looking for the configuration file
    d = Path.cwd().resolve()
    while not (d / "config" / "datasets.yaml").exists():
        if d.parent == d:
            raise SystemExit("Run from inside the Capstone project folder.")
        d = d.parent
    return d

ROOT = find_root()
CFG = yaml.safe_load(open(ROOT / "config" / "datasets.yaml"))["validation"]
SIGNATURE = os.getenv("SIGNATURE", CFG["signature"])      # Choose which gene signature to validate: shah37 / ours_paper / ours_code
PROC = ROOT / "data" / "processed"
OUT = ROOT / "results" / ("validation" if SIGNATURE == "shah37" else f"validation_branches/signature_{SIGNATURE}")
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Use the same fixed model settings as Shah et al., without tuning
L1_RATIO, C_VALUE, N_FOLDS, N_BOOT, RANDOM_STATE = 0.5, 1.0, 5, 1000, 42

# Keep the same alphabetical gene order as Shah et al.
# This ensures that the model receives genes in the same column order
GENES_37 = ["ADAM33", "AEBP1", "CCDC102A", "CHML", "CLDN9", "COL25A1", "ELOVL4", "GAD1", "GAD2",
            "GFAP", "HPRT1", "HSPB1", "HSPB7", "ITFG1", "KANK2", "KLF15", "MAS1", "MRGPRF",
            "NAP1L5", "NCALD", "NEUROD6", "NRN1", "NUPR1", "OPN3", "PIK3R5", "PRELP", "PRX",
            "RAB3B", "RAB3C", "RGS4", "RPH3A", "SCG2", "SERPINI1", "STAT4", "TCEA3", "TMPRSS5",
            "TRIM36"]

# 2. Load and prepare the data
def load_expression():
    """Load normalized gene expression data prepared in R.
    Values are log2-CPM after TMM normalization, with a prior count of 1.
    Transpose the table so rows are samples and columns are genes.
    """
    e = pd.read_csv(PROC / "GSE125583" / "GSE125583_validation_logcpm.csv.gz", index_col=0)
    return e.T

def load_samples():
    # Load sample information and diagnosis labels
    return pd.read_csv(PROC / "GSE125583" / "GSE125583_validation_samples.csv", index_col="sample_id")

def signature_table():
    """Select genes from the chosen signature that are available in GSE125583.
    Keep their expression direction from the meta-analysis.
    """
    s = pd.read_csv(ROOT / "results" / "validation" / "signatures.csv")
    s = s[(s.signature == SIGNATURE) & s.in_GSE125583]
    if SIGNATURE == "shah37":                                   # Match the gene order used by Shah et al.
        s = s.set_index("symbol").loc[[g for g in GENES_37 if g in set(s.symbol)]].reset_index()
    return s.reset_index(drop=True)

def load_gse():
    """Prepare the inputs for the model:
    X = expression values for the selected genes
    y = diagnosis labels (1 = AD, 0 = control)
    groups = donor groups (one sample per donor in this dataset)
    """
    expr, smp = load_expression(), load_samples()
    smp = smp.loc[expr.index.intersection(smp.index)]
    genes = list(signature_table().symbol)
    X = expr.loc[smp.index, genes]
    y = smp["label"].to_numpy()
    groups = np.asarray(X.index)
    return X, y, groups

# 3. Model and performance metrics
def make_pipeline(seed=RANDOM_STATE, l1_ratio=L1_RATIO, C=C_VALUE):
    """Build the elastic net logistic regression model used by Shah et al.
    Standardize gene expression using only the training data in each fold.
    This prevents information from the test fold leaking into training.
    """
    return Pipeline([("scaler", StandardScaler()),
                     ("clf", LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=l1_ratio,
                                                C=C, class_weight="balanced", max_iter=10000,
                                                random_state=seed))])

def metrics(y, pred, proba):
    # Calculate classification performance using true labels and model predictions
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    return {"AUC": roc_auc_score(y, proba), "Accuracy": accuracy_score(y, pred),
            "Balanced accuracy": balanced_accuracy_score(y, pred),
            "Sensitivity": tp / (tp + fn) if tp + fn else np.nan,
            "Specificity": tn / (tn + fp) if tn + fp else np.nan,
            "Precision": precision_score(y, pred, zero_division=0), "F1": f1_score(y, pred, zero_division=0)}

def donor_bootstrap(y, pred, proba, groups, n_boot=N_BOOT, seed=0, fun=metrics):
    """Estimate 95% confidence intervals for the performance metrics.
    Randomly resample donors with replacement, keeping each donor's samples
    together, as done by Shah et al.
    """
    rng = np.random.default_rng(seed)
    donors = np.unique(groups)
    idx_by = {d: np.where(groups == d)[0] for d in donors}
    boot = []
    for _ in range(n_boot):
        idx = np.concatenate([idx_by[d] for d in rng.choice(donors, size=len(donors), replace=True)])
        # Skip bootstrap samples that contain only AD or only controls
        if len(np.unique(y[idx])) < 2:
            continue
        boot.append(fun(y[idx], pred[idx], proba[idx]))
    b = pd.DataFrame(boot)
    return {k: (np.nanpercentile(b[k], 2.5), np.nanpercentile(b[k], 97.5)) for k in b}

def report(y, pred, proba, groups):
    # Combine performance metrics and their confidence intervals into one table
    m, ci = metrics(y, pred, proba), donor_bootstrap(y, pred, proba, groups)
    return pd.DataFrame([{"metric": k, "value": v, "ci_low": ci[k][0], "ci_high": ci[k][1]} for k, v in m.items()])

def grouped_cv(X, y, groups, make=make_pipeline, seed=RANDOM_STATE):
    """Run the same stratified, donor-grouped 5-fold cross-validation as Shah et al.
    Keep samples from the same donor in the same fold and preserve the
    AD/control ratio as closely as possible.
    Each sample is predicted by a model that was not trained on that sample.
    """
    cv = StratifiedGroupKFold(n_splits=N_FOLDS, shuffle=True, random_state=seed)
    proba, pred, fold = np.zeros(len(y)), np.zeros(len(y), int), np.zeros(len(y), int)
    coefs, fold_auc = [], []
    X = pd.DataFrame(X)
    for i, (tr, te) in enumerate(cv.split(X, y, groups), 1):
        # Check that no donor appears in both training and testing data
        assert not set(groups[tr]) & set(groups[te]), "donor in both folds"
        pipe = make().fit(X.iloc[tr], y[tr])
        proba[te], pred[te], fold[te] = pipe.predict_proba(X.iloc[te])[:, 1], pipe.predict(X.iloc[te]), i
        fold_auc.append(roc_auc_score(y[te], proba[te]))
        clf = getattr(pipe, "best_estimator_", pipe)[-1]      # Get the selected model if tuning was used
        if hasattr(clf, "coef_"):
            coefs.append(pd.Series(clf.coef_[0], index=X.columns))
    return dict(proba=proba, pred=pred, fold=fold, fold_auc=fold_auc,
                coef=pd.DataFrame(coefs) if coefs else None)

def logo_cv(X, y, groups, make=make_pipeline):
    """Run leave-one-donor-out cross-validation, as in Shah et al.
    Train on all donors except one, then predict the excluded donor.
    Since this dataset has one sample per donor, this is also
    leave-one-out cross-validation (LOOCV).
    """
    proba, pred = np.zeros(len(y)), np.zeros(len(y), int)
    X = pd.DataFrame(X)
    for tr, te in LeaveOneGroupOut().split(X, y, groups):
        pipe = make().fit(X.iloc[tr], y[tr])
        proba[te], pred[te] = pipe.predict_proba(X.iloc[te])[:, 1], pipe.predict(X.iloc[te])
    return dict(proba=proba, pred=pred)

# 4. Plotting and saving results
# Controls = blue, AD = orange
# Upregulated genes = red, downregulated genes = blue
COL = dict(control="#257de0", ad="#f47230", up="#dc3c3d", down="#2370cd", grey="#c4c4c4",
           ours="#2370cd", shah="#9c9c9c", text="#333333", sub="#666666", null="#c4c4c4")
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#ececec", "grid.linewidth": 0.6,
                     "axes.edgecolor": "#9c9c9c", "axes.titleweight": "bold", "axes.titlesize": 10,
                     "axes.titlelocation": "left", "legend.frameon": False, "figure.dpi": 100})

def save_fig(fig, name, title=None, subtitle=None):
    # Add an optional title and subtitle, save the figure, and close it
    if title:
        fig.suptitle(title, x=0.01, ha="left", fontweight="bold", fontsize=12, y=0.995)
    if subtitle:
        fig.text(0.01, 0.955, subtitle, ha="left", color=COL["sub"], fontsize=9)
    fig.savefig(FIG / name, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  figure:", (FIG / name).relative_to(ROOT))

def write_csv(df, name, **kw):
    # Save the results table as a CSV file and print its location
    df.to_csv(OUT / name, **kw)
    print("  table:", (OUT / name).relative_to(ROOT))
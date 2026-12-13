#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
07_ml_screening.py
------------------
Machine-learning screening (evidence stream C) on the RNA-seq compendium.
Target: treated vs matched control sample; features: log2(TPM+1) z-scored
within each study, genes with mean > 0.5 and variance > 0.1.

  * Feature importance on the full matrix = mean percentile rank of four model
    rankings: random forest (500 trees), L1-penalised logistic regression
    (LASSO, C = 0.05, liblinear), linear SVM with recursive feature elimination
    (SVM-RFE, target 100 genes, step 10 %) and gradient-boosted trees (XGBoost,
    400 trees, learning rate 0.05, subsample 0.8). A single fit with > 20,000
    features ranks individual genes unstably, so RF, LASSO and XGBoost are refitted
    with n_repeats seeds (config ml.n_repeats, default 50; seeds seed_offset ..
    seed_offset + n_repeats - 1), the four-model mean percentile rank is computed
    per seed and the ML score is its mean over seeds. SVM-RFE is deterministic.
  * Cross-study performance = leave-one-study-out (LOSO): in each fold a random
    forest (300 trees) fitted on the training studies selects the top-k genes, and
    an L2 logistic regression on those genes predicts the held-out study; repeated
    with seeds 0 .. loso_repeats-1 (default 20), AUC reported as mean and SD.

Inputs : results/03_matrix/gene_tpm.tsv, config/samplesheet.clean.tsv
Outputs: results/06_ml/ml_feature_ranking.tsv  (ml_score = mean percentile rank)
         results/06_ml/ml_importance_by_seed.tsv.gz (raw importances per model and seed)
         results/06_ml/loso_auc.tsv            (ROC-AUC per held-out study)
"""
import argparse, os
# cap BLAS/OpenMP threads on shared machines (random forests parallelise via joblib)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "8")
import numpy as np
import pandas as pd
import yaml
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC
from sklearn.feature_selection import RFE
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.metrics import roc_auc_score
from xgboost import XGBClassifier

# always run from the repository root
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def load(cfg):
    tpm = pd.read_csv(f"{cfg['paths']['matrix_dir']}/gene_tpm.tsv", sep="\t", index_col=0)
    samp = pd.read_csv("config/samplesheet.clean.tsv", sep="\t").set_index("run")
    samp = samp[samp.index.isin(tpm.columns)]
    X = np.log2(tpm[samp.index].T + 1)                      # samples x genes
    y = (samp["group"] == "treatment").astype(int).values
    groups = samp["study_id"].values
    # drop lowly expressed / invariant genes
    X = X.loc[:, (X.mean() > 0.5) & (X.var() > 0.1)]
    # within-study z-scores, so that study identity cannot be learned and LOSO
    # measures genuine cross-study generalisation
    Xz = X.copy()
    for st in np.unique(groups):
        ix = groups == st
        if ix.sum() < 3:
            continue
        mu = Xz.loc[ix].mean(axis=0)
        sd = Xz.loc[ix].std(axis=0, ddof=0) + 1e-6
        Xz.loc[ix] = (Xz.loc[ix] - mu) / sd
    Xz = Xz.fillna(0.0)
    return Xz, y, groups

def model_importance(X, y, n_top=100, n_repeats=50, seed_offset=0):
    """ML score = mean over seeds of the per-seed mean percentile rank of four models
    (RF, LASSO, XGBoost refitted per seed; deterministic SVM-RFE fitted once).
    Ranking within each seed and then averaging gives a bounded score that converges
    with the number of seeds; averaging sparse raw importances first does not.
    Returns (ml_score, per-seed importances)."""
    Xsc = StandardScaler().fit_transform(X)
    # SVM-RFE. With n_samples (hundreds) << n_features (> 20,000) the primal
    # LinearSVC(dual=False) solves in seconds, whereas the libsvm dual
    # SVC(kernel="linear") takes hours on this matrix.
    rfe = RFE(LinearSVC(dual=False, C=1.0, max_iter=10000),
              n_features_to_select=n_top, step=0.1)
    rfe.fit(Xsc, y)
    svm = pd.Series(rfe.ranking_.max() + 1 - rfe.ranking_.astype(float), index=X.columns)  # high = kept longer
    svm_pct = svm.rank(pct=True)
    per_seed, ml = {}, pd.Series(0.0, index=X.columns)
    for seed in range(seed_offset, seed_offset + n_repeats):
        rf = RandomForestClassifier(n_estimators=500, n_jobs=-1, random_state=seed).fit(X, y)
        lasso = LogisticRegression(penalty="l1", solver="liblinear", C=0.05,  # liblinear shuffles coordinates
                                   max_iter=1000, random_state=seed).fit(Xsc, y)
        xgb = XGBClassifier(n_estimators=400, learning_rate=0.05, subsample=0.8, n_jobs=-1,
                            eval_metric="logloss", random_state=seed).fit(X, y)
        imp = pd.DataFrame({"RF": rf.feature_importances_, "LASSO": np.abs(lasso.coef_[0]),
                            "XGB": xgb.feature_importances_}, index=X.columns)
        ml += (imp.rank(pct=True).sum(axis=1) + svm_pct) / 4 / n_repeats
        per_seed.update({f"{m}_s{seed}": imp[m] for m in imp})
        print(f"[INFO] importance repeat {seed - seed_offset + 1}/{n_repeats} done", flush=True)
    per_seed = pd.DataFrame(per_seed).assign(SVM_RFE=svm)
    ml = ml.sort_index().sort_values(ascending=False, kind="mergesort")   # ties by gene id
    return ml.rename("ml_score"), per_seed

def loso_auc(X, y, groups, top_k, n_repeats=20):
    """Leave-one-study-out ROC-AUC using the top_k RF-selected genes of each fold.
    The RF selection step is stochastic, so each fold is repeated with seeds
    0 .. n_repeats-1; the table reports the mean and SD of the AUC per study."""
    rows = []
    logo = LeaveOneGroupOut()
    for tr, te in logo.split(X, y, groups):
        if len(np.unique(y[te])) < 2:
            continue
        Xtr, ytr = X.iloc[tr], y[tr]
        for seed in range(n_repeats):
            # feature selection uses the training studies only (no leakage)
            rf = RandomForestClassifier(n_estimators=300, n_jobs=-1, random_state=seed)
            rf.fit(Xtr, ytr)
            k = min(top_k, Xtr.shape[1])
            top = Xtr.columns[np.argsort(rf.feature_importances_)[::-1][:k]]
            sc = StandardScaler().fit(Xtr[top])
            clf = LogisticRegression(max_iter=1000).fit(sc.transform(Xtr[top]), ytr)
            prob = clf.predict_proba(sc.transform(X.iloc[te][top]))[:, 1]
            rows.append({"held_out_study": groups[te][0], "seed": seed,
                         "auc": roc_auc_score(y[te], prob), "n_test": len(te)})
    per_seed = pd.DataFrame(rows)
    out = (per_seed.groupby("held_out_study")
           .agg(auc=("auc", "mean"), auc_sd=("auc", "std"), auc_min=("auc", "min"),
                auc_max=("auc", "max"), n_test=("n_test", "first")).reset_index())
    return out, per_seed

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config))
    os.makedirs(cfg["paths"]["ml_dir"], exist_ok=True)

    X, y, groups = load(cfg)
    print(f"[INFO] matrix: {X.shape[0]} samples x {X.shape[1]} genes; "
          f"{len(np.unique(groups))} studies; treated fraction {y.mean():.2f}")

    ml = cfg["ml"]
    rank, per_seed = model_importance(X, y, n_top=ml["top_k"], n_repeats=ml.get("n_repeats", 50),
                                      seed_offset=ml.get("seed_offset", 0))
    rank.to_csv(f"{cfg['paths']['ml_dir']}/ml_feature_ranking.tsv", sep="\t")
    per_seed.to_csv(f"{cfg['paths']['ml_dir']}/ml_importance_by_seed.tsv.gz", sep="\t",
                    float_format="%.6g")
    print(f"[DONE] ML feature ranking written; top 10: {list(rank.head(10).index)}")

    auc, auc_seed = loso_auc(X, y, groups, top_k=ml["top_k"], n_repeats=ml.get("loso_repeats", 20))
    auc.to_csv(f"{cfg['paths']['ml_dir']}/loso_auc.tsv", sep="\t", index=False)
    auc_seed.to_csv(f"{cfg['paths']['ml_dir']}/loso_auc_by_seed.tsv", sep="\t", index=False)
    wmean = np.average(auc["auc"], weights=auc["n_test"])
    w_seed = auc_seed.groupby("seed").apply(lambda d: np.average(d.auc, weights=d.n_test))
    print(f"[DONE] LOSO: sample-size-weighted mean AUC = {wmean:.3f} "
          f"(per-seed range {w_seed.min():.3f}-{w_seed.max():.3f}; unweighted {auc['auc'].mean():.3f}; "
          f"study range {auc['auc'].min():.3f}-{auc['auc'].max():.3f})")
    print(auc.to_string(index=False))

if __name__ == "__main__":
    main()

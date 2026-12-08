"""Optional: a tile-level random-forest classifier on the selected tiles, cross-validated at the patient
level. This is a simple baseline predictor for whatever binary label you supply -- a simplified version of the
random-forest predictor in MITRA's paper (no cohort-balanced weighting or per-tree tile cap); it exists so `selection.classifier.train: true` gives a quick sanity
check ("did the selected tiles carry the label at all?") without reproducing the paper's full evaluation."""
from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold

logger = logging.getLogger(__name__)


def cross_validate_classifier(bags: dict[str, np.ndarray], labels: dict[str, int], n_estimators: int = 300, cv_folds: int = 5,
                               random_seed: int = 42, out_path: str | Path | None = None) -> dict:
    """bags: {patient_id: selected_tile_embeddings}. labels: {patient_id: 0/1}. Trains a tile-level RF inside
    each fold (patient weights = 1 / that patient's tile count, so every patient counts equally regardless
    of how many tiles it kept); a patient's held-out score is the mean tile probability. Returns a dict with
    per-fold and overall AUC/accuracy; also writes it to `out_path` if given."""
    patients = sorted(p for p in bags if p in labels and len(bags[p]) > 0)
    if len(patients) < cv_folds * 2:
        raise ValueError(f"only {len(patients)} labeled patients with selected tiles; need at least {cv_folds * 2} for {cv_folds}-fold CV")
    y = np.array([labels[p] for p in patients])
    if len(set(y.tolist())) < 2:
        raise ValueError("labels.csv must contain both classes (0 and 1)")

    folds = StratifiedKFold(n_splits=cv_folds, shuffle=True, random_state=random_seed)
    oof_scores = {}
    fold_rows = []
    for fold, (tr_idx, te_idx) in enumerate(folds.split(patients, y)):
        tr_ids = [patients[i] for i in tr_idx]; te_ids = [patients[i] for i in te_idx]
        X = np.concatenate([bags[p] for p in tr_ids])
        yt = np.concatenate([np.full(len(bags[p]), labels[p]) for p in tr_ids])
        sw = np.concatenate([np.full(len(bags[p]), 1.0 / len(bags[p])) for p in tr_ids])
        sw *= len(sw) / sw.sum()
        rf = RandomForestClassifier(n_estimators=n_estimators, max_features="sqrt", min_samples_leaf=3, n_jobs=-1, random_state=random_seed, bootstrap=True)
        rf.fit(X, yt, sample_weight=sw)
        for p in te_ids:
            oof_scores[p] = float(rf.predict_proba(bags[p])[:, 1].mean())
        fold_y = [labels[p] for p in te_ids]; fold_s = [oof_scores[p] for p in te_ids]
        fold_auc = float(roc_auc_score(fold_y, fold_s)) if len(set(fold_y)) == 2 else float("nan")
        fold_rows.append({"fold": fold, "n_test": len(te_ids), "auc": fold_auc})
        logger.info("[classifier] fold %d/%d: n_test=%d auc=%.3f", fold + 1, cv_folds, len(te_ids), fold_auc)

    y_all = [labels[p] for p in patients]; s_all = [oof_scores[p] for p in patients]
    pred = [int(s >= 0.5) for s in s_all]
    result = {
        "n_patients": len(patients), "cv_folds": cv_folds,
        "out_of_fold_auc": float(roc_auc_score(y_all, s_all)) if len(set(y_all)) == 2 else float("nan"),
        "out_of_fold_accuracy": float(accuracy_score(y_all, pred)),
        "per_fold": fold_rows,
        "patient_scores": oof_scores,
    }
    logger.info("[classifier] out-of-fold AUC=%.3f accuracy=%.3f (n=%d)", result["out_of_fold_auc"], result["out_of_fold_accuracy"], len(patients))
    if out_path is not None:
        Path(out_path).write_text(json.dumps(result, indent=2))
    return result

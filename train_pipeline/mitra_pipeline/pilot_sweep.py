"""Hyperparameter sweep over DR/clustering configs, used once per embedding type
to pick a reasonable default before the real MITRA strategy grid runs.

Fits each DR once and reuses the reduced matrix across all cluster configs;
Laplacian/poly KernelPCA are excluded from this pilot grid (pathological on
dense kernels at pilot scale) though still available in the production grid.
"""

from __future__ import annotations

import logging

import hdbscan
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA, KernelPCA
from sklearn.metrics import silhouette_score
from sklearn.mixture import GaussianMixture
from tqdm import tqdm

logger = logging.getLogger(__name__)

_DEFAULT_PILOT_ROW = {
    "dr": "pca",
    "dr_param": str({"n_components": 50}),
    "cluster_method": "hdbscan",
    "cluster_param": str({"min_cluster_size": 10, "min_samples": 3}),
    "score": 0.5,
    "silhouette": 0.0,
    "purity": 0.5,
    "n_clusters": 5,
    "noise_ratio": 0.1,
}


def _fit_dr(dr_name: str, dr_params: dict, X: np.ndarray, random_seed: int) -> np.ndarray:
    if dr_name == "pca":
        n_comp = min(int(dr_params["n_components"]), X.shape[1], max(X.shape[0] - 1, 1))
        return PCA(n_components=n_comp, random_state=random_seed).fit_transform(X)
    if dr_name == "umap":
        import umap

        return umap.UMAP(n_neighbors=int(dr_params["n_neighbors"]), n_components=2, random_state=random_seed).fit_transform(X)
    if dr_name == "umap_pca":
        import umap

        n_pca = min(int(dr_params["pca_components"]), X.shape[1], max(X.shape[0] - 1, 1))
        X_pca = PCA(n_components=n_pca, random_state=random_seed).fit_transform(X)
        return umap.UMAP(n_neighbors=int(dr_params["n_neighbors"]), n_components=int(dr_params["n_components"]), random_state=random_seed).fit_transform(X_pca)
    if dr_name == "kpca_cosine":
        n_comp = min(int(dr_params.get("n_components", 2)), X.shape[1], max(X.shape[0] - 1, 1))
        return KernelPCA(n_components=n_comp, kernel="cosine", eigen_solver="randomized", random_state=random_seed).fit_transform(X)
    if dr_name == "kpca_rbf":
        n_comp = min(int(dr_params.get("n_components", 2)), X.shape[1], max(X.shape[0] - 1, 1))
        return KernelPCA(n_components=n_comp, kernel="rbf", gamma=dr_params.get("gamma"), eigen_solver="randomized", random_state=random_seed).fit_transform(X)
    raise ValueError(f"unsupported pilot DR: {dr_name}")


def _cluster(cl_name: str, cl_params: dict, X_reduced: np.ndarray, random_seed: int) -> np.ndarray:
    if cl_name == "hdbscan":
        return hdbscan.HDBSCAN(min_cluster_size=int(cl_params["min_cluster_size"]), min_samples=int(cl_params["min_samples"])).fit_predict(X_reduced)
    if cl_name == "gmm":
        best_bic, best_labels = np.inf, np.zeros(len(X_reduced), dtype=int)
        for n_comp in range(int(cl_params.get("min_components", 2)), int(cl_params["max_components"]) + 1, max(1, int(cl_params.get("step", 1)))):
            gmm = GaussianMixture(
                n_components=n_comp,
                covariance_type=cl_params["covariance_type"],
                reg_covar=1e-5,
                n_init=2,
                max_iter=200,
                tol=1e-3,
                init_params="random_from_data",
                random_state=random_seed,
            )
            gmm.fit(X_reduced)
            bic = gmm.bic(X_reduced)
            if bic < best_bic:
                best_bic, best_labels = bic, gmm.predict(X_reduced)
        return best_labels
    raise ValueError(f"unsupported pilot clusterer: {cl_name}")


def pilot_sweep_enhanced(
    embedding_type: str,
    patient_cache: dict,
    train_patients: list[str],
    n_pilot: int = 20,
    max_tiles: int = 4000,
    random_seed: int = 42,
    cluster_families: tuple[str, ...] | None = None,
) -> tuple[pd.DataFrame, dict]:
    pilot_patients = [p for p in train_patients if p in patient_cache][:n_pilot]
    if len(pilot_patients) < 2:
        pilot_patients = sorted(patient_cache.keys())[:n_pilot]

    all_embeddings, all_labels = [], []
    for patient_id in pilot_patients:
        if patient_id not in patient_cache:
            continue
        emb, label_arr, aug = patient_cache[patient_id]
        emb = np.asarray(emb) if emb is not None else None
        if emb is None or emb.ndim != 2 or len(emb) == 0:
            continue
        label = int(np.asarray(label_arr).reshape(-1)[0]) if len(np.asarray(label_arr)) else 0
        if aug is not None and len(np.asarray(aug)) == len(emb):
            original = np.asarray(aug).astype(str) == "original"
            if np.any(original):
                emb = emb[original]
        all_embeddings.append(emb.astype(np.float32, copy=False))
        all_labels.extend([label] * len(emb))

    if not all_embeddings:
        return pd.DataFrame([_DEFAULT_PILOT_ROW]), {}

    X = np.vstack(all_embeddings)
    y = np.asarray(all_labels, dtype=int)
    if len(X) > max_tiles:
        rng = np.random.default_rng(random_seed)
        idx = rng.choice(len(X), size=max_tiles, replace=False)
        X, y = X[idx], y[idx]
    logger.info("[pilot_sweep_enhanced] matrix X=%s (n_pilot=%d, max_tiles=%d)", X.shape, len(pilot_patients), max_tiles)

    dr_grid = (
        [("pca", {"n_components": n}) for n in (50, 100, 200)]
        + [("umap", {"n_neighbors": n}) for n in (15, 30, 50)]
        + [("umap_pca", {"n_neighbors": n, "pca_components": p, "n_components": 2}) for n in (15, 30) for p in (50, 100)]
        + [("kpca_cosine", {"n_components": n}) for n in (2, 3, 5)]
        + [("kpca_rbf", {"n_components": n, "gamma": g}) for n in (2, 3, 5) for g in (0.1, 1.0)]
    )
    cluster_grid = [("hdbscan", {"min_cluster_size": m, "min_samples": s}) for m in (5, 10, 20) for s in (1, 3, 5)] + [
        ("gmm", {"max_components": c, "covariance_type": t}) for c in (5, 10) for t in ("diag", "full")
    ]

    results = []
    if cluster_families is not None:
        cluster_grid = [c for c in cluster_grid if c[0] in cluster_families]
    progress = tqdm(total=len(dr_grid) * len(cluster_grid), desc=f"pilot sweep ({embedding_type})", dynamic_ncols=True)

    for dr_name, dr_params in dr_grid:
        try:
            X_reduced = _fit_dr(dr_name, dr_params, X, random_seed)
        except Exception as exc:
            logger.warning("DR failed: %s %s: %s", dr_name, dr_params, exc)
            progress.update(len(cluster_grid))
            continue

        for cluster_name, cluster_params in cluster_grid:
            try:
                cluster_labels = np.asarray(_cluster(cluster_name, cluster_params, X_reduced, random_seed))
                unique_clusters = np.unique(cluster_labels[cluster_labels != -1])
                n_clusters = int(len(unique_clusters))
                noise_ratio = float(np.mean(cluster_labels == -1)) if -1 in cluster_labels else 0.0

                sil_score = 0.0
                if 2 <= n_clusters < len(X_reduced) - 1:
                    non_noise = cluster_labels != -1
                    if int(np.sum(non_noise)) > n_clusters:
                        sil_score = float(silhouette_score(X_reduced[non_noise], cluster_labels[non_noise]))

                purity = 0.0  # TP53-label purity used to be 30% of this score; removed so the cluster configuration is chosen without labels
                quality_score = 0.3 * sil_score + 0.2 * min(1.0, n_clusters / 10.0) + 0.2 * (1.0 - noise_ratio)
                results.append(
                    {
                        "dr": dr_name,
                        "dr_param": str(dr_params),
                        "cluster_method": cluster_name,
                        "cluster_param": str(cluster_params),
                        "score": quality_score,
                        "silhouette": sil_score,
                        "purity": purity,
                        "n_clusters": n_clusters,
                        "noise_ratio": noise_ratio,
                    }
                )
            except Exception as exc:
                logger.warning("cluster failed: %s/%s: %s", dr_name, cluster_name, exc)
            finally:
                progress.update(1)

        del X_reduced

    progress.close()

    if not results:
        return pd.DataFrame([_DEFAULT_PILOT_ROW]), {}

    pilot_df = pd.DataFrame(results)
    best = pilot_df.iloc[pilot_df["score"].idxmax()]

    coefs = {}
    try:
        from sklearn.linear_model import LinearRegression

        feature_cols = ["silhouette", "purity", "n_clusters", "noise_ratio"]
        reg = LinearRegression().fit(pilot_df[feature_cols].values, pilot_df["score"].values)
        coefs = dict(zip(feature_cols, reg.coef_))
    except Exception:
        pass

    logger.info("[pilot_sweep_enhanced] best config: DR=%s, cluster=%s", best["dr"], best["cluster_method"])
    logger.info(
        "[pilot_sweep_enhanced] quality score: %.4f (sil=%.3f, purity=%.3f, clusters=%d, noise=%.3f)",
        best["score"],
        best["silhouette"],
        best["purity"],
        best["n_clusters"],
        best["noise_ratio"],
    )
    return pilot_df, coefs

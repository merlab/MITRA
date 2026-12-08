"""Applies the (dimension-reduction, clustering) config the pilot sweep chose to a patient's FULL tile
bag (the sweep itself only looks at a pilot subset of patients/tiles). Trimmed to the 5 DR methods and
2 clustering methods the pilot sweep grid can select between (pilot_sweep.py); deduplication guards
against near-identical tiles (e.g. adjacent, near-overlapping crops) destabilizing DR/clustering."""
from __future__ import annotations

import hdbscan
import numpy as np
from sklearn.decomposition import KernelPCA
from sklearn.mixture import GaussianMixture
from sklearn.neighbors import NearestNeighbors

from .gpu_ops import gpu_pca_fit_transform, gpu_umap_fit_transform


def deduplicate_embeddings(embeddings: np.ndarray, distance_threshold: float = 1e-6):
    """Remove near-duplicate embeddings. Returns (unique_embeddings, unique_indices, duplicate_map),
    where duplicate_map maps a dropped index to the representative index it was merged into."""
    if embeddings is None or embeddings.ndim != 2 or len(embeddings) == 0:
        return embeddings if embeddings is not None else np.array([]), np.array([], dtype=int), {}
    n = embeddings.shape[0]
    if n <= 1:
        return embeddings, np.arange(n), {}
    neighbors = NearestNeighbors(n_neighbors=min(10, n), metric="euclidean").fit(embeddings)
    distances, indices_nn = neighbors.kneighbors(embeddings)
    keep_mask = np.ones(n, dtype=bool)
    duplicate_map = {}
    for i in range(n):
        if not keep_mask[i]:
            continue
        for j, dist in zip(indices_nn[i, 1:], distances[i, 1:]):
            if dist < distance_threshold and keep_mask[j]:
                keep_mask[j] = False
                duplicate_map[j] = i
    unique_indices = np.where(keep_mask)[0]
    return embeddings[unique_indices], unique_indices, duplicate_map


def _reduce(dr_method: str, dr_params: dict, embeddings: np.ndarray, n: int, random_seed: int) -> np.ndarray:
    if dr_method == "pca":
        n_comp = min(dr_params.get("n_components", 50), max(n - 1, 1), embeddings.shape[1])
        return gpu_pca_fit_transform(embeddings, n_components=n_comp, random_state=random_seed)
    if dr_method == "umap":
        n_neighbors = min(dr_params.get("n_neighbors", 15), max(n - 1, 2))
        return gpu_umap_fit_transform(embeddings, n_components=dr_params.get("n_components", 2), n_neighbors=n_neighbors, random_state=random_seed,
                                       min_dist=dr_params.get("min_dist", 0.1), spread=dr_params.get("spread", 1.0))
    if dr_method == "umap_pca":
        n_neighbors = min(dr_params.get("n_neighbors", 15), max(n - 1, 2))
        pca_components = min(dr_params.get("pca_components", 50), embeddings.shape[1], max(n - 1, 1))
        pre_reduced = gpu_pca_fit_transform(embeddings, n_components=pca_components, random_state=random_seed)
        return gpu_umap_fit_transform(pre_reduced, n_components=dr_params.get("n_components", 2), n_neighbors=n_neighbors, random_state=random_seed,
                                       min_dist=dr_params.get("min_dist", 0.1), spread=dr_params.get("spread", 1.0))
    if dr_method in ("kpca_cosine", "kpca_rbf"):
        n_comp = min(dr_params.get("n_components", 4), max(n - 1, 1), embeddings.shape[1])
        kernel = "cosine" if dr_method == "kpca_cosine" else "rbf"
        reducer = KernelPCA(n_components=n_comp, kernel=kernel, gamma=dr_params.get("gamma"), eigen_solver=dr_params.get("eigen_solver", "auto"), random_state=random_seed)
        return reducer.fit_transform(embeddings)
    raise ValueError(f"unsupported DR method: {dr_method!r} (the pilot sweep only picks pca/umap/umap_pca/kpca_cosine/kpca_rbf)")


def _cluster(cluster_cfg: dict, reduced: np.ndarray, n: int, random_seed: int) -> np.ndarray:
    method = cluster_cfg.get("method", "hdbscan")
    params = cluster_cfg.get("params", {})
    if method == "hdbscan":
        clusterer = hdbscan.HDBSCAN(min_cluster_size=params.get("min_cluster_size", 5), min_samples=params.get("min_samples", 5),
                                     cluster_selection_epsilon=params.get("epsilon", 0.0), cluster_selection_method="eom", prediction_data=True)
        return clusterer.fit_predict(reduced)
    if method == "gmm":
        upper = min(params.get("max_components", 8), max(2, n - 1))
        lower = min(params.get("min_components", 2), upper)
        best_gmm, best_bic = None, np.inf
        for n_comp in range(lower, upper + 1):
            try:
                gmm = GaussianMixture(n_components=n_comp, covariance_type=params.get("covariance_type", "full"), reg_covar=params.get("reg_covar", 1e-5),
                                       n_init=params.get("n_init", 5), max_iter=params.get("max_iter", 300), tol=params.get("tol", 1e-3),
                                       init_params=params.get("init_params", "random_from_data"), random_state=random_seed)
                gmm.fit(reduced)
                bic = gmm.bic(reduced)
                if bic < best_bic:
                    best_bic, best_gmm = bic, gmm
            except Exception:
                continue
        return np.zeros(n, dtype=int) if best_gmm is None else best_gmm.predict(reduced)
    raise ValueError(f"unsupported cluster method: {method}")


def dr_and_cluster(embeddings: np.ndarray, dr_method: str, dr_params: dict, cluster_cfg: dict | None = None, random_seed: int = 42):
    """Reduce dimensionality and cluster a patient's full tile bag. Returns (full_reduced, labels_full), both
    aligned row-for-row with `embeddings`. Label -1 from HDBSCAN means "noise" (not assigned to any cluster)."""
    if embeddings is None or embeddings.ndim != 2:
        return np.array([]), np.array([], dtype=int)
    n_original = embeddings.shape[0]
    if n_original == 0:
        return np.array([]).reshape(0, 2), np.array([], dtype=int)
    if n_original <= 2:
        return embeddings.copy(), np.zeros(n_original, dtype=int)

    unique_embeddings, unique_indices, duplicate_map = deduplicate_embeddings(embeddings, distance_threshold=1e-6)
    n = len(unique_embeddings)
    if n <= 2:
        return embeddings.copy(), np.zeros(n_original, dtype=int)

    rng = np.random.default_rng(random_seed)
    jitter_scale = 1e-8 * np.std(unique_embeddings)
    jittered = unique_embeddings + rng.normal(0, jitter_scale, unique_embeddings.shape)
    reduced = _reduce(dr_method, dr_params, jittered, n, random_seed)

    cluster_cfg = cluster_cfg or {"method": "hdbscan", "params": {"min_cluster_size": 5, "min_samples": 5, "epsilon": 0.0}}
    labels_unique = _cluster(cluster_cfg, reduced, n, random_seed)

    full_reduced = np.zeros((n_original, reduced.shape[1]))
    labels_full = np.zeros(n_original, dtype=int)
    for new_idx, orig_idx in enumerate(unique_indices):
        full_reduced[orig_idx] = reduced[new_idx]
        labels_full[orig_idx] = labels_unique[new_idx]
    for dup_idx, rep_idx in duplicate_map.items():
        matches = np.where(unique_indices == rep_idx)[0]
        if len(matches) == 0:
            full_reduced[dup_idx] = reduced[0] if len(reduced) > 0 else np.zeros(reduced.shape[1])
            labels_full[dup_idx] = 0
            continue
        rep_new_idx = matches[0]
        full_reduced[dup_idx] = reduced[rep_new_idx]
        labels_full[dup_idx] = labels_unique[rep_new_idx]
    return full_reduced, labels_full

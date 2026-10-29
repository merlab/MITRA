"""Dimensionality-reduction and clustering primitives, GPU-accelerated via cuML when
available and falling back to scikit-learn/umap-learn on CPU otherwise. Every function
here is safe to call on a machine with no RAPIDS install.
"""

from __future__ import annotations

import warnings

import numpy as np
import torch
import umap
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler

from .backend import cuda_available, get_torch_device

try:
    from cuml.decomposition import PCA as cuPCA
    from cuml.manifold import TSNE as cuTSNE
    from cuml.manifold import UMAP as cuUMAP
    from cuml.mixture import GaussianMixture as cuGaussianMixture
    from cuml.preprocessing import StandardScaler as cuStandardScaler

    HAS_CUML = True
except ImportError:
    cuPCA = cuTSNE = cuUMAP = cuGaussianMixture = cuStandardScaler = None
    HAS_CUML = False

_CPU_WARNED: set[str] = set()


def _to_numpy(arr) -> np.ndarray:
    if hasattr(arr, "get"):
        arr = arr.get()
    return np.asarray(arr, dtype=np.float32)


def _warn_cpu_once(kind: str) -> None:
    if kind in _CPU_WARNED or not cuda_available():
        return
    _CPU_WARNED.add(kind)
    if not HAS_CUML:
        warnings.warn(f"{kind}: cuML not installed, using CPU fallback while a GPU is available.")


def gpu_standard_scale(X, prefer_gpu: bool = True) -> np.ndarray:
    X = np.asarray(X, dtype=np.float32)
    if prefer_gpu and HAS_CUML and cuda_available():
        return _to_numpy(cuStandardScaler().fit_transform(X))
    if prefer_gpu and cuda_available():
        device = get_torch_device()
        t = torch.as_tensor(X, device=device, dtype=torch.float32)
        mean = t.mean(dim=0, keepdim=True)
        std = t.std(dim=0, unbiased=False, keepdim=True).clamp_min(1e-8)
        return (t - mean).div(std).cpu().numpy()
    return StandardScaler().fit_transform(X)


def gpu_pca_fit_transform(X, n_components: int, random_state: int = 42, prefer_gpu: bool = True) -> np.ndarray:
    X = np.asarray(X, dtype=np.float32)
    n_components = int(min(n_components, X.shape[0], X.shape[1]))
    if n_components < 1:
        return X[:, :0]
    if prefer_gpu and HAS_CUML and cuda_available():
        return _to_numpy(cuPCA(n_components=n_components, random_state=random_state).fit_transform(X))
    if prefer_gpu and cuda_available():
        device = get_torch_device()
        t = torch.as_tensor(X, device=device, dtype=torch.float32)
        t = t - t.mean(dim=0, keepdim=True)
        _, _, vh = torch.linalg.svd(t, full_matrices=False)
        return torch.matmul(t, vh[:n_components].T).cpu().numpy()
    return PCA(n_components=n_components, random_state=random_state).fit_transform(X)


def gpu_umap_fit_transform(
    X,
    n_components: int = 2,
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    spread: float = 1.0,
    random_state: int = 42,
    prefer_gpu: bool = True,
) -> np.ndarray:
    X = np.asarray(X, dtype=np.float32)
    n_neighbors = int(min(max(n_neighbors, 2), max(X.shape[0] - 1, 2)))
    if prefer_gpu and HAS_CUML and cuda_available():
        return _to_numpy(
            cuUMAP(
                n_components=n_components,
                n_neighbors=n_neighbors,
                min_dist=min_dist,
                spread=spread,
                random_state=random_state,
            ).fit_transform(X)
        )
    _warn_cpu_once("UMAP")
    return umap.UMAP(
        n_components=n_components,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        random_state=random_state,
    ).fit_transform(X)


def gpu_tsne_fit_transform(
    X,
    n_components: int = 2,
    perplexity: float = 30.0,
    random_state: int = 42,
    init: str = "pca",
    learning_rate: str | float = "auto",
    prefer_gpu: bool = True,
) -> np.ndarray:
    X = np.asarray(X, dtype=np.float32)
    perp = float(min(perplexity, max((X.shape[0] - 1) / 3, 1)))
    if prefer_gpu and HAS_CUML and cuda_available():
        return _to_numpy(cuTSNE(n_components=n_components, perplexity=perp, random_state=random_state).fit_transform(X))
    _warn_cpu_once("t-SNE")
    return TSNE(
        n_components=n_components,
        perplexity=perp,
        random_state=random_state,
        init=init,
        learning_rate=learning_rate,
    ).fit_transform(X)


def gpu_gmm_select_by_bic(
    X,
    min_components: int,
    max_components: int,
    covariance_type: str = "diag",
    random_state: int = 42,
    reg_covar: float = 1e-5,
    n_init: int = 5,
    max_iter: int = 300,
    prefer_gpu: bool = True,
):
    X = np.asarray(X, dtype=np.float32)
    best_gmm, best_bic = None, float("inf")
    for n in range(int(min_components), int(max_components) + 1):
        try:
            if prefer_gpu and HAS_CUML and cuda_available():
                gmm = cuGaussianMixture(
                    n_components=n,
                    covariance_type=covariance_type,
                    random_state=random_state,
                    max_iter=max_iter,
                )
                gmm.fit(X)
                bic = float(gmm.bic(X))
            else:
                gmm = GaussianMixture(
                    n_components=n,
                    covariance_type=covariance_type,
                    random_state=random_state,
                    reg_covar=reg_covar,
                    n_init=n_init,
                    max_iter=max_iter,
                )
                gmm.fit(X)
                bic = float(gmm.bic(X))
            if bic < best_bic:
                best_bic, best_gmm = bic, gmm
        except Exception:
            continue
    if best_gmm is None:
        return np.zeros(X.shape[0], dtype=int), None
    if prefer_gpu and HAS_CUML and cuda_available():
        return _to_numpy(best_gmm.predict(X)).astype(int), best_gmm
    return best_gmm.predict(X).astype(int), best_gmm


def gpu_gmm_fit_predict(X, n_components: int, covariance_type: str = "full", random_state: int = 42, prefer_gpu: bool = True):
    X = np.asarray(X, dtype=np.float32)
    if prefer_gpu and HAS_CUML and cuda_available():
        model = cuGaussianMixture(
            n_components=n_components, covariance_type=covariance_type, random_state=random_state
        )
        model.fit(X)
        return _to_numpy(model.predict(X)).astype(int), model
    _warn_cpu_once("GMM")
    model = GaussianMixture(n_components=n_components, covariance_type=covariance_type, random_state=random_state)
    model.fit(X)
    return model.predict(X).astype(int), model

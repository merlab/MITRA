"""Tile selection, given a trained ranker and (for the hybrid strategy) a clustering of the patient's
tile bag. Two strategies:

  ranker_only  top-K% of the bag by the ranker's whole-bag attention. No clustering.
  hybrid       ranker_fraction of the bag by the ranker, the REST of the budget by clustering:
               `cluster_pick` chooses how -- diverse (spread across each cluster's centre-to-edge
               range, round-robin over clusters), centroid (nearest each cluster's centre first),
               outlier (density-noise tiles first, then farthest-from-centre), or balanced (an equal
               quota per cluster, highest-ranked tiles first inside it).

This is a trimmed version of LIMIT's selection code: the tissue/atypia priors and the adaptive
per-slide budget are research-only additions, not included here (every released result used a FIXED
per-slide budget with no prior), and the facility-location coreset strategies aren't included since
LIMIT does not ship with them.
"""
from __future__ import annotations

import numpy as np
import torch

TILE_SCORER_WINDOW = 512


def compute_ssl_attention_scores(embeddings, ssl_model, device=None, window: int | None = None, random_seed: int = 42) -> np.ndarray:
    """Whole-bag attention when the bag fits in one window (used by ranker_only); otherwise the bag is
    scored in windows of the ranker's training size and the per-window log-ratio-to-uniform log(a_i * W)
    is averaged over 2 random permutations, giving a scale-free score comparable across window positions."""
    embeddings = np.asarray(embeddings)
    if embeddings.ndim != 2 or len(embeddings) == 0:
        return np.array([], dtype=np.float32)
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ssl_model.eval()
    n = len(embeddings)
    window = int(window or TILE_SCORER_WINDOW)
    if n <= window:
        with torch.no_grad():
            bag = torch.as_tensor(embeddings, dtype=torch.float32, device=device).unsqueeze(0)
            mask = torch.ones((1, n), dtype=torch.bool, device=device)
            _, attn = ssl_model(bag, mask=mask)
            a = np.clip(attn.squeeze(0).detach().cpu().numpy().reshape(-1), 1e-12, None)
        return np.log(a * n).astype(np.float32)

    acc = np.zeros(n, dtype=np.float64); cnt = np.zeros(n, dtype=np.float64)
    rng = np.random.default_rng(random_seed)
    for _ in range(2):
        order = rng.permutation(n)
        for s in range(0, n, window):
            idx = order[s:s + window]
            if len(idx) < 2:
                continue
            with torch.no_grad():
                bag = torch.as_tensor(embeddings[idx], dtype=torch.float32, device=device).unsqueeze(0)
                mask = torch.ones((1, len(idx)), dtype=torch.bool, device=device)
                _, attn = ssl_model(bag, mask=mask)
                a = np.clip(attn.squeeze(0).detach().cpu().numpy().reshape(-1), 1e-12, None)
            acc[idx] += np.log(a * len(idx)); cnt[idx] += 1.0
    cnt[cnt == 0] = 1.0
    return (acc / cnt).astype(np.float32)


def whole_bag_attention(embeddings, ssl_model, device=None) -> np.ndarray:
    """A single softmax over the whole bag (what ranker_only actually uses to select -- cheap, one
    forward pass; ties for accuracy with the windowed score above under every evaluation LIMIT ran)."""
    embeddings = np.asarray(embeddings, dtype=np.float32)
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ssl_model.eval()
    with torch.no_grad():
        bag = torch.as_tensor(embeddings, device=device).unsqueeze(0)
        _, attn = ssl_model(bag)
    return attn[0].float().cpu().numpy()


def select_ranker_only(embeddings, ssl_model, fraction: float, device=None) -> np.ndarray:
    """Top `fraction` of tiles by whole-bag ranker attention. Sorted ascending indices into `embeddings`."""
    n = len(embeddings)
    k = max(1, int(round(fraction * n)))
    scores = whole_bag_attention(embeddings, ssl_model, device=device)
    return np.sort(np.argsort(-scores)[:k])


def _compute_cluster_orders(embeddings, cluster_labels, descending: bool = False) -> list[list[int]]:
    """Per-cluster tile order, nearest-to-centroid first (or farthest, if descending). Every valid
    cluster is kept -- excluding small clusters would structurally drop rare tissue subpopulations."""
    cluster_labels = np.asarray(cluster_labels)
    valid_clusters = np.unique(cluster_labels[cluster_labels != -1])
    if len(valid_clusters) == 0:
        return []
    cluster_sizes = {c: int(np.sum(cluster_labels == c)) for c in valid_clusters}
    ordered_clusters = sorted(valid_clusters, key=lambda c: cluster_sizes[c], reverse=True)
    cluster_orders = []
    for cluster_id in ordered_clusters:
        idx = np.where(cluster_labels == cluster_id)[0]
        if idx.size == 0:
            continue
        centroid = np.mean(embeddings[idx], axis=0)
        distances = np.linalg.norm(embeddings[idx] - centroid, axis=1)
        order = idx[np.argsort(distances)]
        cluster_orders.append((order[::-1] if descending else order).tolist())
    return cluster_orders


def _round_robin_pick(cluster_orders: list[list[int]], quota: int, excluded: set | None = None) -> list[int]:
    excluded = set() if excluded is None else set(excluded)
    selected: list[int] = []
    if quota <= 0:
        return selected
    while len(selected) < quota and any(cluster_orders):
        progressed = False
        for order in cluster_orders:
            while order and order[0] in excluded:
                order.pop(0)
            if not order:
                continue
            candidate = order.pop(0)
            excluded.add(candidate); selected.append(candidate); progressed = True
            if len(selected) >= quota:
                break
        if not progressed:
            break
    return selected


def select_hybrid(embeddings, cluster_labels, ssl_model, tile_budget: float, ranker_fraction: float | None = None,
                   cluster_pick: str = "diverse", device=None, random_seed: int = 42) -> np.ndarray:
    """`ranker_fraction` of the bag (default: tile_budget / 2, LIMIT as originally specified) goes to the
    ranker's top-scored tiles (windowed attention, so it matches the ranker's training bag size); the rest
    of `tile_budget` is filled from `cluster_labels` by `cluster_pick`. Sorted ascending indices."""
    embeddings = np.asarray(embeddings)
    n_tiles = len(embeddings)
    if n_tiles == 0:
        return np.array([], dtype=np.int64)
    ranker_fraction = tile_budget / 2.0 if ranker_fraction is None else ranker_fraction
    if ranker_fraction > tile_budget + 1e-9:
        raise ValueError(f"ranker_fraction ({ranker_fraction}) must be <= tile_budget ({tile_budget})")

    rank_scores = compute_ssl_attention_scores(embeddings, ssl_model, device=device, random_seed=random_seed)
    max_total = max(1, int(np.floor(tile_budget * n_tiles)))
    selected: set[int] = set()
    att_quota = min(max_total, int(round(ranker_fraction * n_tiles)))
    if att_quota > 0 and rank_scores.size:
        selected.update(np.argsort(-rank_scores)[:att_quota].tolist())

    remaining_budget = max_total - len(selected)
    if remaining_budget > 0:
        retained_orders = _compute_cluster_orders(embeddings, cluster_labels, descending=False)
        if cluster_pick == "diverse" or cluster_pick == "balanced":
            picked = _round_robin_pick([list(o) for o in retained_orders], remaining_budget, excluded=selected)
        elif cluster_pick == "centroid":
            merged = [i for order in retained_orders for i in order if i not in selected]
            picked = merged[:remaining_budget]
        elif cluster_pick == "outlier":
            retained_outlier_orders = _compute_cluster_orders(embeddings, cluster_labels, descending=True)
            noise = [int(i) for i in np.where(np.asarray(cluster_labels) == -1)[0] if i not in selected]
            if noise:
                gcent = np.mean(embeddings, axis=0)
                noise.sort(key=lambda i: -float(np.linalg.norm(embeddings[i] - gcent)))
            picked = noise[:remaining_budget]
            if len(picked) < remaining_budget:
                merged = [i for order in retained_outlier_orders for i in order if i not in (selected | set(picked))]
                picked = picked + merged[:remaining_budget - len(picked)]
        else:
            raise ValueError(f"unknown cluster_pick {cluster_pick!r}; choose diverse, centroid, outlier or balanced")
        selected.update(picked)

    if len(selected) < max_total and rank_scores.size:
        remaining = [i for i in np.argsort(-rank_scores) if i not in selected]
        selected.update(remaining[:max_total - len(selected)])
    return np.array(sorted(selected), dtype=np.int64)

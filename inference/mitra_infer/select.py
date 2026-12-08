"""MITRA ranker-only tile selection: top-K% of a slide's tiles by the self-supervised ranker's whole-bag
attention. No clustering, no label of any kind -- a single forward pass through the shipped ranker
checkpoint. This is MITRA's best-performing, cheapest setup (see the top-level README)."""
from __future__ import annotations

import numpy as np
import torch

from .ssl_selector import SSLAttentionSelector

EMBEDDING_DIMS = {"uni": 1536, "virchow": 2560}


def load_ranker(embedding: str, checkpoint_path: str, device=None) -> SSLAttentionSelector:
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    state = torch.load(checkpoint_path, map_location=device)
    model = SSLAttentionSelector(input_dim=EMBEDDING_DIMS[embedding]).to(device)
    model.load_state_dict(state)
    model.eval()
    return model


def select_ranker_only(embeddings: np.ndarray, ranker: SSLAttentionSelector, tile_budget: float = 0.40, device=None) -> tuple[np.ndarray, np.ndarray]:
    """Returns (idx, scores): idx is the sorted ascending indices of the top `tile_budget` fraction of
    tiles by whole-bag attention; scores is the raw per-tile attention weight for every tile in
    `embeddings` (same order), which the caller can use for an interpretability overlay (see
    `visualize.render_overlay`) even for tiles that were not selected."""
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    embeddings = np.asarray(embeddings, dtype=np.float32)
    n = len(embeddings)
    k = max(1, int(round(tile_budget * n)))
    with torch.no_grad():
        bag = torch.as_tensor(embeddings, device=device).unsqueeze(0)
        _, attn = ranker(bag)
    scores = attn[0].float().cpu().numpy()
    idx = np.sort(np.argsort(-scores)[:k])
    return idx, scores

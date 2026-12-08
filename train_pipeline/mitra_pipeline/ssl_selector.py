"""The unsupervised, patient-ID-contrastive tile-attention selector: MITRA's
original scorer. Trained with no TP53 label anywhere in its loss (see
selection/teacher_training.py's train_ssl_hybrid_selector) -- two tile-set
"views" of the same patient (original tiles vs. augmented tiles) are pulled
together in embedding space via NT-Xent while an attention-entropy term keeps
the bag pooling from collapsing onto a handful of tiles. This is a leaf
nn.Module, same layering rule as models/attention_scorer.py: no dependency on
any training loop.
"""

from __future__ import annotations

import torch
import torch.nn.functional as F
from torch import nn


class SSLAttentionSelector(nn.Module):
    def __init__(self, input_dim: int, hidden_dim: int = 256, dropout: float = 0.15):
        super().__init__()
        self.input_proj = nn.Linear(input_dim, hidden_dim)
        self.norm = nn.LayerNorm(hidden_dim)
        self.encoder = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.attn_v = nn.Linear(hidden_dim, hidden_dim // 2)
        self.attn_u = nn.Linear(hidden_dim, hidden_dim // 2)
        self.attn_w = nn.Linear(hidden_dim // 2, 1)
        self.proj_head = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, hidden_dim),
        )

    def forward(self, tiles: torch.Tensor, mask: torch.Tensor | None = None) -> tuple[torch.Tensor, torch.Tensor]:
        """Returns (l2-normalized bag embedding, per-tile attention weights).
        Gated attention (Ilse et al.): tanh branch for magnitude, sigmoid
        branch as a soft gate, same mechanism models/mil.py's AdvancedMILModel
        uses for its own pooling."""
        h = self.norm(self.input_proj(tiles))
        h = self.encoder(h)

        a_v = torch.tanh(self.attn_v(h))
        a_u = torch.sigmoid(self.attn_u(h))
        scores = self.attn_w(a_v * a_u)

        if mask is not None:
            mask = mask.unsqueeze(-1) if mask.ndim == 2 else mask
            scores = scores.masked_fill(~mask, float("-inf"))

        attn = torch.softmax(scores, dim=1)
        attn = torch.nan_to_num(attn, nan=0.0)
        bag = (attn * h).sum(dim=1)
        z = F.normalize(self.proj_head(bag), p=2, dim=1)
        return z, attn.squeeze(-1)

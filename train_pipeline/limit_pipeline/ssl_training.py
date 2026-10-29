"""LIMIT's self-supervised, patient-ID-contrastive tile ranker: trained with NO label anywhere in its
loss. Two "views" per patient -- original tiles vs. augmented tiles (or, with no augmentation available,
the same tiles with a small amount of Gaussian jitter) -- are pulled together in embedding space via
NT-Xent contrastive learning (patient identity is the only supervisory signal), while an attention-entropy
term keeps the bag pooling from collapsing onto a handful of tiles."""
from __future__ import annotations

import logging
import os
import random

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch import optim
from torch.optim.lr_scheduler import CosineAnnealingLR

from .backend import get_torch_device
from .ssl_selector import SSLAttentionSelector

logger = logging.getLogger(__name__)


def init_weights(module: nn.Module) -> None:
    if isinstance(module, nn.Linear):
        nn.init.xavier_uniform_(module.weight)
        if module.bias is not None:
            nn.init.constant_(module.bias, 0)


def _sample_ssl_bag_views(patient_cache: dict, patient_ids, max_tiles: int = 256) -> list[tuple]:
    """Two "views" per patient: original tiles vs. augmented tiles (the positive pair NT-Xent pulls
    together). If a patient has no augmented tiles, both views are drawn from the originals (with
    independent Gaussian jitter), which still gives the contrastive loss a well-defined positive pair."""
    views = []
    for pid in patient_ids:
        if pid not in patient_cache:
            continue
        embeds, aug_types = patient_cache[pid]
        embeds = np.asarray(embeds)
        if embeds.ndim != 2 or len(embeds) < 2:
            continue
        aug_types = np.asarray(aug_types) if aug_types is not None else np.array(["original"] * len(embeds))
        original_idx = np.where(aug_types == "original")[0]
        aug_idx = np.where(aug_types != "original")[0]
        if len(original_idx) == 0:
            original_idx = np.arange(len(embeds))
        if len(aug_idx) == 0:
            aug_idx = np.arange(len(embeds))
        n1, n2 = min(max_tiles, len(original_idx)), min(max_tiles, len(aug_idx))
        sel1 = np.random.choice(original_idx, size=max(1, n1), replace=False)
        sel2 = np.random.choice(aug_idx, size=max(1, n2), replace=False)
        v1 = embeds[sel1].astype(np.float32) + np.random.normal(0.0, 1e-3, size=embeds[sel1].shape).astype(np.float32)
        v2 = embeds[sel2].astype(np.float32) + np.random.normal(0.0, 1e-3, size=embeds[sel2].shape).astype(np.float32)
        views.append((pid, v1, v2))
    return views


def _nt_xent_loss(z1: torch.Tensor, z2: torch.Tensor, temperature: float = 0.2) -> torch.Tensor:
    """Normalized temperature-scaled cross entropy (SimCLR): each patient's two bag embeddings are the
    positive pair, every other patient in the batch is a negative."""
    z = torch.cat([z1, z2], dim=0)
    sim = torch.matmul(z, z.T) / temperature
    n = z1.shape[0]
    mask = torch.eye(2 * n, device=z.device, dtype=torch.bool)
    sim = sim.masked_fill(mask, -1e9)
    positives = torch.cat([torch.diag(sim, n), torch.diag(sim, -n)], dim=0)
    denom = torch.logsumexp(sim, dim=1)
    return (-positives + denom).mean()


def _attention_entropy_reg(attn_weights: torch.Tensor, target_entropy: float = 0.55) -> torch.Tensor:
    """Pulls the bag's normalized attention entropy toward target_entropy, away from both extremes:
    entropy near 0 means the pooling collapsed onto a single tile, near 1 means attention is uniform."""
    eps = 1e-8
    p = torch.clamp(attn_weights, min=eps)
    entropy = -(p * torch.log(p)).sum(dim=1)
    max_entropy = torch.log(torch.tensor(attn_weights.shape[1], device=attn_weights.device, dtype=attn_weights.dtype))
    normalized_entropy = entropy / torch.clamp(max_entropy, min=eps)
    return ((normalized_entropy - target_entropy) ** 2).mean()


def train_ssl_ranker(
    embedding_type: str,
    patient_cache: dict,          # {patient_id: (tile_embeddings [n_tiles, dim], aug_types [n_tiles] or None)}
    patient_splits: dict,         # {"train": [...], "val": [...]}
    embedding_dim: int,
    num_epochs: int = 25,
    patience: int = 6,
    lr: float = 3e-4,
    weight_decay: float = 1e-4,
    batch_patients: int = 8,
    max_tiles: int = 256,
    lambda_1: float = 1.0,        # bag-consistency weight
    lambda_2: float = 1.0,        # NT-Xent contrastive weight
    lambda_3: float = 0.08,       # attention-entropy weight
    checkpoint_path: str | None = None,
    random_seed: int = 42,
):
    """Trains SSLAttentionSelector with no label anywhere in the loss: total = lambda_1*bag_consistency
    (MSE between a patient's two bag embeddings) + lambda_2*NT-Xent contrastive (patient identity is the
    only supervisory signal) + lambda_3*attention-entropy regularization. Needs several patients per
    training batch (contrastive learning has no positive signal with a single patient)."""
    device = get_torch_device()
    torch.manual_seed(random_seed); np.random.seed(random_seed); random.seed(random_seed)
    model = SSLAttentionSelector(input_dim=embedding_dim, hidden_dim=256, dropout=0.15).to(device)
    model.apply(init_weights)

    train_patients = [p for p in patient_splits.get("train", []) if p in patient_cache]
    val_patients = [p for p in patient_splits.get("val", []) if p in patient_cache]
    if len(train_patients) < 2:
        raise ValueError(f"need at least 2 training patients with tiles for the SSL ranker, got {len(train_patients)}")
    if len(train_patients) < batch_patients:
        logger.warning("[ssl ranker %s] only %d training patients (< batch_patients=%d); every batch will use all of them", embedding_type, len(train_patients), batch_patients)

    optimizer = optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    scheduler = CosineAnnealingLR(optimizer, T_max=num_epochs, eta_min=1e-6)
    checkpoint_path = checkpoint_path or f"best_ssl_ranker_{embedding_type}.pth"

    best_state, best_val, patience_counter = None, np.inf, 0

    def run_epoch(patient_ids, training: bool):
        model.train() if training else model.eval()
        losses = []
        ids = list(patient_ids); random.shuffle(ids)
        chunks = [ids[i:i + batch_patients] for i in range(0, len(ids), batch_patients)]
        for chunk in chunks:
            views = _sample_ssl_bag_views(patient_cache, chunk, max_tiles=max_tiles)
            if len(views) < 2:
                continue
            z1_list, z2_list, a1_list, a2_list = [], [], [], []
            for _, v1, v2 in views:
                t1 = torch.as_tensor(v1, dtype=torch.float32, device=device).unsqueeze(0)
                t2 = torch.as_tensor(v2, dtype=torch.float32, device=device).unsqueeze(0)
                m1 = torch.ones((1, t1.shape[1]), dtype=torch.bool, device=device)
                m2 = torch.ones((1, t2.shape[1]), dtype=torch.bool, device=device)
                with torch.set_grad_enabled(training):
                    z1, a1 = model(t1, mask=m1)
                    z2, a2 = model(t2, mask=m2)
                z1_list.append(z1); z2_list.append(z2); a1_list.append(a1); a2_list.append(a2)
            if len(z1_list) < 2:
                continue
            z1, z2 = torch.cat(z1_list, dim=0), torch.cat(z2_list, dim=0)
            bag_consistency = F.mse_loss(z1, z2)
            contrastive = _nt_xent_loss(z1, z2, temperature=0.2)
            ent = torch.stack([_attention_entropy_reg(a, target_entropy=0.55) for a in a1_list + a2_list]).mean()
            total_loss = lambda_1 * bag_consistency + lambda_2 * contrastive + lambda_3 * ent
            if training:
                optimizer.zero_grad(); total_loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                optimizer.step()
            losses.append(float(total_loss.detach().cpu().item()))
        return float(np.mean(losses)) if losses else np.inf

    for epoch in range(num_epochs):
        train_loss = run_epoch(train_patients, training=True)
        val_loss = run_epoch(val_patients if len(val_patients) > 1 else train_patients, training=False)
        scheduler.step()
        logger.info("[ssl ranker %s] epoch %d/%d train_loss=%.4f val_loss=%.4f", embedding_type, epoch + 1, num_epochs, train_loss, val_loss)
        if val_loss < best_val:
            best_val, patience_counter = val_loss, 0
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            os.makedirs(os.path.dirname(checkpoint_path) or ".", exist_ok=True)
            torch.save(best_state, checkpoint_path)
        else:
            patience_counter += 1
        if patience_counter >= patience:
            logger.info("[ssl ranker %s] early stopping at epoch %d", embedding_type, epoch + 1)
            break

    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    logger.info("[ssl ranker %s] best val objective = %.4f -> %s", embedding_type, best_val, checkpoint_path)
    return model


def load_ssl_ranker(embedding_type: str, input_dim: int, path: str, device=None):
    device = device or get_torch_device()
    state = torch.load(path, map_location=device)
    model = SSLAttentionSelector(input_dim=input_dim).to(device)
    model.load_state_dict(state)
    model.eval()
    return model

"""config.yaml schema and loader for the train-from-scratch pipeline. Every key has a default (see
DEFAULTS below and config.example.yaml); a user's YAML only needs to set what it wants to change."""
from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import yaml

DEFAULTS: dict[str, Any] = {
    "input": {
        "wsi_dir": None,             # REQUIRED: folder of whole-slide images
        "labels_csv": None,          # optional: CSV with columns patient_id,label (0/1), for the optional classifier
    },
    "output_dir": "./limit_output",
    "tiling": {
        "tile_size": 256,            # px; the released ranker checkpoint (inference/) was trained at 256px @ 0.5 um/px
        "mpp": 0.5,
        "assume_mpp": 0.25,          # used only when a slide has no MPP in its metadata
        "max_tiles_per_slide": 4000,
    },
    "embedding": {
        "model": "uni",              # uni (UNI2-h, 1536-d) | virchow (Virchow2, 2560-d)
        "batch_size": 64,
        "device": "auto",            # auto | cuda | cpu
    },
    "ssl_ranker": {
        "train": True,               # train a fresh ranker on THIS cohort (recommended: it is unsupervised and specific to your slides)
        "checkpoint_path": None,     # required if train: false (path to a previously trained ranker .pth for this embedding model)
        "num_epochs": 25,
        "patience": 6,
        "lr": 3.0e-4,
        "weight_decay": 1.0e-4,
        "batch_patients": 8,         # patients per training batch; contrastive learning needs several valid patients per batch
        "max_tiles_per_bag": 256,    # tiles sampled per patient per training step
        "val_fraction": 0.15,
        "random_seed": 42,
    },
    "selection": {
        "strategy": "hybrid",        # hybrid (ranker + clustering) | ranker_only (ranker alone, no clustering)
        "tile_budget": 0.40,         # fraction of each slide's tiles kept
        "ranker_fraction": None,     # hybrid only; fraction of tile_budget picked BY THE RANKER (default: tile_budget / 2). Must be <= tile_budget.
        "cluster_pick": "diverse",   # hybrid only: diverse | centroid | outlier | balanced
        "pilot_sweep": {
            "n_pilot_patients": 20,  # patients used for the label-free DR/clustering sweep
            "max_tiles": 4000,
            "cluster_families": None,  # null = both hdbscan and gmm; or e.g. ["hdbscan"]
        },
    },
    "classifier": {
        "train": False,              # requires input.labels_csv
        "n_estimators": 300,
        "cv_folds": 5,
        "random_seed": 42,
    },
}


def _deep_merge(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in override.items():
        if k in out and isinstance(out[k], dict) and isinstance(v, dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: str | Path) -> dict:
    with open(path) as f:
        user_cfg = yaml.safe_load(f) or {}
    cfg = _deep_merge(DEFAULTS, user_cfg)
    validate_config(cfg)
    return cfg


def validate_config(cfg: dict) -> None:
    if not cfg["input"]["wsi_dir"]:
        raise ValueError("config: input.wsi_dir is required")
    if not Path(cfg["input"]["wsi_dir"]).is_dir():
        raise ValueError(f"config: input.wsi_dir does not exist or is not a directory: {cfg['input']['wsi_dir']}")
    if cfg["embedding"]["model"] not in ("uni", "virchow"):
        raise ValueError("config: embedding.model must be 'uni' or 'virchow'")
    if cfg["selection"]["strategy"] not in ("hybrid", "ranker_only"):
        raise ValueError("config: selection.strategy must be 'hybrid' or 'ranker_only'")
    budget = cfg["selection"]["tile_budget"]
    if not (0 < budget <= 1):
        raise ValueError("config: selection.tile_budget must be in (0, 1]")
    rf = cfg["selection"]["ranker_fraction"]
    if rf is not None and (rf < 0 or rf > budget + 1e-9):
        raise ValueError(f"config: selection.ranker_fraction ({rf}) must be between 0 and tile_budget ({budget})")
    if cfg["selection"]["cluster_pick"] not in ("diverse", "centroid", "outlier", "balanced"):
        raise ValueError("config: selection.cluster_pick must be diverse, centroid, outlier or balanced")
    if not cfg["ssl_ranker"]["train"] and not cfg["ssl_ranker"]["checkpoint_path"]:
        raise ValueError("config: ssl_ranker.train is false, so ssl_ranker.checkpoint_path must be set")
    if cfg["classifier"]["train"] and not cfg["input"]["labels_csv"]:
        raise ValueError("config: classifier.train is true, so input.labels_csv must be set")

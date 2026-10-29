"""Orchestrates the full from-scratch pipeline: tile -> embed -> train the self-supervised ranker ->
(hybrid only) pilot sweep + clustering -> select tiles -> (optional) cross-validate a classifier.

Every stage caches its output under output_dir and is skipped on a re-run if already done, so a failed
or interrupted run can just be re-launched with the same config."""
from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from .backend import get_torch_device, seed_everything
from .classifier import cross_validate_classifier
from .config import load_config
from .dr import dr_and_cluster
from .embedding import EMBEDDING_DIMS, embed_tiles
from .pilot_sweep import pilot_sweep_enhanced
from .ssl_training import load_ssl_ranker, train_ssl_ranker
from .strategies import select_hybrid, select_ranker_only
from .tiling import tile_cohort

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
logger = logging.getLogger(__name__)


def _device(cfg_device: str) -> torch.device:
    if cfg_device == "cuda":
        return torch.device("cuda")
    if cfg_device == "cpu":
        return torch.device("cpu")
    return get_torch_device()


def _embed_cohort(manifests: dict[str, Path], out_dir: Path, cfg: dict, device: torch.device) -> dict[str, np.ndarray]:
    emb_dir = out_dir / "embeddings"; emb_dir.mkdir(parents=True, exist_ok=True)
    embeddings = {}
    for i, (pid, manifest_path) in enumerate(sorted(manifests.items())):
        cache = emb_dir / f"{pid}.npy"
        if cache.exists():
            embeddings[pid] = np.load(cache); continue
        paths = pd.read_csv(manifest_path)["path"].tolist()
        logger.info("[embed %d/%d] %s: %d tiles", i + 1, len(manifests), pid, len(paths))
        emb = embed_tiles(paths, embedding=cfg["embedding"]["model"], batch_size=cfg["embedding"]["batch_size"], device=str(device))
        np.save(cache, emb)
        embeddings[pid] = emb
    return embeddings


def _train_val_split(patient_ids: list[str], val_fraction: float, seed: int) -> dict[str, list[str]]:
    rng = np.random.default_rng(seed)
    ids = sorted(patient_ids); rng.shuffle(ids)
    n_val = max(1, int(round(val_fraction * len(ids)))) if len(ids) > 1 else 0
    return {"val": ids[:n_val], "train": ids[n_val:]}


def run(config_path: str | Path) -> dict:
    t0 = time.time()
    cfg = load_config(config_path)
    out_dir = Path(cfg["output_dir"]); out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "config_used.json").write_text(json.dumps(cfg, indent=2))
    seed_everything(cfg["ssl_ranker"]["random_seed"])
    device = _device(cfg["embedding"]["device"])
    emb_type = cfg["embedding"]["model"]
    logger.info("device=%s embedding=%s output_dir=%s", device, emb_type, out_dir)

    # ---- 1. tiling
    logger.info("== step 1/5: tiling %s", cfg["input"]["wsi_dir"])
    manifests = tile_cohort(cfg["input"]["wsi_dir"], out_dir / "tiling", tile_size=cfg["tiling"]["tile_size"], mpp=cfg["tiling"]["mpp"],
                             max_tiles=cfg["tiling"]["max_tiles_per_slide"], assume_mpp=cfg["tiling"]["assume_mpp"], seed=cfg["ssl_ranker"]["random_seed"])
    logger.info("tiled %d slides", len(manifests))

    # ---- 2. embeddings
    logger.info("== step 2/5: %s embeddings", emb_type)
    embeddings = _embed_cohort(manifests, out_dir, cfg, device)

    # ---- 3. self-supervised ranker (label-free)
    logger.info("== step 3/5: self-supervised ranker")
    splits = _train_val_split(list(embeddings), cfg["ssl_ranker"]["val_fraction"], cfg["ssl_ranker"]["random_seed"])
    ckpt_path = out_dir / f"ssl_ranker_{emb_type}.pth"
    if cfg["ssl_ranker"]["train"]:
        if ckpt_path.exists():
            logger.info("reusing trained ranker at %s (delete it to retrain)", ckpt_path)
            ranker = load_ssl_ranker(emb_type, EMBEDDING_DIMS[emb_type], str(ckpt_path), device=device)
        else:
            patient_cache = {pid: (embeddings[pid], None) for pid in embeddings}
            ranker = train_ssl_ranker(emb_type, patient_cache, splits, EMBEDDING_DIMS[emb_type], num_epochs=cfg["ssl_ranker"]["num_epochs"],
                                       patience=cfg["ssl_ranker"]["patience"], lr=cfg["ssl_ranker"]["lr"], weight_decay=cfg["ssl_ranker"]["weight_decay"],
                                       batch_patients=cfg["ssl_ranker"]["batch_patients"], max_tiles=cfg["ssl_ranker"]["max_tiles_per_bag"],
                                       checkpoint_path=str(ckpt_path), random_seed=cfg["ssl_ranker"]["random_seed"])
    else:
        ranker = load_ssl_ranker(emb_type, EMBEDDING_DIMS[emb_type], cfg["ssl_ranker"]["checkpoint_path"], device=device)
    ranker = ranker.to(device)

    # ---- 4. selection
    logger.info("== step 4/5: tile selection (%s)", cfg["selection"]["strategy"])
    sel = cfg["selection"]
    dr_cluster_cfg = None
    if sel["strategy"] == "hybrid":
        pilot_cfg = sel["pilot_sweep"]
        patient_cache_sweep = {pid: (embeddings[pid], np.zeros(len(embeddings[pid]), dtype=int), None) for pid in embeddings}
        sweep_df, _coefs = pilot_sweep_enhanced(emb_type, patient_cache_sweep, splits["train"], n_pilot=pilot_cfg["n_pilot_patients"],
                                                 max_tiles=pilot_cfg["max_tiles"], random_seed=cfg["ssl_ranker"]["random_seed"],
                                                 cluster_families=tuple(pilot_cfg["cluster_families"]) if pilot_cfg["cluster_families"] else None)
        sweep_df.to_csv(out_dir / "pilot_sweep_table.csv", index=False)
        best = sweep_df.loc[sweep_df["score"].idxmax()]
        import ast
        dr_cluster_cfg = ({"method": best["dr"], "params": ast.literal_eval(best["dr_param"])}, {"method": best["cluster_method"], "params": ast.literal_eval(best["cluster_param"])})
        logger.info("pilot sweep winner: DR=%s cluster=%s (score=%.3f)", best["dr"], best["cluster_method"], best["score"])

    sel_dir = out_dir / "selected"; sel_dir.mkdir(exist_ok=True)
    selected_bags: dict[str, np.ndarray] = {}
    for pid, manifest_path in sorted(manifests.items()):
        emb = embeddings[pid]
        if sel["strategy"] == "ranker_only":
            idx = select_ranker_only(emb, ranker, sel["tile_budget"], device=device)
        else:
            dr_cfg, cluster_cfg = dr_cluster_cfg
            _reduced, labels = dr_and_cluster(emb, dr_cfg["method"], dr_cfg["params"], cluster_cfg=cluster_cfg, random_seed=cfg["ssl_ranker"]["random_seed"])
            idx = select_hybrid(emb, labels, ranker, sel["tile_budget"], ranker_fraction=sel["ranker_fraction"], cluster_pick=sel["cluster_pick"],
                                 device=device, random_seed=cfg["ssl_ranker"]["random_seed"])
        patient_dir = sel_dir / pid; patient_dir.mkdir(exist_ok=True)
        manifest_df = pd.read_csv(manifest_path).iloc[idx].reset_index(drop=True)
        manifest_df.to_csv(patient_dir / "selected_tiles.csv", index=False)
        selected_emb = emb[idx]
        np.save(patient_dir / "embeddings.npy", selected_emb)
        selected_bags[pid] = selected_emb
    kept_pct = 100 * np.mean([len(selected_bags[p]) / len(embeddings[p]) for p in embeddings])
    logger.info("selection done: kept %.1f%% of tiles on average, written under %s", kept_pct, sel_dir)

    # ---- 5. optional classifier
    classifier_result = None
    if cfg["classifier"]["train"]:
        logger.info("== step 5/5: classifier cross-validation")
        labels_df = pd.read_csv(cfg["input"]["labels_csv"])
        labels = {str(r.patient_id): int(r.label) for r in labels_df.itertuples()}
        classifier_result = cross_validate_classifier(selected_bags, labels, n_estimators=cfg["classifier"]["n_estimators"],
                                                        cv_folds=cfg["classifier"]["cv_folds"], random_seed=cfg["classifier"]["random_seed"],
                                                        out_path=out_dir / "classifier_results.json")
    else:
        logger.info("== step 5/5: skipped (classifier.train is false)")

    summary = {"n_patients": len(manifests), "embedding": emb_type, "strategy": sel["strategy"], "tile_budget": sel["tile_budget"],
               "kept_pct": float(kept_pct), "output_dir": str(out_dir), "classifier_auc": classifier_result["out_of_fold_auc"] if classifier_result else None,
               "total_minutes": (time.time() - t0) / 60}
    (out_dir / "run_summary.json").write_text(json.dumps(summary, indent=2))
    logger.info("PIPELINE_DONE in %.1f min -> %s", summary["total_minutes"], out_dir)
    return summary

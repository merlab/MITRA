"""Tissue-aware grid tiling of a whole-slide image.

This is a self-contained re-implementation (openslide + a standard HSV/Otsu tissue mask and a Laplacian
blur filter) of the spirit of the tissue-aware tiler MITRA was trained with -- NOT a copy of that tiler
(it lives in an internal, unpublished repo and isn't included here). Tile size and target MPP default to
the spec the released embeddings/ranker were trained at (256 px, 0.5 um/px); using different values is
supported but the ranker was not validated at other scales.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import openslide
import pandas as pd
from PIL import Image

SLIDE_EXTS = (".svs", ".tif", ".tiff", ".ndpi", ".mrxs", ".vms", ".vmu", ".scn", ".bif")


def _resolve_level_and_scale(slide: "openslide.OpenSlide", target_mpp: float, assume_mpp: float) -> tuple[int, float]:
    """The pyramid level whose MPP is closest to (but not coarser than) target_mpp, and the extra
    downscale factor needed to hit target_mpp exactly (read-region at that level, then resize)."""
    try:
        base_mpp = float(slide.properties.get(openslide.PROPERTY_NAME_MPP_X, assume_mpp))
        if base_mpp <= 0:
            base_mpp = assume_mpp
    except (TypeError, ValueError):
        base_mpp = assume_mpp
    best_level, best_mpp = 0, base_mpp
    for lvl, ds in enumerate(slide.level_downsamples):
        mpp_at_level = base_mpp * ds
        if mpp_at_level <= target_mpp + 1e-6:
            best_level, best_mpp = lvl, mpp_at_level
    scale = best_mpp / target_mpp  # >=1: read this many source px per output px at best_level
    return best_level, scale


def _tissue_fraction(rgb: np.ndarray, sat_thresh: int = 15, val_thresh: int = 235) -> float:
    """Fraction of pixels that are tissue (not white background), via HSV saturation + brightness."""
    hsv = np.asarray(Image.fromarray(rgb).convert("HSV"))
    tissue = (hsv[..., 1] > sat_thresh) & (hsv[..., 2] < val_thresh)
    return float(tissue.mean())


def _blur_variance(rgb: np.ndarray) -> float:
    """Variance of the Laplacian of the grayscale tile -- low values mean an out-of-focus tile."""
    gray = np.asarray(Image.fromarray(rgb).convert("L"), dtype=np.float64)
    lap = (-4 * gray[1:-1, 1:-1] + gray[:-2, 1:-1] + gray[2:, 1:-1] + gray[1:-1, :-2] + gray[1:-1, 2:])
    return float(lap.var())


def tile_slide(slide_path: str | Path, out_dir: str | Path, tile_size: int = 256, mpp: float = 0.5, max_tiles: int = 4000,
                assume_mpp: float = 0.25, tissue_fraction_min: float = 0.35, blur_variance_min: float = 8.0, seed: int = 0) -> tuple[Path, dict]:
    """Tile one WSI into <out_dir>/tiles/tile_<x>_<y>.png, keeping only tiles that pass a tissue-content
    and a blur filter. Returns (manifest CSV path, info dict). Coordinates (x, y) are tile-grid indices,
    not pixel coordinates, so downstream code can lay tiles back onto a slide-shaped grid."""
    slide_path = Path(slide_path)
    if slide_path.suffix.lower() not in SLIDE_EXTS:
        raise ValueError(f"unsupported slide format {slide_path.suffix!r}; expected one of {SLIDE_EXTS}")
    out_dir = Path(out_dir); tiles_dir = out_dir / "tiles"; tiles_dir.mkdir(parents=True, exist_ok=True)

    slide = openslide.OpenSlide(str(slide_path))
    level, scale = _resolve_level_and_scale(slide, mpp, assume_mpp)
    read_size = max(1, int(round(tile_size * scale)))
    w_lvl, h_lvl = slide.level_dimensions[level]
    ds = slide.level_downsamples[level]
    n_cols, n_rows = w_lvl // read_size, h_lvl // read_size

    rng = np.random.default_rng(seed)
    grid = [(gx, gy) for gy in range(n_rows) for gx in range(n_cols)]
    rng.shuffle(grid)  # so a max_tiles cap samples across the slide rather than only its top-left corner

    rows, n_seen, n_kept = [], 0, 0
    for gx, gy in grid:
        if n_kept >= max_tiles:
            break
        n_seen += 1
        x0, y0 = int(gx * read_size * ds), int(gy * read_size * ds)
        region = slide.read_region((x0, y0), level, (read_size, read_size)).convert("RGB")
        if read_size != tile_size:
            region = region.resize((tile_size, tile_size), Image.LANCZOS)
        rgb = np.asarray(region)
        if _tissue_fraction(rgb) < tissue_fraction_min or _blur_variance(rgb) < blur_variance_min:
            continue
        path = tiles_dir / f"tile_{gx}_{gy}.png"
        region.save(path)
        rows.append(dict(path=str(path), x=gx, y=gy))
        n_kept += 1
    slide.close()

    if not rows:
        raise RuntimeError(f"no tissue tiles were kept for {slide_path.name} (blank slide, or filters too strict)")
    df = pd.DataFrame(rows).sort_values(["y", "x"]).reset_index(drop=True)
    manifest = out_dir / "tile_manifest.csv"; df.to_csv(manifest, index=False)
    info = dict(slide=str(slide_path), level=level, tile_size=tile_size, mpp=mpp, n_grid_cells=n_cols * n_rows, n_examined=n_seen, n_kept=n_kept)
    (out_dir / "tiling_info.json").write_text(json.dumps(info, indent=2))
    return manifest, info


def tile_cohort(wsi_dir: str | Path, out_dir: str | Path, tile_size: int = 256, mpp: float = 0.5, max_tiles: int = 4000,
                 assume_mpp: float = 0.25, patient_id_fn=None, seed: int = 0) -> dict[str, Path]:
    """Tiles every slide in `wsi_dir`. Returns {patient_id: manifest_csv_path}. patient_id_fn(slide_path) -> str
    defaults to the slide's filename stem (one slide per patient); pass your own to merge multiple slides per patient."""
    wsi_dir = Path(wsi_dir); out_dir = Path(out_dir)
    slides = sorted(p for p in wsi_dir.rglob("*") if p.suffix.lower() in SLIDE_EXTS)
    if not slides:
        raise RuntimeError(f"no slides with extension in {SLIDE_EXTS} found under {wsi_dir}")
    patient_id_fn = patient_id_fn or (lambda p: p.stem)
    manifests = {}
    for slide_path in slides:
        pid = patient_id_fn(slide_path)
        slide_out = out_dir / "tiles_by_patient" / pid
        if (slide_out / "tile_manifest.csv").exists():
            manifests[pid] = slide_out / "tile_manifest.csv"
            continue
        manifest, _info = tile_slide(slide_path, slide_out, tile_size=tile_size, mpp=mpp, max_tiles=max_tiles, assume_mpp=assume_mpp, seed=seed)
        manifests[pid] = manifest
    return manifests

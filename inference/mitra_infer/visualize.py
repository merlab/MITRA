"""Slide-level interpretability overlay.

Builds a single low-resolution mosaic from the same tile PNGs `tiling.tile_slide` already wrote to
disk -- it does not re-open the whole-slide image, so it costs almost nothing on top of selection.
Each kept tile is placed at its grid position and tinted by the ranker's raw attention score (blue =
low, red = high, min-max normalized within the slide); tiles MITRA selected are outlined in gold. Grid
cells with no kept tile (background, or filtered out, or never reached because of `--max-tiles`) are
left blank, so the picture shows exactly what the ranker saw and chose -- nothing more.

The whole canvas is scaled to fit `TARGET_PX` on its longer side, but each tile is always drawn at
least `MIN_MARK_PX` on a side: on a slide where the kept tiles are spread thin relative to the grid
(a small `--max-tiles`, or a large slide), shrinking every tile down by the grid's true aspect ratio
would make them sub-pixel and the picture would be almost blank. Marks are allowed to overlap instead
-- for interpretability, a visible cluster of overlapping marks is far more useful than an accurate
but invisible one.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

TARGET_PX = 1600  # the mosaic's longer side
MIN_MARK_PX, MAX_MARK_PX = 4, 20
GOLD = (255, 200, 0)
BACKGROUND = (235, 235, 235)


def _score_color(t: float) -> tuple[int, int, int]:
    """t in [0, 1] -> a blue-to-red heat color, no matplotlib dependency."""
    t = float(np.clip(t, 0.0, 1.0))
    r = int(255 * t)
    b = int(255 * (1 - t))
    g = int(255 * max(0.0, 1 - abs(t - 0.5) * 2) * 0.5)
    return (r, g, b)


def render_overlay(manifest: pd.DataFrame, scores: np.ndarray, selected_idx: np.ndarray, out_path: str | Path) -> Path:
    """`manifest` is the tile manifest (columns `path`, `x`, `y`) in the same row order `scores` was
    computed in (i.e. the order `tiling.tile_slide` wrote it in, and the order `embedding.embed_tiles`
    embedded it in -- `generate_tiles.process_one_slide` keeps this order throughout). `selected_idx`
    are positional indices into `manifest`/`scores` (what `select.select_ranker_only` returns).
    Returns the path written."""
    manifest = manifest.reset_index(drop=True)
    x_off, y_off = int(manifest["x"].min()), int(manifest["y"].min())
    n_cols = int(manifest["x"].max()) - x_off + 1
    n_rows = int(manifest["y"].max()) - y_off + 1
    long_dim = max(n_cols, n_rows, 1)
    scale = TARGET_PX / long_dim
    mark_px = int(np.clip(round(scale), MIN_MARK_PX, MAX_MARK_PX))
    canvas_w, canvas_h = max(mark_px, int(round(n_cols * scale))), max(mark_px, int(round(n_rows * scale)))

    canvas = Image.new("RGB", (canvas_w, canvas_h), BACKGROUND)
    draw = ImageDraw.Draw(canvas, "RGBA")

    lo, hi = float(np.min(scores)), float(np.max(scores))
    span = hi - lo if hi > lo else 1.0
    selected = set(int(i) for i in selected_idx)
    outline_w = max(1, mark_px // 5)

    # Draw non-selected tiles first, selected tiles last, so a selected mark is never hidden under an
    # overlapping non-selected one when marks are larger than the true grid spacing (the sparse case).
    order = sorted(range(len(manifest)), key=lambda i: i in selected)
    for i in order:
        row = manifest.iloc[i]
        cx = int(round((int(row["x"]) - x_off) * scale))
        cy = int(round((int(row["y"]) - y_off) * scale))
        x0, y0 = np.clip(cx, 0, canvas_w - mark_px), np.clip(cy, 0, canvas_h - mark_px)
        try:
            tile = Image.open(row["path"]).convert("RGB").resize((mark_px, mark_px), Image.BILINEAR)
        except (FileNotFoundError, OSError):
            tile = Image.new("RGB", (mark_px, mark_px), BACKGROUND)
        canvas.paste(tile, (x0, y0))
        tint = _score_color((scores[i] - lo) / span) + (110,)
        draw.rectangle([x0, y0, x0 + mark_px - 1, y0 + mark_px - 1], fill=tint)
        if i in selected:
            draw.rectangle([x0, y0, x0 + mark_px - 1, y0 + mark_px - 1], outline=GOLD, width=outline_w)

    out_path = Path(out_path)
    canvas.save(out_path)
    return out_path

#!/usr/bin/env python3
"""Generate LIMIT-selected tiles for one slide or a folder of slides, using LIMIT's best-performing,
cheapest setup: ranker-only selection (whole-bag attention from our pretrained, label-free ranker;
no clustering, no config file). See README.md.

Usage:
    python generate_tiles.py --slide path/to/slide.svs --out out_dir
    python generate_tiles.py --wsi-dir path/to/slides/ --out out_dir
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from limit_infer.embedding import EMBEDDING_DIMS, embed_tiles  # noqa: E402
from limit_infer.select import load_ranker, select_ranker_only  # noqa: E402
from limit_infer.tiling import SLIDE_EXTS, tile_slide  # noqa: E402
from limit_infer.visualize import render_overlay  # noqa: E402

ROOT = Path(__file__).resolve().parent
DEFAULT_CHECKPOINTS = {"uni": ROOT / "checkpoints" / "ssl_ranker_uni.pth", "virchow": ROOT / "checkpoints" / "ssl_ranker_virchow.pth"}


def process_one_slide(slide_path: Path, out_dir: Path, args, ranker, device) -> dict:
    slide_out = out_dir / slide_path.stem
    manifest_path, tiling_info = tile_slide(slide_path, slide_out, tile_size=args.tile_size, mpp=args.mpp, max_tiles=args.max_tiles, seed=args.seed)
    manifest = pd.read_csv(manifest_path)
    print(f"[{slide_path.name}] tiled: kept {len(manifest)} tiles", flush=True)

    embeddings = embed_tiles(manifest["path"].tolist(), embedding=args.embedding, batch_size=args.batch_size, device=str(device))
    idx, scores = select_ranker_only(embeddings, ranker, tile_budget=args.tile_budget, device=device)
    selected = manifest.iloc[idx].reset_index(drop=True)
    selected.to_csv(slide_out / "selected_tiles.csv", index=False)
    np.save(slide_out / "selected_embeddings.npy", embeddings[idx])

    scored = manifest.copy()
    scored["attention_score"] = scores
    scored["selected"] = False
    scored.loc[idx, "selected"] = True
    scored.to_csv(slide_out / "attention_scores.csv", index=False)

    overlay_path = None
    if not args.no_viz:
        overlay_path = render_overlay(manifest, scores, idx, slide_out / "interpretability.png")

    result = {"slide": slide_path.name, "n_tiles_total": len(manifest), "n_tiles_selected": len(idx),
              "fraction_kept": len(idx) / len(manifest), "tiling": tiling_info,
              "interpretability_png": str(overlay_path) if overlay_path else None}
    (slide_out / "result.json").write_text(json.dumps(result, indent=2))
    print(f"[{slide_path.name}] selected {len(idx)}/{len(manifest)} tiles ({100 * len(idx) / len(manifest):.1f}%) -> {slide_out}", flush=True)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--slide", help="path to one whole-slide image")
    src.add_argument("--wsi-dir", help="path to a folder of whole-slide images (processed recursively)")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--embedding", choices=["uni", "virchow"], default="uni", help="uni = UNI2-h (1536-d, default) | virchow = Virchow2 (2560-d)")
    ap.add_argument("--tile-budget", type=float, default=0.40, help="fraction of each slide's tiles to keep (default: 0.40, LIMIT's evaluated budget)")
    ap.add_argument("--tile-size", type=int, default=256, help="px (default: 256, the spec the ranker was trained at)")
    ap.add_argument("--mpp", type=float, default=0.5, help="target microns-per-pixel (default: 0.5, the spec the ranker was trained at)")
    ap.add_argument("--max-tiles", type=int, default=4000, help="cap on tiles read per slide before selection")
    ap.add_argument("--batch-size", type=int, default=64, help="embedding batch size")
    ap.add_argument("--checkpoint", default=None, help="override the shipped ranker checkpoint")
    ap.add_argument("--device", default="auto", choices=["auto", "cuda", "cpu"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-viz", action="store_true", help="skip the per-slide interpretability overlay (interpretability.png); saves a little time on large batches")
    args = ap.parse_args()

    if args.tile_size != 256 or abs(args.mpp - 0.5) > 1e-9:
        print(f"WARNING: tile_size={args.tile_size}px / mpp={args.mpp} differ from the spec (256px @ 0.5 um/px) the embeddings and ranker "
              f"were trained at; results at another scale are not validated.", file=sys.stderr)

    device = torch.device("cuda" if (args.device == "auto" and torch.cuda.is_available()) else (args.device if args.device != "auto" else "cpu"))
    checkpoint = Path(args.checkpoint) if args.checkpoint else DEFAULT_CHECKPOINTS[args.embedding]
    if not checkpoint.exists():
        sys.exit(f"ranker checkpoint not found: {checkpoint}")
    ranker = load_ranker(args.embedding, str(checkpoint), device=device)

    out_dir = Path(args.out); out_dir.mkdir(parents=True, exist_ok=True)
    if args.slide:
        slides = [Path(args.slide)]
    else:
        slides = sorted(p for p in Path(args.wsi_dir).rglob("*") if p.suffix.lower() in SLIDE_EXTS)
        if not slides:
            sys.exit(f"no slides found under {args.wsi_dir} (looked for {SLIDE_EXTS})")

    results = [process_one_slide(s, out_dir, args, ranker, device) for s in slides]
    (out_dir / "summary.json").write_text(json.dumps(results, indent=2))
    print(f"done: {len(results)} slide(s) -> {out_dir}")


if __name__ == "__main__":
    main()

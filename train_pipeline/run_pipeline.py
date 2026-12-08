#!/usr/bin/env python3
"""Single-command entry point for the MITRA from-scratch pipeline.

Usage:
    python run_pipeline.py --config config.yaml

See config.example.yaml for every setting (input paths, embedding model, selector strategy, tile
budget, ranker training hyperparameters, optional classifier). Only input.wsi_dir is required; every
other key has a sensible default.
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mitra_pipeline.pipeline import run  # noqa: E402

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="path to your config.yaml (start from config.example.yaml)")
    args = ap.parse_args()
    summary = run(args.config)
    print(json.dumps(summary, indent=2))

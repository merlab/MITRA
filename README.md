<p align="center">
  <img src="MITRA-logo.svg" alt="MITRA logo" width="450">
</p>

# Not All Tiles Are Created Equal: Self-Supervised,Task-Agnostic Tile Selection with MITRA

MITRA selects a fraction of each whole-slide image's tiles using no label of any kind -- only a
self-supervised, patient-identity-contrastive ranker (and, in its hybrid form, a label-free clustering
step). It comes in two versions: **MITRA-R** (ranker only) and **MITRA-RD** (ranker + clustering). In our own evaluation (predicting TP53 mutation status and several other tumor-cell-driven
labels from H&E, on breast, ovarian and lung cancer cohorts), MITRA-R matched or
beat training on all tiles, random subsets, and two label-supervised selection baselines (ARReST, EvoPS),
at a fraction of the compute.

This repository has two independent code parts, plus the supplementary material:

| Directory | What it's for |
|---|---|
| [`train_pipeline/`](train_pipeline/) | Run MITRA **from scratch** on your own cohort of slides: tiling, embeddings, training a fresh self-supervised ranker, and (optionally) the label-free clustering step -- one command, configured by `config.yaml`. |
| [`inference/`](inference/) | Generate tiles with MITRA's best-performing, cheapest setup -- **MITRA-R** (ranker-only) selection, using our pretrained ranker checkpoints (included). One command, no config file, just flags: point it at a slide or a folder of slides and it tiles, embeds, selects, and writes an interpretability overlay (attention heatmap + selected tiles outlined) per slide. |
| [`supplementary/`](supplementary/) | The paper's full supplementary material: every supplementary note and table, plus the figures that did not fit in the 10-page journal version. |

Each directory has its own README and its own `requirements.txt` / dependency install steps; they are
not required to be used together.

## Which one do I want?

- **I have my own slides and want to select tiles from them, using our pretrained ranker, right now** &rarr; `inference/`.
- **I have my own slides and want to train a ranker specific to my cohort (recommended if your tissue
  or scanner differs substantially from ours), or try MITRA-RD, the hybrid ranker+clustering strategy** &rarr; `train_pipeline/`.

## What "label-free" means here

No label -- TP53, any other mutation, subtype, grade, survival, anything -- is used by tiling,
embedding, ranker training, or tile selection, in either directory. `train_pipeline/`'s optional
classifier step is the only place a label is used, and only for the patients you supply one for, as a
quick sanity check of whether the selected tiles carry that label -- it is a simplified version of the random-forest
predictor used in the paper (no cohort-balanced weighting or per-tree tile cap), not a reproduction of
the paper's numbers.


##### **MITRA's code is MIT-licensed. Foundation-model weights (UNI2-h, Virchow2) and TCGA data are subject to their own licenses and must be obtained from their original sources.**

<p align="center">
  <img src="LIMIT-logo.png" alt="LIMIT logo" width="450">
</p>

# LIMIT: label-free tile selection for whole-slide images

LIMIT selects a fraction of each whole-slide image's tiles using no label of any kind -- only a
self-supervised, patient-identity-contrastive ranker (and, in its hybrid form, a label-free clustering
step). In our own evaluation (predicting TP53 mutation status and several other tumor-cell-driven
labels from H&E, on breast, ovarian and lung cancer cohorts), the ranker-only form of LIMIT matched or
beat training on all tiles, random subsets, and two label-supervised selection baselines (ARReST, EvoPS),
at a fraction of the compute.

This repository has two, independent parts:

| Directory | What it's for |
|---|---|
| [`train_pipeline/`](train_pipeline/) | Run LIMIT **from scratch** on your own cohort of slides: tiling, embeddings, training a fresh self-supervised ranker, and (optionally) the label-free clustering step -- one command, configured by `config.yaml`. |
| [`inference/`](inference/) | Generate tiles with LIMIT's best-performing, cheapest setup -- **ranker-only** selection, using our pretrained ranker checkpoints (included). One command, no config file, just flags: point it at a slide or a folder of slides and it tiles, embeds, selects, and writes an interpretability overlay (attention heatmap + selected tiles outlined) per slide. |

Each directory has its own README and its own `requirements.txt` / dependency install steps; they are
not required to be used together.

## Which one do I want?

- **I have my own slides and want to select tiles from them, using our pretrained ranker, right now** &rarr; `inference/`.
- **I have my own slides and want to train a ranker specific to my cohort (recommended if your tissue
  or scanner differs substantially from ours), or try the hybrid ranker+clustering strategy** &rarr; `train_pipeline/`.

## What "label-free" means here

No label -- TP53, any other mutation, subtype, grade, survival, anything -- is used by tiling,
embedding, ranker training, or tile selection, in either directory. `train_pipeline/`'s optional
classifier step is the only place a label is used, and only for the patients you supply one for, as a
quick sanity check of whether the selected tiles carry that label -- it is not LIMIT's own evaluation
model (a MIL/domain-adversarial network), which is not included in this repository.

## Honest limits (read the per-directory READMEs for the full list)

- The tiling code in this repository is a self-contained re-implementation of the tissue-aware tiler our
  results were produced with (OpenSlide + a standard HSV tissue mask and blur filter), not a copy of it --
  it lives in an internal, unpublished repository. Tiles should be broadly similar but this has not been
  validated tile-for-tile against the original.
- `inference/`'s shipped ranker was trained on TCGA breast and ovarian cancer slides and evaluated as a
  selection method on breast, ovarian and lung cancer. Using it on substantially different tissue is
  unvalidated -- train a fresh ranker on your own cohort with `train_pipeline/` instead.
- Effect sizes in our own evaluation were modest (AUC gains of roughly 0.01-0.06) with meaningful
  uncertainty; LIMIT is a tile-selection method to try alongside other baselines, not a guaranteed
  accuracy improvement for every task or cohort.

## License

Not yet set -- ask the repository owner before reuse or redistribution.

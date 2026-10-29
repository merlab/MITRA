# LIMIT: train-from-scratch pipeline

Run LIMIT's full, label-free tile-selection pipeline on **your own** cohort of whole-slide images: tiling,
foundation-model embeddings, a self-supervised tile ranker trained from scratch on your slides, and
(for the hybrid strategy) a label-free clustering step -- all the way to a folder of selected tiles per
slide. Optionally, cross-validate a simple classifier on the selected tiles against a label you supply.

No TP53 label, or any other label, is used by tiling, embedding, ranker training, or selection. A label
is only ever used by the optional classifier step at the end, and only for the patients you label.

## What "hybrid" vs "ranker_only" means

- **`ranker_only`**: the self-supervised ranker alone picks the top `tile_budget` of each slide's tiles by
  attention. Cheap (a single forward pass per slide) and, in LIMIT's own evaluation, at least as accurate
  as the hybrid strategy.
- **`hybrid`**: `ranker_fraction` of the budget (default half) goes to the ranker's top-scored tiles; the
  rest is filled by a per-slide clustering step (`selection.cluster_pick` chooses how). This is LIMIT
  exactly as originally specified. It costs much more compute (a full dimension-reduction + clustering
  pass per slide) for results that, on the cohorts LIMIT was evaluated on, were not reliably better.

If you just want tiles from LIMIT's best-performing, cheapest setup with no training step, use
`../inference/` instead -- it applies our already-trained ranker-only checkpoint and needs no config file.
This directory is for retraining the ranker (and, optionally, the clustering step) on your own data.

## 1. Install

```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```

You also need the OpenSlide C library (`openslide-python` only wraps it):

```bash
# Debian/Ubuntu
sudo apt-get install openslide-tools libopenslide0
# macOS
brew install openslide
```

UNI2-h and Virchow2 are gated models on Hugging Face Hub. Request access on each model card
(`MahmoodLab/UNI2-h`, `paige-ai/Virchow2`), then either run `huggingface-cli login` or put a token in a
`.env` file next to `run_pipeline.py`:

```
HUGGINGFACE_TOKEN=hf_...
```

## 2. Configure

```bash
cp config.example.yaml config.yaml
```

Edit `config.yaml` -- at minimum set `input.wsi_dir` to a folder of your slides. Every other setting has
a documented default in the file itself: embedding model, selector strategy, tile budget, ranker/cluster
split, ranker training hyperparameters, and the optional classifier. One slide is treated as one patient
(patient ID = the filename without its extension).

**A note on cohort size.** The ranker's training loss is contrastive across patients (it has no positive
signal from a single patient), so `ssl_ranker.batch_patients` (default 8) needs at least a handful of
valid patients per batch to learn anything, and the ranker generally needs dozens of slides or more to
converge to something useful. A handful of slides will run end-to-end but the ranker it produces should
not be trusted; consider `ssl_ranker.train: false` with a checkpoint trained elsewhere in that case.

## 3. Run

```bash
python run_pipeline.py --config config.yaml
```

Each stage is cached under `output_dir` and skipped on a re-run, so an interrupted run can just be
launched again with the same config. Stages:

1. **Tiling** -- tissue-aware grid tiling of every slide (`output_dir/tiling/tiles_by_patient/<patient>/`).
2. **Embedding** -- UNI2-h or Virchow2 features per tile (`output_dir/embeddings/<patient>.npy`).
3. **Ranker training** -- the self-supervised, patient-ID-contrastive tile ranker (`output_dir/ssl_ranker_<model>.pth`).
4. **Selection** -- `output_dir/selected/<patient>/{selected_tiles.csv, embeddings.npy}`, plus (hybrid
   only) `output_dir/pilot_sweep_table.csv` recording the clustering config the sweep chose.
5. **Optional classifier** -- if `classifier.train: true`, a 5-fold (default) cross-validated tile-level
   random forest on the selected tiles, `output_dir/classifier_results.json`. This is a quick sanity
   check ("did the selected tiles carry the label?"), not LIMIT's own MIL/DANN model.

`output_dir/run_summary.json` gives the headline numbers (patients tiled, average tiles kept, classifier
AUC if run) at the end.

## Honest limits

- The tiling step here is a self-contained re-implementation (OpenSlide + a standard HSV tissue mask and
  a blur filter), not a copy of the (unpublished) tiler LIMIT's own results were produced with. It should
  give broadly similar tiles but has not been validated against it tile-for-tile.
- Tissue/atypia priors and the adaptive per-slide budget from the research codebase are not included here;
  every result LIMIT reports used a fixed per-slide budget with no prior, so this matches that setting.
  The `facility_location_greedy` coreset strategies are likewise not included (not what LIMIT ships).
- A ranker trained on a small or narrow cohort (few slides, one tissue type, little morphological
  variety) is not the same ranker LIMIT's results were produced with, and its selections should not be
  assumed to carry the same accuracy gains without your own evaluation.

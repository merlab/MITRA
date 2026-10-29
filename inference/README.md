# LIMIT: tile generation (ranker-only, pretrained)

Generate LIMIT-selected tiles for a whole-slide image with **one command**, no config file, no
training. This uses LIMIT's best-performing, cheapest setup -- **ranker-only** selection: the top 40%
(configurable) of each slide's tiles by a pretrained, label-free ranker's whole-bag attention. No
clustering step, and the ranker was trained with no label of any kind (patient-identity contrastive
learning only -- see the top-level README for what that means).

If you want to retrain the ranker (or try the full hybrid ranker+clustering strategy) on **your own**
cohort of slides instead of using our pretrained checkpoint, see `../train_pipeline/` instead.

## Install

```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```

You need the OpenSlide C library:

```bash
sudo apt-get install openslide-tools libopenslide0   # Debian/Ubuntu
brew install openslide                                # macOS
```

UNI2-h and Virchow2 (the two supported embedding models) are gated on Hugging Face Hub. Request access
on each model card (`MahmoodLab/UNI2-h`, `paige-ai/Virchow2`), then either run `huggingface-cli login`
or put a token in a `.env` file next to `generate_tiles.py`:

```
HUGGINGFACE_TOKEN=hf_...
```

The two pretrained ranker checkpoints (`checkpoints/ssl_ranker_uni.pth`, `ssl_ranker_virchow.pth`) are
already included in this directory -- nothing else to download.

## Run

One slide:

```bash
python generate_tiles.py --slide path/to/slide.svs --out out_dir
```

A whole folder of slides (processed recursively):

```bash
python generate_tiles.py --wsi-dir path/to/slides/ --out out_dir
```

Useful flags (all optional, sensible defaults shown):

| Flag | Default | Meaning |
|---|---|---|
| `--embedding` | `uni` | `uni` (UNI2-h, 1536-d) or `virchow` (Virchow2, 2560-d) |
| `--tile-budget` | `0.40` | fraction of each slide's tiles to keep |
| `--tile-size` | `256` | tile size in px -- matches what the ranker was trained at; changing it is not validated |
| `--mpp` | `0.5` | target microns-per-pixel -- likewise matches training |
| `--max-tiles` | `4000` | cap on tiles read per slide before selection |
| `--device` | `auto` | `auto` \| `cuda` \| `cpu` |
| `--no-viz` | off | skip the interpretability overlay image (a little faster on large batches) |

## Output

For each slide, under `<out>/<slide-name>/`:
- `tiles/tile_<x>_<y>.png` -- every tile that passed the tissue/blur filters (before selection)
- `selected_tiles.csv` -- the selected subset (path, grid coordinates x/y)
- `selected_embeddings.npy` -- the selected tiles' embeddings, in the same order as `selected_tiles.csv`
- `attention_scores.csv` -- the ranker's raw attention score for **every** kept tile (not just the
  selected ones), with a `selected` flag -- this is the actual quantity the top-K cutoff is applied to,
  so it is the right place to look if you want a different cutoff, or to rank tiles yourself
- `interpretability.png` -- a single overlay image: a low-resolution mosaic of every kept tile, tinted
  blue-to-red by its attention score (built entirely from the tiles already on disk, no re-read of the
  slide), with the tiles LIMIT selected outlined in gold; skip it with `--no-viz`. On a large slide at
  the default `--max-tiles`, the kept tiles are a random sample spread across the tissue rather than
  a full covering of it, so the picture can look sparse/speckled -- that reflects what was actually
  kept and scored, not a rendering bug; raise `--max-tiles` for a denser picture
- `result.json` -- tile counts, the fraction kept, and the path to `interpretability.png`

`<out>/summary.json` collects `result.json` across every slide processed.

## Honest limits

- The tiling step here is a self-contained re-implementation (OpenSlide + a standard HSV tissue mask and
  a blur filter), not a copy of the (unpublished) tiler LIMIT's own results were produced with; it should
  give broadly similar tiles but was not validated against it tile-for-tile.
- The shipped ranker was trained on TCGA breast and ovarian cancer slides. It has been evaluated as a
  tile-selection method on breast, ovarian and lung cancer; using it on very different tissue is
  unvalidated.

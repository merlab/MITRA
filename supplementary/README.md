# MITRA: Supplementary Material

Supplementary material for **MITRA: Label-Free Tile Ranking for Compact and Reusable Whole-Slide Representations**.
The journal version is limited to 10 pages; this page holds the full supplementary notes, every supplementary table, and the
figures that did not fit (all figures from the extended manuscript except the SEAL Hallmark gene-set plots, whose results are
given in Supplementary Note 7 as tables).

**Naming.** MITRA has two versions: **MITRA-R** (ranker only: the top 40% of each slide's tiles by the self-supervised ranker)
and **MITRA-RD** (ranker + diversity: half of the 40% budget from the ranker, half from per-patient HDBSCAN clustering).
Neither uses a label of any kind. Figure and table numbers (S1, S2, ...) are local to this page.

## Contents

- [Supplementary Note 1: Complete Random-Forest Results](#supplementary-note-1-complete-random-forest-results)
- [Supplementary Note 2: Generalization Panel: FDR-Corrected Comparisons](#supplementary-note-2-generalization-panel-fdr-corrected-comparisons)
- [Supplementary Note 3: Unselected-Tiles Control](#supplementary-note-3-unselected-tiles-control)
- [Supplementary Note 4: Tile Budget and Ranker/Clustering Split](#supplementary-note-4-tile-budget-and-rankerclustering-split)
- [Supplementary Note 5: Tile Generation Audit](#supplementary-note-5-tile-generation-audit)
- [Supplementary Note 6: Extended Tissue-Composition Analysis](#supplementary-note-6-extended-tissue-composition-analysis)
- [Supplementary Note 7: Additional Pseudo-Expression and Pathway Results](#supplementary-note-7-additional-pseudo-expression-and-pathway-results)
- [Supplementary Note 8: Pilot Configuration Screening for Tile Organization](#supplementary-note-8-pilot-configuration-screening-for-tile-organization)
- [Supplementary Note 9: Selection-Variant Screening](#supplementary-note-9-selection-variant-screening)
- [Supplementary Note 10: Additional Mathematical Details for Tile Selection and the Predictor](#supplementary-note-10-additional-mathematical-details-for-tile-selection-and-the-predictor)
- [Supplementary Note 11: Additional Tile-Selection Examples](#supplementary-note-11-additional-tile-selection-examples)
- [Supplementary Note 12: Computational Cost](#supplementary-note-12-computational-cost)
- [Supplementary Note 13: Augmentation](#supplementary-note-13-augmentation)
- [Supplementary Note 14: Embedding-Space Structure](#supplementary-note-14-embedding-space-structure)
- [Additional Figures from the Extended Manuscript](#additional-figures-from-the-extended-manuscript)
- [References](#references)

# Supplementary Note 1: Complete Random-Forest Results

Table S1 extends the main results table with the OV-only and pooled cross-validation AUCs and with two further random-sampling comparisons, Random-40% and Random (EvoPS budget). The OV-only AUCs are very wide because OV contains only nine wild-type patients, and the pooled AUC is inflated by the difference in mutation prevalence between the cohorts.

<div id="tab:app_full_results">

<table>
<caption><strong>Table S1.</strong> Random-forest AUC (95% patient-bootstrap CI) of every strategy for five-fold cross-validation on the pooled BRCA and OV patients (BRCA, OV, and pooled) and for the external LUAD cohort. “Random (EvoPS budget)” keeps a random subset of the size that EvoPS kept.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Strategy</strong></th>
<th style="text-align: center;"><strong>Tiles kept</strong></th>
<th style="text-align: center;"><strong>BRCA CV</strong></th>
<th style="text-align: center;"><strong>OV CV</strong></th>
<th style="text-align: center;"><strong>Pooled CV</strong></th>
<th style="text-align: center;"><strong>LUAD</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="6" style="text-align: left;"><em>UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">100.0%</td>
<td style="text-align: center;">0.807 [0.751, 0.858]</td>
<td style="text-align: center;">0.734 [0.603, 0.861]</td>
<td style="text-align: center;">0.851 [0.808, 0.890]</td>
<td style="text-align: center;">0.648 [0.563, 0.717]</td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;">0.807 [0.750, 0.860]</td>
<td style="text-align: center;">0.730 [0.585, 0.863]</td>
<td style="text-align: center;">0.851 [0.810, 0.890]</td>
<td style="text-align: center;">0.648 [0.576, 0.725]</td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;">3.2%</td>
<td style="text-align: center;">0.805 [0.751, 0.856]</td>
<td style="text-align: center;">0.741 [0.601, 0.865]</td>
<td style="text-align: center;">0.850 [0.811, 0.889]</td>
<td style="text-align: center;">0.648 [0.569, 0.721]</td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;">85.9%</td>
<td style="text-align: center;">0.804 [0.750, 0.855]</td>
<td style="text-align: center;">0.702 [0.533, 0.848]</td>
<td style="text-align: center;">0.848 [0.807, 0.888]</td>
<td style="text-align: center;">0.650 [0.579, 0.716]</td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;">3.4%</td>
<td style="text-align: center;">0.802 [0.747, 0.852]</td>
<td style="text-align: center;">0.688 [0.518, 0.829]</td>
<td style="text-align: center;">0.846 [0.806, 0.886]</td>
<td style="text-align: center;">0.665 [0.590, 0.737]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-RD</strong></td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;"><strong>0.823 [0.771, 0.873]</strong></td>
<td style="text-align: center;">0.730 [0.560, 0.871]</td>
<td style="text-align: center;">0.860 [0.822, 0.895]</td>
<td style="text-align: center;"><strong>0.682 [0.609, 0.750]</strong></td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-R</strong></td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;"><strong>0.832 [0.786, 0.882]</strong></td>
<td style="text-align: center;">0.672 [0.480, 0.842]</td>
<td style="text-align: center;">0.866 [0.827, 0.904]</td>
<td style="text-align: center;"><strong>0.706 [0.629, 0.776]</strong></td>
</tr>
<tr>
<td style="text-align: left;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">100.0%</td>
<td style="text-align: center;">0.842 [0.790, 0.889]</td>
<td style="text-align: center;">0.730 [0.563, 0.884]</td>
<td style="text-align: center;">0.873 [0.834, 0.910]</td>
<td style="text-align: center;">0.668 [0.598, 0.743]</td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;">0.841 [0.795, 0.890]</td>
<td style="text-align: center;">0.739 [0.578, 0.875]</td>
<td style="text-align: center;">0.873 [0.836, 0.908]</td>
<td style="text-align: center;">0.667 [0.588, 0.740]</td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;">3.7%</td>
<td style="text-align: center;">0.841 [0.789, 0.887]</td>
<td style="text-align: center;">0.732 [0.560, 0.876]</td>
<td style="text-align: center;">0.872 [0.834, 0.908]</td>
<td style="text-align: center;">0.663 [0.590, 0.734]</td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;">85.9%</td>
<td style="text-align: center;">0.837 [0.787, 0.884]</td>
<td style="text-align: center;">0.711 [0.526, 0.871]</td>
<td style="text-align: center;">0.868 [0.825, 0.905]</td>
<td style="text-align: center;">0.661 [0.584, 0.726]</td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;">4.0%</td>
<td style="text-align: center;">0.847 [0.795, 0.895]</td>
<td style="text-align: center;">0.735 [0.577, 0.887]</td>
<td style="text-align: center;">0.876 [0.840, 0.912]</td>
<td style="text-align: center;">0.708 [0.635, 0.777]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-RD</strong></td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;"><strong>0.855 [0.807, 0.899]</strong></td>
<td style="text-align: center;">0.778 [0.633, 0.912]</td>
<td style="text-align: center;">0.882 [0.844, 0.917]</td>
<td style="text-align: center;">0.693 [0.614, 0.765]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-R</strong></td>
<td style="text-align: center;">40.0%</td>
<td style="text-align: center;"><strong>0.858 [0.809, 0.902]</strong></td>
<td style="text-align: center;">0.751 [0.610, 0.875]</td>
<td style="text-align: center;">0.885 [0.853, 0.920]</td>
<td style="text-align: center;">0.704 [0.631, 0.773]</td>
</tr>
</tbody>
</table>

</div>

<figure id="fig:app_auc_forest">
<img src="figures/auc_forest.png" width="85%" />
<figcaption><strong>Figure S1.</strong> Random-forest AUC with 95% patient-bootstrap intervals for every strategy, for BRCA cross-validation and the external LUAD cohort, with UNI2-h and Virchow2 embeddings. The axis spans 0 to 100% to show that the strategies differ by a few points.</figcaption>
</figure>

## Tile-Bag Reduction, Per Cohort

Table S2 breaks the 40% retention reported in the main text down by cohort and by selector (UNI2-h; the Virchow2 counts are identical, since both selectors keep exactly 40% of each patient’s tiles regardless of embedding).

<div id="tab:app_tile_reduction">

| Cohort | Selector | All-tile count | Selected-tile count | Mean selected tiles per patient | Retention rate |
|:---|:---|:--:|:--:|:--:|:--:|
| TCGA-BRCA | MITRA-R | 2,805,259 | 1,121,991 | 4007 | 40.0% |
| TCGA-BRCA | MITRA-RD | 2,805,259 | 1,121,991 | 4007 | 40.0% |
| TCGA-OV | MITRA-R | 1,076,243 | 430,471 | 5979 | 40.0% |
| TCGA-OV | MITRA-RD | 1,076,243 | 430,471 | 5979 | 40.0% |
| TCGA-LUAD | MITRA-R | 2,338,774 | 935,431 | 4677 | 40.0% |
| TCGA-LUAD | MITRA-RD | 2,338,774 | 935,431 | 4677 | 40.0% |

**Table S2.** Tile-bag reduction achieved by the two MITRA selectors compared with the all-tile baseline, per cohort.

</div>

## Paired Comparisons

The paired patient-bootstrap differences in AUC between MITRA-RD and every other strategy, and between MITRA-R and every other strategy, are given in Tables S3 and S4. The same resampled patients were used for both strategies of a pair. Positive values mean that the first strategy is better.

<div id="tab:app_paired_v2">

<table>
<caption><strong>Table S3.</strong> Paired difference in AUC (95% patient-bootstrap CI): MITRA-RD minus each other strategy, for the BRCA patients in cross-validation, all pooled patients, and the external LUAD cohort. Bold marks a cell whose entire interval is above zero.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Strategy</strong></th>
<th style="text-align: center;"><strong>BRCA CV</strong></th>
<th style="text-align: center;"><strong>Pooled CV</strong></th>
<th style="text-align: center;"><strong>LUAD</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="4" style="text-align: left;"><em>UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;"><strong>+0.016 [+0.002, +0.033]</strong></td>
<td style="text-align: center;">+0.010 [+0.000, +0.020]</td>
<td style="text-align: center;"><strong>+0.033 [+0.015, +0.051]</strong></td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;"><strong>+0.017 [+0.001, +0.032]</strong></td>
<td style="text-align: center;"><strong>+0.010 [+0.001, +0.020]</strong></td>
<td style="text-align: center;"><strong>+0.034 [+0.015, +0.053]</strong></td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;"><strong>+0.019 [+0.003, +0.035]</strong></td>
<td style="text-align: center;"><strong>+0.012 [+0.002, +0.023]</strong></td>
<td style="text-align: center;"><strong>+0.032 [+0.014, +0.051]</strong></td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;">+0.021 [<span class="math inline">−</span>0.007, +0.049]</td>
<td style="text-align: center;">+0.014 [<span class="math inline">−</span>0.003, +0.031]</td>
<td style="text-align: center;">+0.016 [<span class="math inline">−</span>0.013, +0.046]</td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;"><strong>+0.018 [+0.003, +0.033]</strong></td>
<td style="text-align: center;"><strong>+0.011 [+0.002, +0.021]</strong></td>
<td style="text-align: center;"><strong>+0.033 [+0.013, +0.053]</strong></td>
</tr>
<tr>
<td style="text-align: left;">MITRA-R</td>
<td style="text-align: center;"><span class="math inline">−</span>0.009 [<span class="math inline">−</span>0.020, +0.000]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.005 [<span class="math inline">−</span>0.012, +0.001]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.025 [<span class="math inline">−</span>0.043, <span class="math inline">−</span>0.006]</td>
</tr>
<tr>
<td colspan="4" style="text-align: left;"><em>Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">+0.012 [<span class="math inline">−</span>0.001, +0.028]</td>
<td style="text-align: center;"><strong>+0.010 [+0.001, +0.019]</strong></td>
<td style="text-align: center;"><strong>+0.025 [+0.004, +0.044]</strong></td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;"><strong>+0.013 [+0.001, +0.027]</strong></td>
<td style="text-align: center;"><strong>+0.010 [+0.001, +0.019]</strong></td>
<td style="text-align: center;"><strong>+0.026 [+0.006, +0.048]</strong></td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;"><strong>+0.018 [+0.004, +0.032]</strong></td>
<td style="text-align: center;"><strong>+0.014 [+0.005, +0.024]</strong></td>
<td style="text-align: center;"><strong>+0.032 [+0.012, +0.054]</strong></td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;">+0.008 [<span class="math inline">−</span>0.009, +0.024]</td>
<td style="text-align: center;">+0.006 [<span class="math inline">−</span>0.004, +0.017]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.015 [<span class="math inline">−</span>0.039, +0.005]</td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;">+0.013 [+0.000, +0.028]</td>
<td style="text-align: center;"><strong>+0.010 [+0.002, +0.019]</strong></td>
<td style="text-align: center;"><strong>+0.030 [+0.011, +0.051]</strong></td>
</tr>
<tr>
<td style="text-align: left;">MITRA-R</td>
<td style="text-align: center;"><span class="math inline">−</span>0.003 [<span class="math inline">−</span>0.013, +0.006]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.003 [<span class="math inline">−</span>0.009, +0.004]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.011 [<span class="math inline">−</span>0.027, +0.004]</td>
</tr>
</tbody>
</table>

</div>

<div id="tab:app_paired_v1">

<table>
<caption><strong>Table S4.</strong> Paired difference in AUC (95% patient-bootstrap CI): MITRA-R minus each other strategy, for the BRCA patients in cross-validation, all pooled patients, and the external LUAD cohort. Bold marks a cell whose entire interval is above zero.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Strategy</strong></th>
<th style="text-align: center;"><strong>BRCA CV</strong></th>
<th style="text-align: center;"><strong>Pooled CV</strong></th>
<th style="text-align: center;"><strong>LUAD</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="4" style="text-align: left;"><em>UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;"><strong>+0.026 [+0.007, +0.047]</strong></td>
<td style="text-align: center;"><strong>+0.015 [+0.002, +0.028]</strong></td>
<td style="text-align: center;"><strong>+0.058 [+0.031, +0.087]</strong></td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;"><strong>+0.026 [+0.007, +0.046]</strong></td>
<td style="text-align: center;"><strong>+0.015 [+0.003, +0.027]</strong></td>
<td style="text-align: center;"><strong>+0.059 [+0.032, +0.087]</strong></td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;"><strong>+0.029 [+0.009, +0.048]</strong></td>
<td style="text-align: center;"><strong>+0.017 [+0.005, +0.030]</strong></td>
<td style="text-align: center;"><strong>+0.057 [+0.030, +0.085]</strong></td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;"><strong>+0.030 [+0.001, +0.058]</strong></td>
<td style="text-align: center;"><strong>+0.020 [+0.001, +0.039]</strong></td>
<td style="text-align: center;"><strong>+0.041 [+0.004, +0.075]</strong></td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;"><strong>+0.027 [+0.008, +0.047]</strong></td>
<td style="text-align: center;"><strong>+0.016 [+0.004, +0.028]</strong></td>
<td style="text-align: center;"><strong>+0.058 [+0.031, +0.087]</strong></td>
</tr>
<tr>
<td style="text-align: left;">MITRA-RD</td>
<td style="text-align: center;">+0.009 [<span class="math inline">−</span>0.000, +0.020]</td>
<td style="text-align: center;">+0.005 [<span class="math inline">−</span>0.001, +0.012]</td>
<td style="text-align: center;"><strong>+0.025 [+0.007, +0.044]</strong></td>
</tr>
<tr>
<td colspan="4" style="text-align: left;"><em>Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">+0.016 [<span class="math inline">−</span>0.001, +0.033]</td>
<td style="text-align: center;"><strong>+0.013 [+0.002, +0.024]</strong></td>
<td style="text-align: center;"><strong>+0.036 [+0.010, +0.060]</strong></td>
</tr>
<tr>
<td style="text-align: left;">Random-40%</td>
<td style="text-align: center;"><strong>+0.017 [+0.001, +0.034]</strong></td>
<td style="text-align: center;"><strong>+0.013 [+0.002, +0.023]</strong></td>
<td style="text-align: center;"><strong>+0.038 [+0.014, +0.063]</strong></td>
</tr>
<tr>
<td style="text-align: left;">ARReST</td>
<td style="text-align: center;"><strong>+0.021 [+0.003, +0.041]</strong></td>
<td style="text-align: center;"><strong>+0.017 [+0.005, +0.029]</strong></td>
<td style="text-align: center;"><strong>+0.043 [+0.018, +0.070]</strong></td>
</tr>
<tr>
<td style="text-align: left;">EvoPS</td>
<td style="text-align: center;">+0.012 [<span class="math inline">−</span>0.007, +0.029]</td>
<td style="text-align: center;">+0.009 [<span class="math inline">−</span>0.003, +0.021]</td>
<td style="text-align: center;"><span class="math inline">−</span>0.004 [<span class="math inline">−</span>0.029, +0.020]</td>
</tr>
<tr>
<td style="text-align: left;">Random (EvoPS budget)</td>
<td style="text-align: center;"><strong>+0.017 [+0.001, +0.034]</strong></td>
<td style="text-align: center;"><strong>+0.013 [+0.003, +0.024]</strong></td>
<td style="text-align: center;"><strong>+0.041 [+0.016, +0.068]</strong></td>
</tr>
<tr>
<td style="text-align: left;">MITRA-RD</td>
<td style="text-align: center;">+0.003 [<span class="math inline">−</span>0.006, +0.013]</td>
<td style="text-align: center;">+0.003 [<span class="math inline">−</span>0.004, +0.009]</td>
<td style="text-align: center;">+0.011 [<span class="math inline">−</span>0.005, +0.027]</td>
</tr>
</tbody>
</table>

</div>

# Supplementary Note 2: Generalization Panel: FDR-Corrected Comparisons

The main text’s Generalizability subsection tests 68 comparisons with the all-tiles baseline (ten labels other than TP53, two embeddings, up to two metrics, two selectors). Testing this many comparisons increases the chance of an apparently significant finding by chance alone, so we applied the Benjamini-Hochberg false discovery rate correction across all 68 at once. Table S5 lists the 29 comparisons that remained significant at adjusted $`p<0.05`$, sorted by adjusted $`p`$; all 29 are improvements over all tiles.

<div id="tab:app_panel_fdr">

| **Label** | **Embedding** | **Selector** | **Metric** | **$`\Delta`$ AUC** | **p** | **Adj. $`p`$** |
|:---|:---|:---|:---|:--:|:--:|:--:|
| Genome doubling | UNI2-h | MITRA-RD | LUAD | +0.047 | 0.0010 | 0.0045 |
| Aneuploidy | UNI2-h | MITRA-R | BRCA CV | +0.049 | 0.0010 | 0.0045 |
| Purity | UNI2-h | MITRA-R | BRCA CV | +0.058 | 0.0010 | 0.0045 |
| Ductal vs lobular | UNI2-h | MITRA-RD | BRCA CV | +0.031 | 0.0010 | 0.0045 |
| Ductal vs lobular | UNI2-h | MITRA-R | BRCA CV | +0.036 | 0.0010 | 0.0045 |
| LumA vs LumB | UNI2-h | MITRA-RD | BRCA CV | +0.035 | 0.0010 | 0.0045 |
| Aneuploidy | UNI2-h | MITRA-RD | LUAD | +0.042 | 0.0010 | 0.0045 |
| Aneuploidy | UNI2-h | MITRA-R | LUAD | +0.079 | 0.0010 | 0.0045 |
| LOH | UNI2-h | MITRA-RD | BRCA CV | +0.044 | 0.0010 | 0.0045 |
| LOH | UNI2-h | MITRA-R | BRCA CV | +0.053 | 0.0010 | 0.0045 |
| Ploidy | UNI2-h | MITRA-R | BRCA CV | +0.063 | 0.0010 | 0.0045 |
| Ploidy | UNI2-h | MITRA-RD | BRCA CV | +0.044 | 0.0010 | 0.0045 |
| Genome doubling | UNI2-h | MITRA-R | LUAD | +0.077 | 0.0010 | 0.0045 |
| Genome doubling | UNI2-h | MITRA-R | BRCA CV | +0.065 | 0.0010 | 0.0045 |
| Mutation load | UNI2-h | MITRA-R | BRCA CV | +0.047 | 0.0010 | 0.0045 |
| Aneuploidy | UNI2-h | MITRA-RD | BRCA CV | +0.033 | 0.0020 | 0.0072 |
| LumA vs LumB | UNI2-h | MITRA-R | BRCA CV | +0.059 | 0.0020 | 0.0072 |
| Mutation load | UNI2-h | MITRA-R | LUAD | +0.055 | 0.0020 | 0.0072 |
| CNV burden | UNI2-h | MITRA-R | BRCA CV | +0.040 | 0.0020 | 0.0072 |
| Genome doubling | UNI2-h | MITRA-RD | BRCA CV | +0.035 | 0.0030 | 0.0102 |
| CNV burden | UNI2-h | MITRA-R | LUAD | +0.051 | 0.0040 | 0.0124 |
| Ductal vs lobular | Virchow2 | MITRA-RD | BRCA CV | +0.013 | 0.0040 | 0.0124 |
| Basal vs rest | Virchow2 | MITRA-RD | BRCA CV | +0.012 | 0.0080 | 0.0236 |
| Mutation load | Virchow2 | MITRA-RD | LUAD | +0.026 | 0.0120 | 0.0326 |
| Genome doubling | Virchow2 | MITRA-R | BRCA CV | +0.026 | 0.0120 | 0.0326 |
| Genome doubling | Virchow2 | MITRA-RD | LUAD | +0.032 | 0.0150 | 0.0392 |
| CNV burden | UNI2-h | MITRA-RD | BRCA CV | +0.024 | 0.0180 | 0.0453 |
| Mutation load | Virchow2 | MITRA-R | LUAD | +0.036 | 0.0190 | 0.0461 |
| Purity | UNI2-h | MITRA-RD | BRCA CV | +0.025 | 0.0210 | 0.0492 |

**Table S5.** Every comparison with all tiles across the ten-label generalization panel that survives Benjamini-Hochberg correction ($`q<0.05`$ across all 68 comparisons), sorted by adjusted $`p`$.

</div>

# Supplementary Note 3: Unselected-Tiles Control

We repeated the evaluation with the complement of each selection, that is, the 60% of each patient’s tiles that MITRA-R or MITRA-RD did not select, for training the forest and for scoring held-out and external patients, with the same folds, forest, and weighting as the main comparison. Random-60% (a random 60% of each patient’s tiles) is the size-matched control. The forest had 300 trees for TP53 and 100 trees for the other labels, as in the main comparison and in Supplementary Note 2. Table S6 gives the TP53 results with UNI2-h and Virchow2, and Table S7 the BRCA CV AUC for four labels.

<div id="tab:app_unselected_tp53">

<table>
<caption><strong>Table S6.</strong> Unselected-tile control for TP53 (as in the main text, repeated for reference): AUC (95% patient-bootstrap CI) and paired difference from all tiles. Bold marks a MITRA-RD/MITRA-R value beating every other arm in that column.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Tiles used</strong></th>
<th style="text-align: center;"><strong>Share</strong></th>
<th style="text-align: center;"><strong>BRCA CV AUC</strong></th>
<th style="text-align: center;"><strong><span class="math inline"><em>Δ</em></span> vs all tiles</strong></th>
<th style="text-align: center;"><strong>LUAD AUC</strong></th>
<th style="text-align: center;"><strong><span class="math inline"><em>Δ</em></span> vs all tiles</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="6" style="text-align: left;"><em>UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">100%</td>
<td style="text-align: center;">0.807 [0.751, 0.858]</td>
<td style="text-align: center;">–</td>
<td style="text-align: center;">0.648 [0.563, 0.717]</td>
<td style="text-align: center;">–</td>
</tr>
<tr>
<td style="text-align: left;">Random-60%</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.806 [0.753, 0.855]</td>
<td style="text-align: center;">-0.001 [-0.003, +0.001]</td>
<td style="text-align: center;">0.647 [0.576, 0.724]</td>
<td style="text-align: center;">-0.001 [-0.006, +0.003]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-RD</strong></td>
<td style="text-align: center;">40%</td>
<td style="text-align: center;"><strong>0.823 [0.771, 0.873]</strong></td>
<td style="text-align: center;">+0.016 [+0.002, +0.033]</td>
<td style="text-align: center;"><strong>0.682 [0.609, 0.750]</strong></td>
<td style="text-align: center;">+0.033 [+0.016, +0.054]</td>
</tr>
<tr>
<td style="text-align: left;">MITRA-RD unselected</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.780 [0.722, 0.838]</td>
<td style="text-align: center;">-0.026 [-0.043, -0.010]</td>
<td style="text-align: center;">0.627 [0.551, 0.703]</td>
<td style="text-align: center;">-0.021 [-0.037, -0.008]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-R</strong></td>
<td style="text-align: center;">40%</td>
<td style="text-align: center;"><strong>0.832 [0.786, 0.882]</strong></td>
<td style="text-align: center;">+0.026 [+0.007, +0.046]</td>
<td style="text-align: center;"><strong>0.706 [0.629, 0.776]</strong></td>
<td style="text-align: center;">+0.058 [+0.030, +0.085]</td>
</tr>
<tr>
<td style="text-align: left;">MITRA-R unselected</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.737 [0.679, 0.794]</td>
<td style="text-align: center;">-0.070 [-0.097, -0.044]</td>
<td style="text-align: center;">0.601 [0.513, 0.686]</td>
<td style="text-align: center;">-0.048 [-0.072, -0.026]</td>
</tr>
<tr>
<td style="text-align: left;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
<td style="text-align: center;"></td>
</tr>
<tr>
<td style="text-align: left;">All tiles</td>
<td style="text-align: center;">100%</td>
<td style="text-align: center;">0.842 [0.790, 0.889]</td>
<td style="text-align: center;">–</td>
<td style="text-align: center;">0.668 [0.598, 0.743]</td>
<td style="text-align: center;">–</td>
</tr>
<tr>
<td style="text-align: left;">Random-60%</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.841 [0.794, 0.886]</td>
<td style="text-align: center;">-0.001 [-0.003, +0.001]</td>
<td style="text-align: center;">0.667 [0.596, 0.742]</td>
<td style="text-align: center;">-0.002 [-0.005, +0.002]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-RD</strong></td>
<td style="text-align: center;">40%</td>
<td style="text-align: center;"><strong>0.855 [0.807, 0.899]</strong></td>
<td style="text-align: center;">+0.012 [-0.001, +0.027]</td>
<td style="text-align: center;"><strong>0.693 [0.614, 0.765]</strong></td>
<td style="text-align: center;">+0.025 [+0.006, +0.046]</td>
</tr>
<tr>
<td style="text-align: left;">MITRA-RD unselected</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.826 [0.778, 0.874]</td>
<td style="text-align: center;">-0.016 [-0.027, -0.005]</td>
<td style="text-align: center;">0.632 [0.564, 0.704]</td>
<td style="text-align: center;">-0.037 [-0.056, -0.018]</td>
</tr>
<tr>
<td style="text-align: left;"><strong>MITRA-R</strong></td>
<td style="text-align: center;">40%</td>
<td style="text-align: center;"><strong>0.858 [0.809, 0.902]</strong></td>
<td style="text-align: center;">+0.016 [+0.000, +0.032]</td>
<td style="text-align: center;"><strong>0.704 [0.631, 0.773]</strong></td>
<td style="text-align: center;">+0.036 [+0.012, +0.062]</td>
</tr>
<tr>
<td style="text-align: left;">MITRA-R unselected</td>
<td style="text-align: center;">60%</td>
<td style="text-align: center;">0.806 [0.745, 0.856]</td>
<td style="text-align: center;">-0.036 [-0.055, -0.019]</td>
<td style="text-align: center;">0.608 [0.526, 0.686]</td>
<td style="text-align: center;">-0.060 [-0.089, -0.032]</td>
</tr>
</tbody>
</table>

</div>

<div id="tab:app_unselected_tasks">

<table>
<caption><strong>Table S7.</strong> BRCA CV AUC of the random forest trained and scored on the tiles selected by MITRA-RD or MITRA-R, on the tiles they left out, and on the reference sets, for TP53 and three further labels. Bold marks a MITRA-RD/MITRA-R value beating every other arm in that row.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Label</strong></th>
<th style="text-align: center;"><strong>All tiles</strong></th>
<th style="text-align: center;"><strong>Random-60%</strong></th>
<th style="text-align: center;"><strong>MITRA-RD</strong></th>
<th style="text-align: center;"><strong>MITRA-RD unselected</strong></th>
<th style="text-align: center;"><strong>MITRA-R</strong></th>
<th style="text-align: center;"><strong>MITRA-R unselected</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="7" style="text-align: left;"><em>UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">TP53 mutation</td>
<td style="text-align: center;">0.807</td>
<td style="text-align: center;">0.806</td>
<td style="text-align: center;"><strong>0.823</strong></td>
<td style="text-align: center;">0.780</td>
<td style="text-align: center;"><strong>0.832</strong></td>
<td style="text-align: center;">0.737</td>
</tr>
<tr>
<td style="text-align: left;">Genome doubling</td>
<td style="text-align: center;">0.728</td>
<td style="text-align: center;">0.731</td>
<td style="text-align: center;"><strong>0.763</strong></td>
<td style="text-align: center;">0.691</td>
<td style="text-align: center;"><strong>0.793</strong></td>
<td style="text-align: center;">0.637</td>
</tr>
<tr>
<td style="text-align: left;">Basal vs rest</td>
<td style="text-align: center;">0.910</td>
<td style="text-align: center;">0.911</td>
<td style="text-align: center;"><strong>0.923</strong></td>
<td style="text-align: center;">0.884</td>
<td style="text-align: center;"><strong>0.931</strong></td>
<td style="text-align: center;">0.843</td>
</tr>
<tr>
<td style="text-align: left;">Ductal vs lobular</td>
<td style="text-align: center;">0.916</td>
<td style="text-align: center;">0.915</td>
<td style="text-align: center;"><strong>0.947</strong></td>
<td style="text-align: center;">0.872</td>
<td style="text-align: center;"><strong>0.951</strong></td>
<td style="text-align: center;">0.833</td>
</tr>
<tr>
<td colspan="7" style="text-align: left;"><em>Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">TP53 mutation</td>
<td style="text-align: center;">0.842</td>
<td style="text-align: center;">0.841</td>
<td style="text-align: center;"><strong>0.855</strong></td>
<td style="text-align: center;">0.826</td>
<td style="text-align: center;"><strong>0.858</strong></td>
<td style="text-align: center;">0.806</td>
</tr>
<tr>
<td style="text-align: left;">Genome doubling</td>
<td style="text-align: center;">0.713</td>
<td style="text-align: center;">0.713</td>
<td style="text-align: center;"><strong>0.726</strong></td>
<td style="text-align: center;">0.691</td>
<td style="text-align: center;"><strong>0.739</strong></td>
<td style="text-align: center;">0.647</td>
</tr>
<tr>
<td style="text-align: left;">Basal vs rest</td>
<td style="text-align: center;">0.947</td>
<td style="text-align: center;">0.947</td>
<td style="text-align: center;"><strong>0.960</strong></td>
<td style="text-align: center;">0.923</td>
<td style="text-align: center;"><strong>0.959</strong></td>
<td style="text-align: center;">0.895</td>
</tr>
<tr>
<td style="text-align: left;">Ductal vs lobular</td>
<td style="text-align: center;">0.913</td>
<td style="text-align: center;">0.915</td>
<td style="text-align: center;"><strong>0.926</strong></td>
<td style="text-align: center;">0.898</td>
<td style="text-align: center;"><strong>0.921</strong></td>
<td style="text-align: center;">0.885</td>
</tr>
</tbody>
</table>

</div>

In each of the eight label and embedding combinations (TP53 and three further labels, genome doubling, PAM50 Basal versus the rest, and ductal versus lobular carcinoma), the BRCA CV AUC of the unselected tiles of either selector was below that of all tiles and of Random-60%, and the selected tiles of either selector were above them (Figure S2).

<figure id="fig:app_unselected_brca">
<img src="figures/unselected_brca_cv.png" />
<figcaption><strong>Figure S2.</strong> BRCA CV AUC (95% patient-bootstrap CI) of the random forest trained and scored on all tiles, a random 40% or 60% of the tiles, the 40% of tiles selected by MITRA-RD or MITRA-R, and the 60% they left out (unselected), for TP53 and three further labels with UNI2-h (top) and Virchow2 (bottom) embeddings. The dotted line is chance.</figcaption>
</figure>

For the two labels that have an external cohort (TP53 and genome doubling), the LUAD AUC showed the same ordering (Figure S3). For genome doubling with UNI2-h, the LUAD AUC was 0.663 for all tiles, 0.667 for Random-60%, 0.710 and 0.740 for the tiles selected by MITRA-RD and MITRA-R, and 0.622 and 0.565 for the tiles they left out; with Virchow2 the values were 0.695, 0.727, 0.727, 0.724, 0.656, and 0.633.

<figure id="fig:app_unselected_luad">
<img src="figures/unselected_luad.png" width="75%" />
<figcaption><strong>Figure S3.</strong> LUAD AUC (95% patient-bootstrap CI) of the random forest trained and scored on the tiles selected by MITRA-RD or MITRA-R and on the tiles they left out, with all tiles and random subsets as references, for TP53 and genome doubling, with UNI2-h (top) and Virchow2 (bottom).</figcaption>
</figure>

In every one of the eight label and embedding combinations, the BRCA CV AUC of the unselected tiles of MITRA-R was lower than that of the unselected tiles of MITRA-RD, which was lower than that of all tiles and of Random-60%, and the selected tiles of both selectors scored above all tiles and Random-60%. Single-arm AUC intervals overlap, as in the main comparison, so the paired differences (main text and Supplementary Note 1) are the appropriate comparison.

# Supplementary Note 4: Tile Budget and Ranker/Clustering Split

## Tile Budget

Both selectors were run with budgets between 5% and 40% of the tiles (screening forest, UNI2-h, three fold seeds). For MITRA-RD the ranker and clustering shares were kept at one half each. The AUCs are flat across budgets, and MITRA-R is at least as good as MITRA-RD at every budget. LUAD AUC rose slightly as fewer tiles were kept; this was an observation and was not used to choose a budget. A 50% point was added later as a single estimate (no repeat seeds, no bootstrap CI), marked below with a dagger.

<div id="tab:app_budget">

<table>
<caption><strong>Table S8.</strong> Tile budget: BRCA CV AUC and LUAD AUC of MITRA-RD and MITRA-R at 5% to 50% of each patient’s tiles (UNI2-h, screening forest).</caption>
<thead>
<tr>
<th style="text-align: left;"></th>
<th colspan="2" style="text-align: center;">MITRA-RD</th>
<th colspan="2" style="text-align: center;">MITRA-R</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;"><span>2-3</span>(lr)<span>4-5</span> <strong>Tiles kept</strong></td>
<td style="text-align: center;">BRCA CV</td>
<td style="text-align: center;">LUAD</td>
<td style="text-align: center;">BRCA CV</td>
<td style="text-align: center;">LUAD</td>
</tr>
<tr>
<td style="text-align: left;">5%</td>
<td style="text-align: center;">0.833</td>
<td style="text-align: center;">0.700</td>
<td style="text-align: center;">0.841</td>
<td style="text-align: center;">0.739</td>
</tr>
<tr>
<td style="text-align: left;">10%</td>
<td style="text-align: center;">0.834</td>
<td style="text-align: center;">0.698</td>
<td style="text-align: center;">0.841</td>
<td style="text-align: center;">0.738</td>
</tr>
<tr>
<td style="text-align: left;">20%</td>
<td style="text-align: center;">0.835</td>
<td style="text-align: center;">0.699</td>
<td style="text-align: center;">0.839</td>
<td style="text-align: center;">0.728</td>
</tr>
<tr>
<td style="text-align: left;">30%</td>
<td style="text-align: center;">0.832</td>
<td style="text-align: center;">0.696</td>
<td style="text-align: center;">0.837</td>
<td style="text-align: center;">0.714</td>
</tr>
<tr>
<td style="text-align: left;">40%</td>
<td style="text-align: center;">0.829</td>
<td style="text-align: center;">0.692</td>
<td style="text-align: center;">0.838</td>
<td style="text-align: center;">0.707</td>
</tr>
<tr>
<td style="text-align: left;">50%<span class="math inline"><sup>†</sup></span></td>
<td style="text-align: center;">0.822</td>
<td style="text-align: center;">0.689</td>
<td style="text-align: center;">0.839</td>
<td style="text-align: center;">0.702</td>
</tr>
</tbody>
</table>

</div>

<figure id="fig:app_perf_vs_k">
<img src="figures/perf_vs_k.png" />
<figcaption><strong>Figure S4.</strong> AUC as a function of the fraction of tiles kept, for MITRA-R, MITRA-RD, and random subsets, with UNI2-h and Virchow2 embeddings (screening forest, three fold seeds). Virchow2 uses a shallower forest, so curves should be compared within a panel. Whiskers are 95% confidence intervals.</figcaption>
</figure>

## Ranker/Clustering Split at a Fixed 40% Budget

MITRA-RD splits its 40% budget into 20% from the ranker and 20% from clustering, and MITRA-R is the end point with 40% from the ranker and none from clustering. We filled in two points between them (30% and 10%, and 35% and 5%) with the same clustering configuration, so that only the split changes, and evaluated them with the main protocol.

<div id="tab:app_split">

<table>
<caption><strong>Table S9.</strong> Ranker/clustering split of the 40% budget: BRCA CV AUC and LUAD AUC (scikit-learn forest).</caption>
<thead>
<tr>
<th style="text-align: left;"></th>
<th colspan="2" style="text-align: center;">UNI2-h</th>
<th colspan="2" style="text-align: center;">Virchow2</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;"><span>2-3</span>(lr)<span>4-5</span> <strong>Ranker / clustering</strong></td>
<td style="text-align: center;">BRCA CV</td>
<td style="text-align: center;">LUAD</td>
<td style="text-align: center;">BRCA CV</td>
<td style="text-align: center;">LUAD</td>
</tr>
<tr>
<td style="text-align: left;">20% / 20% (MITRA-RD)</td>
<td style="text-align: center;">0.823</td>
<td style="text-align: center;">0.682</td>
<td style="text-align: center;">0.855</td>
<td style="text-align: center;">0.693</td>
</tr>
<tr>
<td style="text-align: left;">30% / 10%</td>
<td style="text-align: center;">0.831</td>
<td style="text-align: center;">0.696</td>
<td style="text-align: center;">0.857</td>
<td style="text-align: center;">0.703</td>
</tr>
<tr>
<td style="text-align: left;">35% / 5%</td>
<td style="text-align: center;">0.832</td>
<td style="text-align: center;">0.701</td>
<td style="text-align: center;">0.859</td>
<td style="text-align: center;">0.709</td>
</tr>
<tr>
<td style="text-align: left;">40% / 0% (MITRA-R)</td>
<td style="text-align: center;">0.832</td>
<td style="text-align: center;">0.706</td>
<td style="text-align: center;">0.858</td>
<td style="text-align: center;">0.704</td>
</tr>
</tbody>
</table>

</div>

The AUC rises steadily as more of the budget goes to the ranker and less to clustering, in both embeddings, with no dip and no intermediate optimum. Each point of budget handed to clustering instead of the ranker costs a small, fairly even amount of accuracy. This is the clearest evidence that the clustering share does not add information that the ranker does not already provide, and it is the basis for the discussion in the main text.

The split ablation also shows that the cost of MITRA-RD comes from running clustering at all, not from clustering’s share of the budget: any split with a nonzero clustering share pays close to the same per-patient dimensionality-reduction and HDBSCAN cost as the released 20/20 split (38 minutes with UNI2-h and 60 minutes with Virchow2 for all 552 patients, main text), while the 40/0 ranker-only split pays almost none of it.

# Supplementary Note 5: Tile Generation Audit

A first version of this study capped every slide’s bag at 2,000 randomly chosen tiles and used a stricter quality-filter set (grey-level contrast standard deviation below 30, and a pen-mark filter). An audit of six slides (two TCGA-BRCA, three TCGA-OV, one TCGA-LUAD) found that the cap discarded 8 to 35% of a large slide’s tissue and that the contrast and pen-mark filters rejected ordinary, informative tumor and stroma tissue in connected regions. Both were fixed for the study reported in this paper (Methods): the cap was removed entirely, and the filter set was reduced to a large-background filter, a low-saturation filter (blank glass), a blur filter, and a much more modest contrast threshold (grey-level standard deviation below 8, not 30); the pen-mark filter, an intensity-blank filter, an edge-density filter and a tissue-fraction filter are off. Every kept tile of every slide is embedded – the bag *is* the slide.

The same six slides were re-tiled with the final filters and no cap, deciding every grid cell, against the same independent tissue estimate used before (Otsu threshold on the saturation of a slide thumbnail; a grid cell is a "tissue cell" when at least half its pixels are tissue). Table S10 gives, per slide, the number of tissue cells, the share kept under the old (capped, stricter-filter) pipeline, the share kept under the final pipeline used in this paper, and the resulting bag size.

<div id="tab:app_tile_audit">

| **Slide** | **Tissue cells** | **Kept, old pipeline** | **Kept, final pipeline** | **Bag size, final** |
|:---|:--:|:--:|:--:|:--:|
| TCGA-A2-A0T4 (BRCA) | 5,104 | 35% | 100% | 5,585 |
| TCGA-PE-A5DD (BRCA) | 7,085 | 29% | 100% | 7,116 |
| TCGA-23-1023 (OV) | 17,529 | 11% | 99% | 18,417 |
| TCGA-23-1114 (OV) | 23,069 | 8% | 94% | 23,725 |
| TCGA-25-1323 (OV) | 12,024 | 11% | 100% | 17,394 |
| TCGA-05-4405 (LUAD) | 2,207 | 85% | 100% | 2,377 |

**Table S10.** Fate of the tissue cells (grid cells of 256 px at 0.5 $`\mu`$m/px with at least 50% tissue pixels in an independent thumbnail estimate) of six audited slides. “Old pipeline” is the 2,000-tile cap with the stricter contrast/pen-mark filters; “final pipeline” is the uncapped, relaxed-filter pipeline used throughout this paper. The last column gives the resulting bag size (tiles) under the final pipeline.

</div>

Removing the cap and relaxing the filters resolves both problems the audit found. Every slide’s bag now holds essentially all of its tissue: on average 98.8% of tissue cells are kept (99.8% at a stricter 80%-tissue threshold), against 8 to 79% under the old pipeline (Figure S5 shows the final pipeline’s near-complete coverage). The modest contrast threshold no longer removes dense stroma: across the six slides it rejects at most 0.6% of tissue cells (TCGA-23-1114; zero on the other five), against 2 to 36% at the old threshold. TCGA-23-1114 is the one slide with a visible rejection rate under the final pipeline (5.6% of tissue cells, mostly low saturation and blur); the rejected tiles we inspected are genuinely faint or out-of-focus edge tissue, not the systematic loss of ordinary tumor/stroma seen under the old filters (Figure S6).

<figure id="fig:app_audit_map">
<img src="figures/audit_map_v2_TCGA-A2-A0T4.png" />
<figcaption><strong>Figure S5.</strong> Audit of TCGA-A2-A0T4 under the final pipeline. Left: the slide. Middle: the independent tissue estimate. Right: the fate of every grid cell – almost the entire tissue region is kept (green); no old-pipeline-style rejection region remains.</figcaption>
</figure>

<figure id="fig:app_audit_examples">
<img src="figures/audit_rejected_v2_TCGA-23-1114.png" />
<figcaption><strong>Figure S6.</strong> Random tiles rejected by the final pipeline in TCGA-23-1114, the one audited slide with a visible rejection rate under the new filters, by reason. The rejected tiles are faint or out-of-focus edge tissue, not the systematic dense-stroma loss the old contrast/pen-mark filters produced.</figcaption>
</figure>

Because the bag now matches the slide, tissue composition in every analysis in this paper – including the tissue-composition permutation test (Results) – describes what a pathologist would see on the slide, not an artifact of a 2,000-tile random sample. This is the fix an earlier version of this audit called for; every result in this paper, including the whole-slide selection figures, is computed on the uncapped, relaxed-filter tiling.

# Supplementary Note 6: Extended Tissue-Composition Analysis

For each patient, selected tiles were compared with random draws of the same size from all of the patient’s tiles using a permutation test. The null distribution was generated by repeatedly sampling the same number of tiles from the patient’s tiles and recomputing the share of each tissue class; the draws were made exactly with the multivariate hypergeometric distribution, so that the four classes are handled jointly. We used $`100{,}000`$ permutations per patient and method. The patient-level two-sided permutation $`p`$-value was computed from this null distribution. Drawing from all tiles, rather than from the non-selected tiles only, allows selections that keep most of the tiles, such as ARReST, to be tested.

To summarize consistency across patients, we report the number of patients with $`p<0.05`$ in each direction and the mean cohort-level difference. As an additional cohort-level diagnostic, patient-level two-sided permutation $`p`$-values were combined using Fisher’s method,

``` math
X^2
=
-2
\sum_{i=1}^{n}
\log(p_i),
```

where $`p_i`$ is the patient-level permutation $`p`$-value and $`n`$ is the number of patients. Under the null hypothesis, $`X^2`$ follows a chi-square distribution with $`2n`$ degrees of freedom. Because $`n`$ is large, the combined Fisher $`p`$-values are extremely small whenever patient-level effects are directionally consistent, and they should be interpreted as evidence of cohort-level consistency rather than as effect sizes.

Tissue classes were assigned per tile with the BCSS-trained TIAToolbox segmentation model. For TCGA-BRCA and TCGA-OV they were computed with the original tile images. The LUAD tile images had been deleted after embedding, so each LUAD slide was downloaded again, tiled with the same settings (the same tiles were obtained, and the labels of the three slides whose tiles were still available agreed with the earlier segmentation for every tile), segmented, and its tiles deleted.

<div id="tab:app_tissue_composition_extended">

<table>
<caption><strong>Table S11.</strong> Tissue-class composition compared across every strategy, in every cohort and for both embeddings: mean share (%) among all tiles, and the shift from the random-draw null in percentage points (<span class="math inline"><em>Δ</em></span>) for ARReST, EvoPS, MITRA-R, and MITRA-RD. This is the all-baselines comparison behind the main text’s tumor/stroma summary (Table 3 there, UNI2-h only); here every strategy, every class, and both embeddings are given side by side. TCGA-BRCA <span class="math inline"><em>n</em> = 280</span>, TCGA-OV <span class="math inline"><em>n</em> = 72</span>, TCGA-LUAD <span class="math inline"><em>n</em> = 200</span>.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Class</strong></th>
<th style="text-align: center;"><strong>All (%)</strong></th>
<th style="text-align: center;"><strong>ARReST (<span class="math inline"><em>Δ</em></span>)</strong></th>
<th style="text-align: center;"><strong>EvoPS (<span class="math inline"><em>Δ</em></span>)</strong></th>
<th style="text-align: center;"><strong>MITRA-R (<span class="math inline"><em>Δ</em></span>)</strong></th>
<th style="text-align: center;"><strong>MITRA-RD (<span class="math inline"><em>Δ</em></span>)</strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-BRCA, UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">25.4</td>
<td style="text-align: center;">+1.4</td>
<td style="text-align: center;">-0.5</td>
<td style="text-align: center;">+20.8</td>
<td style="text-align: center;">+11.8</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">70.2</td>
<td style="text-align: center;">-1.4</td>
<td style="text-align: center;">+0.4</td>
<td style="text-align: center;">-18.9</td>
<td style="text-align: center;">-11.0</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">1.9</td>
<td style="text-align: center;">+0.0</td>
<td style="text-align: center;">+0.2</td>
<td style="text-align: center;">-0.7</td>
<td style="text-align: center;">-0.4</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">2.6</td>
<td style="text-align: center;">+0.0</td>
<td style="text-align: center;">-0.1</td>
<td style="text-align: center;">-1.1</td>
<td style="text-align: center;">-0.5</td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-OV, UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">36.2</td>
<td style="text-align: center;">+0.8</td>
<td style="text-align: center;">-0.8</td>
<td style="text-align: center;">+25.6</td>
<td style="text-align: center;">+12.7</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">56.9</td>
<td style="text-align: center;">-0.9</td>
<td style="text-align: center;">+0.7</td>
<td style="text-align: center;">-23.6</td>
<td style="text-align: center;">-11.4</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">1.5</td>
<td style="text-align: center;">+0.0</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">-0.0</td>
<td style="text-align: center;">-0.1</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">5.3</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">-0.0</td>
<td style="text-align: center;">-2.0</td>
<td style="text-align: center;">-1.2</td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-LUAD, UNI2-h</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">30.7</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">-0.5</td>
<td style="text-align: center;">+16.2</td>
<td style="text-align: center;">+8.1</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">49.5</td>
<td style="text-align: center;">-0.0</td>
<td style="text-align: center;">+4.3</td>
<td style="text-align: center;">-10.1</td>
<td style="text-align: center;">-4.5</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">4.8</td>
<td style="text-align: center;">+0.0</td>
<td style="text-align: center;">+0.2</td>
<td style="text-align: center;">-0.3</td>
<td style="text-align: center;">+0.2</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">15.1</td>
<td style="text-align: center;">-0.1</td>
<td style="text-align: center;">-4.0</td>
<td style="text-align: center;">-5.8</td>
<td style="text-align: center;">-3.8</td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-BRCA, Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">25.4</td>
<td style="text-align: center;">-2.0</td>
<td style="text-align: center;">-2.3</td>
<td style="text-align: center;">+15.9</td>
<td style="text-align: center;">+7.7</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">70.2</td>
<td style="text-align: center;">+2.1</td>
<td style="text-align: center;">+2.9</td>
<td style="text-align: center;">-15.2</td>
<td style="text-align: center;">-7.6</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">1.9</td>
<td style="text-align: center;">+0.2</td>
<td style="text-align: center;">-0.3</td>
<td style="text-align: center;">-0.7</td>
<td style="text-align: center;">-0.3</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">2.6</td>
<td style="text-align: center;">-0.2</td>
<td style="text-align: center;">-0.3</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">+0.2</td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-OV, Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">36.2</td>
<td style="text-align: center;">-5.3</td>
<td style="text-align: center;">-0.7</td>
<td style="text-align: center;">+11.7</td>
<td style="text-align: center;">+2.8</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">56.9</td>
<td style="text-align: center;">+5.4</td>
<td style="text-align: center;">+0.8</td>
<td style="text-align: center;">-9.1</td>
<td style="text-align: center;">-1.3</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">1.5</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">-0.0</td>
<td style="text-align: center;">-0.2</td>
<td style="text-align: center;">-0.4</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">5.3</td>
<td style="text-align: center;">-0.2</td>
<td style="text-align: center;">-0.1</td>
<td style="text-align: center;">-2.4</td>
<td style="text-align: center;">-1.2</td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>TCGA-LUAD, Virchow2</em></td>
</tr>
<tr>
<td style="text-align: left;">Tumor</td>
<td style="text-align: center;">30.7</td>
<td style="text-align: center;">-0.6</td>
<td style="text-align: center;">+8.0</td>
<td style="text-align: center;">+15.0</td>
<td style="text-align: center;">+7.3</td>
</tr>
<tr>
<td style="text-align: left;">Stroma</td>
<td style="text-align: center;">49.5</td>
<td style="text-align: center;">+1.1</td>
<td style="text-align: center;">+2.9</td>
<td style="text-align: center;">-9.3</td>
<td style="text-align: center;">-4.1</td>
</tr>
<tr>
<td style="text-align: left;">Inflammatory</td>
<td style="text-align: center;">4.8</td>
<td style="text-align: center;">+0.1</td>
<td style="text-align: center;">-2.8</td>
<td style="text-align: center;">-0.5</td>
<td style="text-align: center;">-0.2</td>
</tr>
<tr>
<td style="text-align: left;">Necrosis</td>
<td style="text-align: center;">15.1</td>
<td style="text-align: center;">-0.7</td>
<td style="text-align: center;">-8.1</td>
<td style="text-align: center;">-5.2</td>
<td style="text-align: center;">-3.1</td>
</tr>
</tbody>
</table>

</div>

The tumor enrichment and stromal depletion of MITRA-R are present in every cohort and both embeddings. MITRA-RD shows the same pattern with UNI2-h, and with Virchow2 in BRCA and LUAD, but with Virchow2 it does not enrich tumor tiles in OV. The ARReST selection stays close to the composition of all tiles with UNI2-h and is tumor-depleting with Virchow2 in BRCA and OV ($`-11`$ to $`-19`$ points), and EvoPS has no consistent direction; Table S11 above gives the tumor-share differences (and every other class) for every strategy.

# Supplementary Note 7: Additional Pseudo-Expression and Pathway Results

## Gene-level and pathway-level results in TCGA-LUAD

For every patient we computed, for each of the 2,000 genes, Cohen’s $`d`$ between the inferred expression of the patient’s selected and unselected tiles, and the mean inferred expression of each group. Across patients, genes were tested with the Wilcoxon signed-rank test on the paired patient means (Benjamini-Hochberg correction over 2,000 genes) and summarized by the patient-averaged $`d`$ and by the rank difference: the difference between the mean rank-normalized expression of the selected and of the unselected tiles of a patient (ranks within the slide, 0 to 1), averaged over patients, with the share of patients in whom it was positive. Hallmark set scores are the mean over the set’s genes (at least five in the vocabulary) of the cohort-standardized expression of the group means; they were tested in the same paired way, with the correction over the 50 sets. Table S12 gives the genes with the largest rank differences, Table S13 the rank differences of genes related to lung adenocarcinoma and to TP53, and Table S14 the sets with the largest changes, for MITRA-R and MITRA-RD; Figures S7 and S8 show the plots for the lung-related genes (MITRA-R) and for MITRA-RD.

<div id="tab:app_seal_genes">

<table>
<caption><strong>Table S12.</strong> Genes with the largest rank difference between selected and unselected tiles in TCGA-LUAD (200 patients; six higher and six lower in the selected tiles, among the genes with an adjusted <span class="math inline"><em>p</em> &lt; 0.05</span>). The rank difference is the mean over patients of the mean rank-normalized expression of the selected minus that of the unselected tiles; “patients higher” is the share of patients in whom it is positive; <span class="math inline"><em>d</em></span> is Cohen’s <span class="math inline"><em>d</em></span> averaged over patients.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Gene</strong></th>
<th style="text-align: left;"><strong>Direction</strong></th>
<th style="text-align: center;"><strong>Rank difference</strong></th>
<th style="text-align: center;"><strong>Patients higher</strong></th>
<th style="text-align: center;"><strong>Mean <span class="math inline"><em>d</em></span></strong></th>
<th style="text-align: center;"><strong>Adj. <span class="math inline"><em>p</em></span></strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="6" style="text-align: left;"><em>MITRA-R</em></td>
</tr>
<tr>
<td style="text-align: left;">PSTPIP1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.228</td>
<td style="text-align: center;">96%</td>
<td style="text-align: center;">+0.95</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">SET</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.226</td>
<td style="text-align: center;">96%</td>
<td style="text-align: center;">+0.94</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">TPRG1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.226</td>
<td style="text-align: center;">97%</td>
<td style="text-align: center;">+0.93</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">ASGR1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.225</td>
<td style="text-align: center;">96%</td>
<td style="text-align: center;">+0.92</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">FGF9</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.224</td>
<td style="text-align: center;">98%</td>
<td style="text-align: center;">+0.92</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">STAG2</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.223</td>
<td style="text-align: center;">97%</td>
<td style="text-align: center;">+0.90</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">MYO1F</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.233</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-0.89</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">HIP1</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.233</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-0.88</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">NCOA2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.231</td>
<td style="text-align: center;">2%</td>
<td style="text-align: center;">-0.91</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">RGS2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.231</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-0.91</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">EGLN3</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.230</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-0.90</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">FXYD2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.227</td>
<td style="text-align: center;">6%</td>
<td style="text-align: center;">-0.89</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>MITRA-RD</em></td>
</tr>
<tr>
<td style="text-align: left;">MT1F</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.116</td>
<td style="text-align: center;">90%</td>
<td style="text-align: center;">+0.43</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">PSTPIP1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.115</td>
<td style="text-align: center;">90%</td>
<td style="text-align: center;">+0.45</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">ASGR1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.115</td>
<td style="text-align: center;">88%</td>
<td style="text-align: center;">+0.44</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">WNT4</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.114</td>
<td style="text-align: center;">88%</td>
<td style="text-align: center;">+0.41</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">KRT16</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.112</td>
<td style="text-align: center;">92%</td>
<td style="text-align: center;">+0.42</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">FGF9</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.111</td>
<td style="text-align: center;">88%</td>
<td style="text-align: center;">+0.42</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">FXYD2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.129</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.45</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">NT5DC2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.124</td>
<td style="text-align: center;">6%</td>
<td style="text-align: center;">-0.43</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">FOXP3</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.124</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.43</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">GNAL</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.124</td>
<td style="text-align: center;">9%</td>
<td style="text-align: center;">-0.45</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">MAPK1</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.124</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.43</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">RGS2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.123</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.43</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
</tbody>
</table>

</div>

<div id="tab:app_seal_lung">

<table>
<caption><strong>Table S13.</strong> Rank difference of genes related to lung adenocarcinoma and to TP53 in TCGA-LUAD (all in the 2<span>,</span>000-gene vocabulary).</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Gene</strong></th>
<th colspan="2" style="text-align: center;">MITRA-R</th>
<th colspan="2" style="text-align: center;">MITRA-RD</th>
</tr>
</thead>
<tbody>
<tr>
<td style="text-align: left;"><span>2-3</span>(lr)<span>4-5</span></td>
<td style="text-align: center;">Rank difference</td>
<td style="text-align: center;">Patients higher</td>
<td style="text-align: center;">Rank difference</td>
<td style="text-align: center;">Patients higher</td>
</tr>
<tr>
<td style="text-align: left;">TP53</td>
<td style="text-align: center;">+0.159</td>
<td style="text-align: center;">90%</td>
<td style="text-align: center;">+0.075</td>
<td style="text-align: center;">79%</td>
</tr>
<tr>
<td style="text-align: left;">KRAS</td>
<td style="text-align: center;">-0.189</td>
<td style="text-align: center;">7%</td>
<td style="text-align: center;">-0.093</td>
<td style="text-align: center;">14%</td>
</tr>
<tr>
<td style="text-align: left;">EGFR</td>
<td style="text-align: center;">-0.139</td>
<td style="text-align: center;">10%</td>
<td style="text-align: center;">-0.072</td>
<td style="text-align: center;">18%</td>
</tr>
<tr>
<td style="text-align: left;">KEAP1</td>
<td style="text-align: center;">-0.175</td>
<td style="text-align: center;">5%</td>
<td style="text-align: center;">-0.102</td>
<td style="text-align: center;">10%</td>
</tr>
<tr>
<td style="text-align: left;">STK11</td>
<td style="text-align: center;">+0.093</td>
<td style="text-align: center;">78%</td>
<td style="text-align: center;">+0.029</td>
<td style="text-align: center;">64%</td>
</tr>
<tr>
<td style="text-align: left;">RB1</td>
<td style="text-align: center;">-0.125</td>
<td style="text-align: center;">10%</td>
<td style="text-align: center;">-0.064</td>
<td style="text-align: center;">16%</td>
</tr>
</tbody>
</table>

</div>

<div id="tab:app_seal_hallmark">

<table>
<caption><strong>Table S14.</strong> Hallmark gene sets with the largest changes between selected and unselected tiles in TCGA-LUAD (five largest increases and five largest decreases for each selector). The difference is in cohort-standardized expression units; the number of patients with a higher score in the selected tiles is out of 200.</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Hallmark set</strong></th>
<th style="text-align: center;"><strong>Genes</strong></th>
<th style="text-align: center;"><strong>Mean difference</strong></th>
<th style="text-align: center;"><strong>Patients higher</strong></th>
<th style="text-align: center;"><strong>Adj. <span class="math inline"><em>p</em></span></strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="5" style="text-align: left;"><em>MITRA-R</em></td>
</tr>
<tr>
<td style="text-align: left;">Spermatogenesis</td>
<td style="text-align: center;">16</td>
<td style="text-align: center;">+0.199</td>
<td style="text-align: center;">179/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">TNF<span class="math inline"><em>α</em></span> signaling via NF-<span class="math inline"><em>κ</em></span>B</td>
<td style="text-align: center;">61</td>
<td style="text-align: center;">+0.073</td>
<td style="text-align: center;">138/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Heme Metabolism</td>
<td style="text-align: center;">24</td>
<td style="text-align: center;">+0.052</td>
<td style="text-align: center;">132/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">UV response (up)</td>
<td style="text-align: center;">23</td>
<td style="text-align: center;">+0.045</td>
<td style="text-align: center;">133/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Dna Repair</td>
<td style="text-align: center;">19</td>
<td style="text-align: center;">+0.044</td>
<td style="text-align: center;">121/200</td>
<td style="text-align: center;">0.0004</td>
</tr>
<tr>
<td style="text-align: left;">Glycolysis</td>
<td style="text-align: center;">23</td>
<td style="text-align: center;">-0.192</td>
<td style="text-align: center;">18/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Oxidative Phosphorylation</td>
<td style="text-align: center;">8</td>
<td style="text-align: center;">-0.150</td>
<td style="text-align: center;">31/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">WNT-<span class="math inline"><em>β</em></span>-catenin signaling</td>
<td style="text-align: center;">17</td>
<td style="text-align: center;">-0.121</td>
<td style="text-align: center;">34/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Interferon Alpha Response</td>
<td style="text-align: center;">24</td>
<td style="text-align: center;">-0.115</td>
<td style="text-align: center;">45/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Protein Secretion</td>
<td style="text-align: center;">6</td>
<td style="text-align: center;">-0.106</td>
<td style="text-align: center;">64/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td colspan="5" style="text-align: left;"><em>MITRA-RD</em></td>
</tr>
<tr>
<td style="text-align: left;">Spermatogenesis</td>
<td style="text-align: center;">16</td>
<td style="text-align: center;">+0.077</td>
<td style="text-align: center;">147/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">TNF<span class="math inline"><em>α</em></span> signaling via NF-<span class="math inline"><em>κ</em></span>B</td>
<td style="text-align: center;">61</td>
<td style="text-align: center;">+0.024</td>
<td style="text-align: center;">118/200</td>
<td style="text-align: center;">0.0027</td>
</tr>
<tr>
<td style="text-align: left;">Pancreas Beta Cells</td>
<td style="text-align: center;">7</td>
<td style="text-align: center;">+0.018</td>
<td style="text-align: center;">115/200</td>
<td style="text-align: center;">0.1024</td>
</tr>
<tr>
<td style="text-align: left;">Heme Metabolism</td>
<td style="text-align: center;">24</td>
<td style="text-align: center;">+0.009</td>
<td style="text-align: center;">100/200</td>
<td style="text-align: center;">0.3716</td>
</tr>
<tr>
<td style="text-align: left;">UV response (up)</td>
<td style="text-align: center;">23</td>
<td style="text-align: center;">+0.008</td>
<td style="text-align: center;">108/200</td>
<td style="text-align: center;">0.3050</td>
</tr>
<tr>
<td style="text-align: left;">Glycolysis</td>
<td style="text-align: center;">23</td>
<td style="text-align: center;">-0.107</td>
<td style="text-align: center;">26/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Protein Secretion</td>
<td style="text-align: center;">6</td>
<td style="text-align: center;">-0.090</td>
<td style="text-align: center;">64/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Oxidative Phosphorylation</td>
<td style="text-align: center;">8</td>
<td style="text-align: center;">-0.087</td>
<td style="text-align: center;">48/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">Fatty Acid Metabolism</td>
<td style="text-align: center;">29</td>
<td style="text-align: center;">-0.070</td>
<td style="text-align: center;">41/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">WNT-<span class="math inline"><em>β</em></span>-catenin signaling</td>
<td style="text-align: center;">17</td>
<td style="text-align: center;">-0.070</td>
<td style="text-align: center;">52/200</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
</tbody>
</table>

</div>

<figure id="fig:app_seal_lung_v1">
<img src="figures/seal_lung_genes.png" />
<figcaption><strong>Figure S7.</strong> As the top-gene figure of the main text, for genes related to lung adenocarcinoma and to TP53 (MITRA-R, TCGA-LUAD).</figcaption>
</figure>

<figure id="fig:app_seal_genes_v2">
<img src="figures/seal_top_genes_v2.png" />
<figcaption><strong>Figure S8.</strong> As the top-gene figure of the main text, for MITRA-RD in TCGA-LUAD.</figcaption>
</figure>

## Gene-set tests against the other genes

To ask whether any pathway was more affected than the other genes, we ranked all 2,000 genes by their patient-averaged $`d`$ and compared the genes of each set with the remaining genes (two-sided Mann-Whitney test, Benjamini-Hochberg correction within each of the MSigDB Hallmark, Reactome 2022, and KEGG 2021 libraries, sets with 5 to 500 genes in the vocabulary; 50, 818, and 250 sets). This test is relative to the other genes and so does not depend on the shift that all inferred expression shares. No set reached an adjusted $`p<0.05`$ for either selector in either cohort (0 of 1,118 sets in each case). The gene-set libraries were taken from Enrichr (E. Y. Chen et al. 2013; Kuleshov et al. 2016) (Reactome (Gillespie et al. 2022) and KEGG (Kanehisa and Goto 2000)) and MSigDB (Liberzon et al. 2015).

## Replication in TCGA-OV

The analysis was repeated in the training cohort TCGA-OV (72 patients, SEAL computed for up to 3,000 random tiles per slide). For MITRA-R, 1,736 genes differed at an adjusted $`p<0.05`$ (1,024 higher in the selected tiles, 59%), and 40 of the 50 Hallmark sets; for MITRA-RD the numbers were 1,633 genes (894 higher, 55%) and 21 sets. A majority of the significant genes was higher in the selected tiles in OV for both selectors, a common shift that was weaker in LUAD (48% and 44% higher for MITRA-R and MITRA-RD). The patient-averaged effect sizes of the genes agreed closely between the two cohorts (Spearman correlation 0.88 for MITRA-R and 0.83 for MITRA-RD over the 2,000 genes), the Hallmark set changes were rank-correlated (0.83 and 0.74), and glycolysis and oxidative phosphorylation were the two largest decreases in both cohorts for both selectors. As in LUAD, no gene set was singled out by the test against the other genes (0 of 1,118 sets). Table S15 gives the OV genes with the largest rank differences, as Table S12 does for LUAD.

<div id="tab:app_seal_genes_ov">

<table>
<caption><strong>Table S15.</strong> Genes with the largest rank difference between selected and unselected tiles in TCGA-OV (72 patients; six higher and six lower in the selected tiles, among the genes with an adjusted <span class="math inline"><em>p</em> &lt; 0.05</span>).</caption>
<thead>
<tr>
<th style="text-align: left;"><strong>Gene</strong></th>
<th style="text-align: left;"><strong>Direction</strong></th>
<th style="text-align: center;"><strong>Rank difference</strong></th>
<th style="text-align: center;"><strong>Patients higher</strong></th>
<th style="text-align: center;"><strong>Mean <span class="math inline"><em>d</em></span></strong></th>
<th style="text-align: center;"><strong>Adj. <span class="math inline"><em>p</em></span></strong></th>
</tr>
</thead>
<tbody>
<tr>
<td colspan="6" style="text-align: left;"><em>MITRA-R</em></td>
</tr>
<tr>
<td style="text-align: left;">STAG2</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.315</td>
<td style="text-align: center;">100%</td>
<td style="text-align: center;">+1.52</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">AIF1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.314</td>
<td style="text-align: center;">100%</td>
<td style="text-align: center;">+1.46</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">TPRG1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.309</td>
<td style="text-align: center;">97%</td>
<td style="text-align: center;">+1.48</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">MED12</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.309</td>
<td style="text-align: center;">99%</td>
<td style="text-align: center;">+1.47</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">RSF1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.309</td>
<td style="text-align: center;">100%</td>
<td style="text-align: center;">+1.40</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">ALDH3A1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.308</td>
<td style="text-align: center;">99%</td>
<td style="text-align: center;">+1.46</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">GNAL</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.296</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-1.26</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">GDF10</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.294</td>
<td style="text-align: center;">3%</td>
<td style="text-align: center;">-1.32</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">HIP1</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.293</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-1.16</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">CACNB2</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.289</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-1.16</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">XPA</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.287</td>
<td style="text-align: center;">6%</td>
<td style="text-align: center;">-1.25</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">CNFN</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.285</td>
<td style="text-align: center;">4%</td>
<td style="text-align: center;">-1.17</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td colspan="6" style="text-align: left;"><em>MITRA-RD</em></td>
</tr>
<tr>
<td style="text-align: left;">STEAP4</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.140</td>
<td style="text-align: center;">85%</td>
<td style="text-align: center;">+0.57</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">MCOLN2</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.138</td>
<td style="text-align: center;">85%</td>
<td style="text-align: center;">+0.57</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">ALDH3A1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.138</td>
<td style="text-align: center;">88%</td>
<td style="text-align: center;">+0.57</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">STAG2</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.137</td>
<td style="text-align: center;">88%</td>
<td style="text-align: center;">+0.57</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">TPRG1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.137</td>
<td style="text-align: center;">89%</td>
<td style="text-align: center;">+0.57</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">AIF1</td>
<td style="text-align: left;">higher in selected</td>
<td style="text-align: center;">+0.136</td>
<td style="text-align: center;">86%</td>
<td style="text-align: center;">+0.56</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">XPA</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.148</td>
<td style="text-align: center;">10%</td>
<td style="text-align: center;">-0.53</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">PDGFB</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.144</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.51</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">BBOF1</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.143</td>
<td style="text-align: center;">8%</td>
<td style="text-align: center;">-0.51</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">EGLN3</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.142</td>
<td style="text-align: center;">12%</td>
<td style="text-align: center;">-0.53</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">PTPRT</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.137</td>
<td style="text-align: center;">11%</td>
<td style="text-align: center;">-0.50</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
<tr>
<td style="text-align: left;">CNFN</td>
<td style="text-align: left;">lower in selected</td>
<td style="text-align: center;">-0.136</td>
<td style="text-align: center;">14%</td>
<td style="text-align: center;">-0.47</td>
<td style="text-align: center;"><span class="math inline"> &lt; 10<sup>−4</sup></span></td>
</tr>
</tbody>
</table>

</div>

# Supplementary Note 8: Pilot Configuration Screening for Tile Organization

Before constructing the final selected-tile bags, we performed a pilot configuration screening step to reduce arbitrary choices in dimensionality reduction and clustering. This pilot sweep was applied only to source-domain training patients and was used to choose the embedding-space organization used by the clustering step of MITRA-RD. No TP53 label enters the score.

Let $`\mathcal{P}_{\mathrm{pilot}}`$ denote a subset of training patients (up to 20). For each patient $`i\in\mathcal{P}_{\mathrm{pilot}}`$, let $`n_i`$ denote the number of retained tissue tiles after quality control. Each tile $`j`$ from patient $`i`$ is represented by a frozen foundation-model embedding,
``` math
\mathbf{x}_{i,j} \in \mathbb{R}^{d},
```
where $`d`$ is the embedding dimension. For pilot screening, tiles from all patients in $`\mathcal{P}_{\mathrm{pilot}}`$ were pooled into a single set of $`N=\sum_{i\in\mathcal{P}_{\mathrm{pilot}}} n_i`$ embeddings, of which at most 4,000 randomly chosen tiles were kept.

For each candidate dimensionality-reduction configuration $`\phi \in \Phi`$, pooled embeddings were projected into a lower-dimensional space,
``` math
\mathbf{z}_{j}^{(\phi)}
=
r_{\phi}(\mathbf{x}_{j}),
\qquad
\mathbf{z}_{j}^{(\phi)} \in \mathbb{R}^{q},
\qquad q < d .
```
The candidate reduction set contained 19 settings: PCA, UMAP, PCA followed by UMAP, and kernel PCA variants with cosine, radial-basis-function, polynomial, and Laplacian kernels. For each reduced representation, a clustering configuration $`\psi \in \Psi`$ was applied,
``` math
c_{j}^{(\phi,\psi)}
=
g_{\psi}
\left(
\mathbf{z}_{j}^{(\phi)}
\right),
```
where $`c_{j}^{(\phi,\psi)}`$ is the cluster assignment of pooled tile $`j`$. The clustering set contained 13 settings: nine HDBSCAN configurations and four Gaussian mixture models. For HDBSCAN, tiles assigned to noise were denoted by $`c_{j}=-1`$. For Gaussian mixture models, the number of mixture components was selected using the Bayesian information criterion, up to a maximum of 10 components,
``` math
\mathrm{BIC}(K)
=
-2\log \mathcal{L}_{K}
+
\nu_K \log N,
```
where $`\mathcal{L}_{K}`$ is the likelihood of a GMM with $`K`$ components, $`\nu_K`$ is the number of estimated parameters, and $`N`$ is the number of pooled tile embeddings.

For each configuration pair $`(\phi,\psi)`$, clustering quality was summarized using criteria computed on the pooled reduced embeddings. Let
``` math
\mathcal{I}
=
\{j : c_{j}^{(\phi,\psi)} \neq -1\}
```
denote the set of non-noise tiles, and let $`K`$ be the number of non-noise clusters. The silhouette score (Rousseeuw 1987) was used to measure cluster compactness and separation in $`\mathbf{z}^{(\phi)}`$. For tile $`j\in\mathcal{I}`$, let $`a(j)`$ be the mean distance to other tiles in the same cluster, and let $`b(j)`$ be the minimum mean distance to tiles in another cluster. The tile-level silhouette score is
``` math
s(j)
=
\frac{b(j)-a(j)}
{\max\{a(j),b(j)\}}.
```
The configuration-level silhouette score was computed as
``` math
S(\phi,\psi)
=
\frac{1}{|\mathcal{I}|}
\sum_{j\in\mathcal{I}} s(j),
```
when at least two valid clusters were present; otherwise, it was set to zero.

The noise proportion was defined as
``` math
\rho_{\mathrm{noise}}(\phi,\psi)
=
\frac{1}{N}
\sum_{j=1}^{N}
\mathbb{I}\left(c_{j}^{(\phi,\psi)}=-1\right).
```
To discourage degenerate solutions with too few or too many clusters, the cluster-count term was normalized as
``` math
C(\phi,\psi)
=
\min\left(1,\frac{K}{10}\right).
```
The pilot quality score was defined as
``` math
Q_{\mathrm{pilot}}(\phi,\psi)
=
0.3\,S(\phi,\psi)
+
0.2\,C(\phi,\psi)
+
0.2\left(1-\rho_{\mathrm{noise}}(\phi,\psi)\right).
```
The selected pilot configuration was
``` math
(\hat{\phi},\hat{\psi})
=
\arg\max_{(\phi,\psi)\in\Phi\times\Psi}
Q_{\mathrm{pilot}}(\phi,\psi).
```
This pilot score was used only for configuration screening. After selection, the chosen $`(\hat{\phi},\hat{\psi})`$ was applied independently within each patient for the clustering step of MITRA-RD. Comparison between selection strategies was based on downstream patient-level performance, not on clustering quality alone.

<div id="tab:app_pilot_sweep">

| Embedding | Clustering | Best $`Q_{\mathrm{pilot}}`$ | Clusters | Noise |
|:----------|:-----------|:---------------------------:|:--------:|:-----:|
| UNI2-h    | HDBSCAN    |            0.565            |    42    |  14%  |
| UNI2-h    | GMM (BIC)  |            0.534            |    10    |   –   |
| Virchow2  | HDBSCAN    |            0.541            |    96    |  19%  |
| Virchow2  | GMM (BIC)  |            0.526            |    10    |   –   |

**Table S16.** Best pilot score per clustering family and embedding. HDBSCAN scored highest for both embeddings. The Gaussian mixture grid was capped at 10 components and reached the cap for both embeddings; a wider cap was not tried.

</div>

The selected UNI2-h configuration was UMAP after PCA to 50 dimensions (15 neighbors, two output dimensions) with HDBSCAN (minimum cluster size 20, minimum samples 5). The selected Virchow2 configuration was UMAP after PCA to 100 dimensions (15 neighbors) with HDBSCAN (minimum cluster size 10, minimum samples 5).

# Supplementary Note 9: Selection-Variant Screening

Before comparing MITRA-R and MITRA-RD with the baselines, we screened several variants of the ranker and of the clustering share on the training cohorts. The screening used a GPU random forest (XGBoost with parallel trees) instead of the scikit-learn forest of the main comparison, for speed, and three cross-validation seeds, with UNI2-h embeddings; the AUCs below therefore differ slightly from the main results table of the main text, and every variant was compared with reference arms fitted by the same forest. LUAD was hidden during screening and is shown here only after the fact; it was not used to choose anything. Ten variants were tried in this family, so single lower bounds should be read with a multiple-comparison discount.

<div id="tab:app_screening">

| **Variant** | **BRCA CV AUC** | **$`\Delta`$ vs all tiles** | **LUAD AUC** | **$`\Delta`$ vs all tiles** |
|:---|:--:|:--:|:--:|:--:|
| All tiles | 0.810 | – | 0.657 | – |
| Random-40% | 0.810 | -0.000 \[-0.003,+0.002\] | 0.658 | +0.000 \[-0.003,+0.004\] |
| **MITRA-RD (ranker + clustering, 20/20)** | **0.829** | +0.019 \[+0.004,+0.034\] | **0.692** | +0.034 \[+0.017,+0.054\] |
| **MITRA-R (ranker, top 40%)** | **0.838** | +0.027 \[+0.009,+0.046\] | **0.707** | +0.049 \[+0.024,+0.079\] |
| Ranker 50% + k-center coverage 50% | 0.816 | +0.005 \[-0.007,+0.019\] | 0.690 | +0.033 \[+0.016,+0.050\] |
| k-center coverage only (40%) | 0.778 | -0.033 \[-0.047,-0.019\] | 0.663 | +0.006 \[-0.011,+0.022\] |
| Rarity only (least similar to other patients) | 0.805 | -0.005 \[-0.020,+0.012\] | 0.645 | -0.012 \[-0.038,+0.010\] |
| Typicality only (closest to the patient median) | 0.819 | +0.008 \[-0.014,+0.030\] | 0.664 | +0.007 \[-0.026,+0.040\] |
| Ranker within global k-means strata (proportional) | 0.825 | +0.015 \[+0.006,+0.026\] | 0.683 | +0.026 \[+0.008,+0.044\] |
| Ranker within global k-means strata (equal quotas) | 0.812 | +0.001 \[-0.016,+0.020\] | 0.683 | +0.026 \[-0.000,+0.052\] |
| Ranker 50% + rarity 50% | 0.828 | +0.017 \[+0.002,+0.034\] | 0.691 | +0.034 \[+0.012,+0.056\] |

**Table S17.** Screening of variants that keep 40% of each patient’s tiles (UNI2-h, screening forest, three fold seeds). BRCA CV AUC and LUAD AUC, each with the paired difference from all tiles (95% CI). Bold marks MITRA-RD/MITRA-R beating every other variant in that column.

</div>

The ranker alone (MITRA-R) was the best variant and was carried forward and confirmed with the scikit-learn forest (main results table of the main text). Every variant whose second half of the budget was chosen by a criterion on embedding similarity did worse than the ranker: coverage alone (k-center) lowered the BRCA CV AUC by 0.038 relative to all tiles, and combining the ranker with coverage, rarity, or stratification did not beat the ranker alone. Other rankers trained with different seeds, longer training, a doubled contrastive weight, without the entropy term, and rank-averaged ensembles of these all gave BRCA CV AUCs of 0.829 to 0.846 and LUAD AUCs of 0.679 to 0.716, in the range of the released ranker, so none was used in place of it.

The variants are defined as follows. *k-center*: the tiles that maximize coverage of the slide in embedding space. *Rarity*: the tiles least similar to any tile of another patient. *Typicality*: the tiles closest to the patient’s median embedding. *Stratified*: the ranker’s top tiles within global k-means strata of the embedding space, with proportional or equal quotas. *Ranker + rarity*: half the budget from the ranker, half by rarity.

## Virchow2 replication

The screen was repeated with Virchow2 embeddings, at a smaller per-fit configuration forced by its larger 2,560-dimensional embedding on the same GPU (15 boosters instead of 3, 200,000 training tiles instead of 600,000, tree depth 10 instead of 12; compare only within this table, not against the UNI2-h screen above).

<div id="tab:app_virchow_screening">

| **Variant** | **Kept** | **BRCA CV AUC** | **$`\Delta`$ vs all tiles** | **LUAD AUC** | **$`\Delta`$ vs all tiles** |
|:---|:--:|:--:|:--:|:--:|:--:|
| All tiles | 100.0% | 0.841 | – | 0.688 | – |
| Random-40% | 40.0% | 0.839 | -0.001 \[-0.005,+0.001\] | 0.689 | +0.001 \[-0.002,+0.004\] |
| **MITRA-RD (ranker + clustering, 20/20)** | 40.0% | 0.851 | +0.011 \[-0.003,+0.025\] | 0.719 | +0.031 \[+0.012,+0.051\] |
| **MITRA-R (ranker, top 40%)** | 40.0% | 0.857 | +0.017 \[-0.002,+0.038\] | 0.730 | +0.042 \[+0.020,+0.065\] |
| MITRA-R @ 5% | 5.0% | 0.854 | +0.014 \[-0.015,+0.045\] | 0.718 | +0.030 \[-0.005,+0.065\] |
| MITRA-R @ 10% | 10.0% | 0.857 | +0.017 \[-0.010,+0.048\] | 0.727 | +0.039 \[+0.001,+0.077\] |
| MITRA-R @ 20% | 20.0% | 0.857 | +0.016 \[-0.008,+0.039\] | 0.735 | +0.047 \[+0.018,+0.078\] |
| MITRA-R @ 30% | 30.0% | 0.856 | +0.016 \[-0.005,+0.039\] | 0.736 | +0.048 \[+0.023,+0.076\] |

**Table S18.** Virchow2 replication of the screen (screening forest, three fold seeds): the ranker alone, the hybrid, and the ranker at smaller budgets. Bold marks MITRA-RD/MITRA-R beating every other variant in that column.

</div>

The overall story matches UNI2-h: the ranker alone beats the hybrid, and random tracks all tiles. The one difference is the small-budget LUAD trend of Supplementary Note 4 (smaller MITRA-R budgets scoring higher on LUAD): it does not clearly replicate here, where MITRA-R at 20% and 30% (0.735, 0.736) scores slightly *higher* than at 5% and 10% (0.718, 0.727) – the opposite direction from UNI2-h. This is exactly why that finding is reported as an ablation observation rather than promoted to a change in MITRA’s released budget.

# Supplementary Note 10: Additional Mathematical Details for Tile Selection and the Predictor

This appendix provides additional mathematical details for the self-supervised tile ranker, for the construction of the MITRA-R and MITRA-RD bags, and for the patient-level random forest. These details expand the Methods section without interrupting the main paper narrative.

## Self-Supervised Attention Selector

For each patient $`i`$, the available tile embeddings form a patient-level bag,

``` math
B_i =
\left\{
\mathbf{x}_{i,1}, \mathbf{x}_{i,2}, \ldots, \mathbf{x}_{i,n_i}
\right\},
```

where $`n_i`$ is the number of available tiles for patient $`i`$, and $`\mathbf{x}_{i,j}\in\mathbb{R}^{d}`$ is the frozen foundation-model embedding of tile $`j`$. The self-supervised selector first maps each tile embedding into a hidden representation,

``` math
\mathbf{h}_{i,j}
=
f_{\theta}(\mathbf{x}_{i,j}),
\qquad
\mathbf{h}_{i,j}\in\mathbb{R}^{h},
```

where $`f_{\theta}`$ is a linear projection followed by layer normalization and a two-layer perceptron with GELU activations and dropout, and $`h=256`$. A gated attention mechanism then computes an attention logit for each tile,

``` math
\ell_{i,j}
=
\mathbf{w}^{\top}
\left[
\tanh\left(\mathbf{V}\mathbf{h}_{i,j}\right)
\odot
\sigma\left(\mathbf{U}\mathbf{h}_{i,j}\right)
\right],
```

where $`\mathbf{V}`$, $`\mathbf{U}`$, and $`\mathbf{w}`$ are learnable parameters, $`\sigma(\cdot)`$ is the sigmoid function, and $`\odot`$ denotes element-wise multiplication. Attention weights are obtained by softmax normalization over tiles within the same patient bag,

``` math
a_{i,j}
=
\frac{\exp(\ell_{i,j})}
{\sum_{k=1}^{n_i}\exp(\ell_{i,k})}.
```

The self-supervised patient-level bag representation is computed by attention-weighted aggregation,

``` math
\mathbf{b}_{i}
=
\sum_{j=1}^{n_i}
a_{i,j}\mathbf{h}_{i,j}.
```

A projection head $`q_{\theta}(\cdot)`$ maps the bag representation to a latent vector $`\mathbf{u}_i = q_{\theta}(\mathbf{b}_i)`$.

## Self-Supervised Training Objective

Two stochastic views of each patient bag were generated by sampling different tile subsets from the same patient (at most 256 tiles per view) and applying small Gaussian perturbations to the corresponding tile embeddings,

``` math
B_{i}^{(1)}, B_{i}^{(2)}
\sim
\mathcal{A}(B_i),
```

where $`\mathcal{A}(\cdot)`$ denotes the bag-view sampling process. In our implementation, one view sampled original tiles and the other sampled appearance-augmented copies of tiles of the same patient (stain, color, blur, and scanner-noise augmentations), with Gaussian embedding noise of standard deviation $`10^{-3}`$ applied to both views. The selector was trained using a bag-consistency loss, a contrastive loss, and entropy regularization. No TP53 label is used anywhere in the objective.

The bag-consistency loss encouraged the two views of the same patient to produce similar latent representations,

``` math
\mathcal{L}_{\mathrm{cons}}
=
\frac{1}{|\mathcal{P}|\,m}
\sum_{i\in\mathcal{P}}
\left\|
\mathbf{u}_{i}^{(1)}
-
\mathbf{u}_{i}^{(2)}
\right\|_2^2,
```

where $`\mathcal{P}`$ is the set of patients in the minibatch, $`m`$ is the dimension of the latent vector, and $`\mathbf{u}_{i}^{(1)}`$ and $`\mathbf{u}_{i}^{(2)}`$ are the latent representations of the two views of patient $`i`$.

The contrastive loss followed the NT-Xent formulation (T. Chen et al. 2020) on the $`\ell_2`$-normalized latent vectors. For a minibatch of $`N`$ patients (eight in our implementation), each patient contributes two views, giving $`2N`$ latent vectors. Let $`\mathrm{sim}(\mathbf{u},\mathbf{v})`$ denote cosine similarity and let $`\tau`$ be the temperature parameter. The contrastive loss is

``` math
\mathcal{L}_{\mathrm{con}}
=
-\frac{1}{2N}
\sum_{r=1}^{2N}
\log
\frac{
\exp\left(\mathrm{sim}(\mathbf{u}_r,\mathbf{u}_{r^+})/\tau\right)
}{
\sum_{s=1,\,s\neq r}^{2N}
\exp\left(\mathrm{sim}(\mathbf{u}_r,\mathbf{u}_s)/\tau\right)
},
```

where $`r^+`$ denotes the paired view from the same patient. In our implementation, $`\tau=0.2`$.

To avoid attention collapse, entropy regularization was applied to the tile-attention distribution. For patient $`i`$, the normalized attention entropy is

``` math
\tilde{H}(\mathbf{a}_i)
=
\frac{
-\sum_{j=1}^{n_i} a_{i,j}\log(a_{i,j})
}{
\log(n_i)
}.
```

The entropy loss encouraged the normalized entropy to remain close to a target value $`H_0`$,

``` math
\mathcal{L}_{\mathrm{ent}}
=
\frac{1}{|\mathcal{P}|}
\sum_{i\in\mathcal{P}}
\left(
\tilde{H}(\mathbf{a}_i)-H_0
\right)^2.
```

In our implementation, $`H_0=0.55`$. The full self-supervised objective was

``` math
\mathcal{L}_{\mathrm{SSL}}
=
\lambda_1 \mathcal{L}_{\mathrm{cons}}
+
\lambda_2 \mathcal{L}_{\mathrm{con}}
+
\lambda_3 \mathcal{L}_{\mathrm{ent}},
```

with

``` math
\lambda_1=1.0,
\qquad
\lambda_2=1.0,
\qquad
\lambda_3=0.08.
```

The ranker was trained with AdamW (learning rate $`3\times10^{-4}`$, weight decay $`10^{-4}`$, cosine schedule) for up to 25 epochs with early stopping on a validation objective, on the training-cohort patients only. Training took 2 to 4 minutes on one GPU.

## Construction of the MITRA-R and MITRA-RD Bags

After self-supervised training, the attention weight $`a_{i,j}`$, computed over the whole bag of the patient, was used as the score of tile $`j`$. MITRA-R keeps the $`\lfloor \gamma n_i \rfloor`$ tiles with the highest score, with $`\gamma=0.40`$,

``` math
S_{i}^{\mathrm{V1}}
=
\operatorname{TopK}
\left(
\{a_{i,j}\}_{j=1}^{n_i},
\lfloor \gamma n_i \rfloor
\right).
```

MITRA-RD splits the budget. The attention-selected subset was defined as

``` math
S_{i}^{\mathrm{att}}
=
\operatorname{TopK}
\left(
\{a_{i,j}\}_{j=1}^{n_i},
\left\lfloor \gamma_{\mathrm{att}} n_i \right\rfloor
\right),
\qquad
\gamma_{\mathrm{att}}=0.20 .
```

For the remaining budget $`\lfloor \gamma n_i \rfloor-|S_{i}^{\mathrm{att}}|`$, the clustering step was applied. Let $`\mathcal{K}_i`$ be the set of non-noise clusters found by HDBSCAN for patient $`i`$ in the reduced space of Supplementary Note 8. All clusters were retained, and clusters were ordered by size, largest first. For each cluster $`k`$, the cluster centroid was computed as

``` math
\boldsymbol{\mu}_{i,k}
=
\frac{1}{|\mathcal{C}_{i,k}|}
\sum_{j\in\mathcal{C}_{i,k}}
\mathbf{x}_{i,j},
```

where $`\mathcal{C}_{i,k}`$ is the set of tiles assigned to cluster $`k`$ for patient $`i`$. The distance from tile $`j`$ to the centroid of its assigned cluster was

``` math
d_{i,j}
=
\left\|
\mathbf{x}_{i,j}
-
\boldsymbol{\mu}_{i,c_{i,j}}
\right\|_2.
```

Within each cluster, tiles were ordered by $`d_{i,j}`$, smallest first, and skipping tiles already in $`S_{i}^{\mathrm{att}}`$. The clustering share $`S_{i}^{\mathrm{clu}}`$ was then filled round-robin: one tile from each cluster in turn, in cluster order, until the remaining budget was used up. The selected set was the union

``` math
S_i^{\mathrm{V2}}
=
S_{i}^{\mathrm{att}}
\cup
S_{i}^{\mathrm{clu}},
\qquad
|S_i^{\mathrm{V2}}|\leq \lfloor \gamma n_i \rfloor .
```

If the union remained below the budget (for example because there were too few clustered tiles), the remaining slots were filled with the highest-scoring tiles not already selected. Tiles that HDBSCAN marked as noise are not part of any cluster and were therefore only selected by the ranker or by this fill. The other rules for the clustering share that were implemented (centroid tiles first, outlier tiles first, and balanced quotas per cluster) were not used in the reported MITRA-RD. The ranker/clustering split ablation of Supplementary Note 4 varies $`\gamma_{\mathrm{att}}`$ at the same total budget.

## Patient-Level Random Forest

For a set of training patients $`\mathcal{T}`$ with selected bags $`S_i`$, every tile $`\mathbf{x}_{i,j}`$, $`j\in S_i`$, carries the label $`y_i`$ of its patient. Each patient was weighted by

``` math
w_i
=
\frac{n_{c(i)}}{2\,n_{c(i),y_i}}\cdot\frac{1}{|S_i|},
```

where $`c(i)`$ is the cohort of patient $`i`$, $`n_{c}`$ is the number of training patients of cohort $`c`$, and $`n_{c,y}`$ is the number of those with label $`y`$, so that both classes count equally within each cohort while each cohort keeps a total weight proportional to its size, and each patient counts once regardless of how many tiles were kept. The weights were rescaled to have mean one over tiles. The forest had 300 trees, $`\lfloor\sqrt{d}\rfloor`$ features considered per split, a minimum leaf size of 3, and each tree was fitted on a bootstrap of at most 50,000 tiles. The score of a held-out patient was the mean tile probability over its bag,

``` math
\hat{s}_i
=
\frac{1}{|S_i|}
\sum_{j\in S_i}
\hat{p}(y=1\mid \mathbf{x}_{i,j}).
```

The score of an external LUAD patient is the mean of $`\hat{s}_i`$ over the five fold models. For the ten extra labels used in the main text’s Generalizability subsection, the forest had 100 trees.

## ARReST and EvoPS

*ARReST.* For a set of training slides with labels, the maximum cosine similarity of each tile to any tile of a slide of the other class was computed exactly on the GPU, and the threshold $`S_q`$ was set to the value above which 14% of the training tiles lie. Tiles at or above the threshold form the redundancy repository, are removed from the training bags, and a held-out tile is pruned if its similarity to any tile of the repository reaches $`S_q`$; if a slide would be left without tiles, its least similar tile is kept. *EvoPS.* An NSGA-II search over binary masks of the training tiles minimizes the fraction of tiles kept and one minus the weighted F1 of a $`k`$-nearest-neighbour classifier ($`k=5`$) that classifies each validation slide, represented by the mean of all of its tiles, from the training slides represented by the mean of their selected tiles. Uniform crossover and bit-flip mutation (0.01 per gene) were used, and the Pareto solution with the best validation F1 was kept, with a population of 50, 25 generations, and a swap probability of 0.5. A random forest fitted to imitate the selected tiles of the training slides selected tiles on unseen slides.

# Supplementary Note 11: Additional Tile-Selection Examples

Whole-slide overlays for five further slides (two TCGA-BRCA and three TCGA-OV) are shown in Figures S9 and S10. As in the slide figure of the main text, MITRA-R and MITRA-RD were applied to every tissue tile of the slide (no cap; the study’s final quality filters, Supplementary Note 5), each keeping 40% of the tiles – this is exactly the study’s bag for that slide, since the bag now contains every tile that passed the filters. The tiles are the real tiles of the slide; the selected tiles are outlined in gold, and the right panel is the tissue segmentation of TIAToolbox drawn as a semi-transparent per-pixel overlay.

<figure id="fig:app_examples_1">
<figure>
<img src="figures/example_TCGA-A2-A0T4.png" />
<figcaption><strong>Figure S9.</strong> TCGA-BRCA, TCGA-A2-A0T4</figcaption>
</figure>
<figure>
<img src="figures/example_TCGA-PE-A5DD.png" />
<figcaption>TCGA-BRCA, TCGA-PE-A5DD</figcaption>
</figure>
<figure>
<img src="figures/example_TCGA-23-1023.png" />
<figcaption>TCGA-OV, TCGA-23-1023</figcaption>
</figure>
<figcaption>Whole-slide overlays of two TCGA-BRCA slides and one TCGA-OV slide: selected tiles of MITRA-R and of MITRA-RD outlined in gold, and the tissue segmentation of TIAToolbox (left: MITRA-R, middle: MITRA-RD, right: TIAToolbox tissue segmentation).</figcaption>
</figure>

<figure id="fig:app_examples_2">
<figure>
<img src="figures/example_TCGA-23-1114.png" />
<figcaption><strong>Figure S10.</strong> TCGA-OV, TCGA-23-1114</figcaption>
</figure>
<figure>
<img src="figures/example_TCGA-25-1323.png" />
<figcaption>TCGA-OV, TCGA-25-1323</figcaption>
</figure>
<figcaption>Whole-slide overlays of two further TCGA-OV slides (as in Figure S9).</figcaption>
</figure>

## Tissue decomposition examples

For the same five slides, Figures S11 and S12 show the tissue-class overlay of Supplementary Figure 1.2-equivalent: every tile at its real position, tinted by its TIAToolbox tissue class (a semi-transparent tint over the real tile, not a solid block), with MITRA-RD’s selected tiles individually outlined.

<figure id="fig:app_tissue_decomp_1">
<figure>
<img src="figures/tissue_decomp_TCGA-A2-A0T4.png" width="95%" />
<figcaption><strong>Figure S11.</strong> TCGA-BRCA: TCGA-A2-A0T4</figcaption>
</figure>
<figure>
<img src="figures/tissue_decomp_TCGA-PE-A5DD.png" width="95%" />
<figcaption>TCGA-BRCA: TCGA-PE-A5DD</figcaption>
</figure>
<figure>
<img src="figures/tissue_decomp_TCGA-23-1023.png" width="95%" />
<figcaption>TCGA-OV: TCGA-23-1023</figcaption>
</figure>
<figcaption> Tissue-class overlays of representative whole-slide images from the TCGA-BRCA and TCGA-OV cohorts. Panels (a) and (b) show breast cancer slides, while panel (c) shows an ovarian cancer slide. </figcaption>
</figure>

<figure id="fig:app_tissue_decomp_2">
<figure>
<img src="figures/tissue_decomp_TCGA-23-1114.png" width="95%" />
<figcaption><strong>Figure S12.</strong> TCGA-OV: TCGA-23-1114</figcaption>
</figure>
<figure>
<img src="figures/tissue_decomp_TCGA-25-1323.png" width="95%" />
<figcaption>TCGA-OV: TCGA-25-1323</figcaption>
</figure>
<figcaption> Tissue-class overlays of two additional TCGA-OV whole-slide images, following the visualization scheme shown in Figure S11. </figcaption>
</figure>

## SEAL pseudo-expression examples

For the same five slides, Figures S13 and S14 show the SEAL rank-normalised pseudo-expression map of the cohort’s top selected-minus-unselected gene (Supplementary Note 7), with MITRA-RD’s selected tiles individually outlined in gold; Welch’s $`p`$ and Cohen’s $`d`$ are for the selected-versus-unselected tiles of that one slide.

<figure id="fig:app_seal_example_1">
<figure>
<img src="figures/seal_top_gene_TCGA-A2-A0T4.png" width="95%" />
<figcaption><strong>Figure S13.</strong> TCGA-BRCA: TCGA-A2-A0T4</figcaption>
</figure>
<figure>
<img src="figures/seal_top_gene_TCGA-PE-A5DD.png" width="95%" />
<figcaption>TCGA-BRCA: TCGA-PE-A5DD</figcaption>
</figure>
<figure>
<img src="figures/seal_top_gene_TCGA-23-1023.png" width="95%" />
<figcaption>TCGA-OV: TCGA-23-1023</figcaption>
</figure>
<figcaption> SEAL pseudo-expression maps of the top-ranked gene for representative whole-slide images from the TCGA-BRCA and TCGA-OV cohorts. Panels (a) and (b) show breast cancer slides, whereas panel (c) shows an ovarian cancer slide. </figcaption>
</figure>

<figure id="fig:app_seal_example_2">
<figure>
<img src="figures/seal_top_gene_TCGA-23-1114.png" width="95%" />
<figcaption><strong>Figure S14.</strong> TCGA-OV: TCGA-23-1114</figcaption>
</figure>
<figure>
<img src="figures/seal_top_gene_TCGA-25-1323.png" width="95%" />
<figcaption>TCGA-OV: TCGA-25-1323</figcaption>
</figure>
<figcaption> SEAL pseudo-expression maps of the top-ranked gene for two additional TCGA-OV whole-slide images, following the visualization scheme shown in Figure S13. </figcaption>
</figure>

# Supplementary Note 12: Computational Cost

The selection-cost table of the main text gives the wall-clock time of the selection step. Table S19 gives the time to fit the random forest for one fold. It is nearly the same for all tiles and for the selected bags, because each tree is fitted on a bootstrap of at most 50,000 tiles regardless of the size of the bag, so selection reduces the tiles that must be stored and scored but hardly shortens forest training. EvoPS is fitted on a few percent of the tiles, which is why its forest is fitted faster.

<div id="tab:app_fit_time">

| **Emb.** | **Strategy** | **Forest fit (s)** | **Folds** |
|:---------|:-------------|:------------------:|:---------:|
| UNI2-h   | All tiles    |        123         |     5     |
| UNI2-h   | Random-40%   |        125         |     5     |
| UNI2-h   | ARReST       |        128         |     5     |
| UNI2-h   | EvoPS        |        107         |     5     |
| UNI2-h   | MITRA-RD     |        129         |     5     |
| UNI2-h   | MITRA-R      |        147         |     5     |
| Virchow2 | All tiles    |        184         |     5     |
| Virchow2 | Random-40%   |        186         |     5     |
| Virchow2 | ARReST       |        181         |     5     |
| Virchow2 | EvoPS        |        148         |     5     |
| Virchow2 | MITRA-RD     |        187         |     5     |
| Virchow2 | MITRA-R      |        196         |     5     |

**Table S19.** Mean time (seconds) to fit the random forest on the training patients of one fold (five folds; one shared machine, so differences of tens of seconds are noise).

</div>

# Supplementary Note 13: Augmentation

## Augmented Training Copies

Appearance-augmented copies of tiles (stain, color, blur, and scanner-noise) were added to the training bags of the forest for all tiles and for MITRA-RD, for comparison. This made no detectable difference (Table S20). The forests reported in the main text were therefore trained on the original tiles only; the augmented copies are used only as the second view for training the ranker.

<div id="tab:app_aug">

| **Training bags**            | **BRCA CV AUC** | **LUAD AUC** |
|:-----------------------------|:---------------:|:------------:|
| All tiles                    |      0.810      |    0.657     |
| All tiles + augmented copies |      0.808      |    0.660     |
| MITRA-RD                     |      0.829      |    0.692     |
| MITRA-RD + augmented copies  |      0.828      |    0.692     |

**Table S20.** Effect of adding augmented copies to the training bags (UNI2-h, screening forest).

</div>

# Supplementary Note 14: Embedding-Space Structure

Tile selection is performed in the frozen embedding space rather than directly in pixel space (Methods, Section 3.2 of the main text), so it is worth checking that this space has structure to select on. Figure S15 projects a random sample of tiles from both training cohorts to two dimensions with UMAP (top) and t-SNE (bottom), for UNI2-h and Virchow2. Both embeddings show local neighborhoods and broader tissue-level structure rather than an unstructured cloud, which supports organizing tile selection in this space instead of in raw pixel space. MITRA uses a low-dimensional projection only for the clustering step of MITRA-RD; the ranker and the predictor always use the original, full-dimensional frozen embeddings.

<figure id="fig:app_umap">
<p><img src="figures/uni_umap_binary.png" width="75%" alt="image" /> <img src="figures/virch_umap_binary.png" width="75%" alt="image" /></p>
<figcaption><strong>Figure S15.</strong> Projected tile embeddings for a random sample of training-cohort tiles, UNI2-h (left) and Virchow2 (right).</figcaption>
</figure>

# Additional Figures from the Extended Manuscript

These figures appeared in the main text of the long version of the paper and were moved out to keep the journal version within its page limit.

<figure>
<img src="figures/Seg-Tat.png" />
<figcaption><strong>Figure E1.</strong> Illustration of tissue segmentation with TIAToolbox (BCSS model): RGB tiles and their per-pixel tissue-class maps (tumor, stroma, inflammatory, necrosis, other) for two TCGA-OV slides.</figcaption>
</figure>

<figure>
<img src="figures/tissue_decomp_TCGA-25-1870.png" width="90%" />
<img src="figures/seal_top_gene_TCGA-25-1870.png" width="90%" />
<figcaption><strong>Figure E2.</strong> A further patient example, TCGA-25-1870 (OV), with the MITRA-RD selection outlined on both views (40% of the patient's tiles). Top: tissue-class decomposition. Bottom: SEAL-inferred pseudo-expression of the patient's own top-ranked gene (rank-normalized within the slide, 0 to 1), with the Welch <em>p</em>-value and Cohen's <em>d</em> between the selected and unselected tiles printed above the panel.</figcaption>
</figure>

<figure>
<img src="figures/seal_top_genes.png" />
<figcaption><strong>Figure E3.</strong> SEAL-based pseudo-expression of the six genes with the largest mean absolute rank difference between selected and unselected tiles, for MITRA-R in TCGA-LUAD (200 patients). Top: patient-level mean rank-normalized expression (0 = lowest tile of the slide, 1 = highest) of the unselected (left half of each violin) and selected tiles (right half), with the cohort means joined by one line. Bottom: the rank difference (selected minus unselected) of each patient; the dashed line marks zero. The mapping from SEAL decoder outputs to gene names has not been independently validated.</figcaption>
</figure>

# References

<div id="refs" class="references csl-bib-body hanging-indent" entry-spacing="0">

<div id="ref-chen2013enrichr" class="csl-entry">

Chen, Edward Y, Christopher M Tan, Yan Kou, Qiaonan Duan, Zichen Wang, Gabriela Vaz Meirelles, Neil R Clark, and Avi Ma’ayan. 2013. “Enrichr: Interactive and Collaborative HTML5 Gene List Enrichment Analysis Tool.” *BMC Bioinformatics* 14 (1): 128. <https://doi.org/10.1186/1471-2105-14-128>.

</div>

<div id="ref-chen2020simclr" class="csl-entry">

Chen, Ting, Simon Kornblith, Mohammad Norouzi, and Geoffrey Hinton. 2020. “A Simple Framework for Contrastive Learning of Visual Representations.” In *International Conference on Machine Learning*, 1597–607. PmLR.

</div>

<div id="ref-gillespie2022reactome" class="csl-entry">

Gillespie, Marc, Bijay Jassal, Ralf Stephan, Marija Milacic, Karen Rothfels, Andrea Senff-Ribeiro, Johannes Griss, et al. 2022. “The Reactome Pathway Knowledgebase 2022.” *Nucleic Acids Research* 50 (D1): D687–92. <https://doi.org/10.1093/nar/gkab1028>.

</div>

<div id="ref-kanehisa2000kegg" class="csl-entry">

Kanehisa, Minoru, and Susumu Goto. 2000. “KEGG: Kyoto Encyclopedia of Genes and Genomes.” *Nucleic Acids Research* 28 (1): 27–30. <https://doi.org/10.1093/nar/28.1.27>.

</div>

<div id="ref-kuleshov2016enrichr" class="csl-entry">

Kuleshov, Maxim V, Matthew R Jones, Andrew D Rouillard, Nicolas F Fernandez, Qiaonan Duan, Zichen Wang, Simon Koplev, et al. 2016. “Enrichr: A Comprehensive Gene Set Enrichment Analysis Web Server 2016 Update.” *Nucleic Acids Research* 44 (W1): W90–97. <https://doi.org/10.1093/nar/gkw377>.

</div>

<div id="ref-liberzon2015msigdb" class="csl-entry">

Liberzon, Arthur, Chet Birger, Helga Thorvaldsdóttir, Mahmoud Ghandi, Jill P Mesirov, and Pablo Tamayo. 2015. “The Molecular Signatures Database Hallmark Gene Set Collection.” *Cell Systems* 1 (6): 417–25. <https://doi.org/10.1016/j.cels.2015.12.004>.

</div>

<div id="ref-rousseeuw1987silhouettes" class="csl-entry">

Rousseeuw, Peter J. 1987. “Silhouettes: A Graphical Aid to the Interpretation and Validation of Cluster Analysis.” *Journal of Computational and Applied Mathematics* 20: 53–65. <https://doi.org/10.1016/0377-0427(87)90125-7>.

</div>

</div>

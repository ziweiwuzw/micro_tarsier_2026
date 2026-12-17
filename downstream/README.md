# Downstream analyses and figure reproduction

The current assembled figures can be previewed in [`../figures/`](../figures/); this directory contains the code and processed inputs used to regenerate them.

This package has two levels: `script/` contains the analysis and plotting code, and `data/` contains the smallest processed inputs needed by the public figure runner. The original processing code is in [`../upstream/`](../upstream/). 
| Output | Input |
| --- | --- |
| Figure 1 map | Country-level plotting fields and public world geometry; `script/figure1-map/plot_figure1_map.R` |
| Figure 2 | SGB abundances, taxonomy and Faith's PD; `script/figure2/plot_tarsier_stacked_bars_in_R.R` and `assemble_figure2_balanced_183mm_no_background_in_R.R` |
| Figure 3 | Representative-MAG SGB × KO binary matrix; `script/figure3/run_fisher_ko_carriage.R` and `plot_figure2.R` |
| Figure 4 | A compact ordination/tree cache and plotted taxon values; `script/figure4/plot_figure3_schemeA_in_R.R` |
| Four-distance supplement | The same Figure 4 cache, with species-level diet results; `script/figure4/plot_figure3b_supplement_in_R.R` |
| Figure 5 | Pseudonymized KO functional-potential matrix and heatmap source values; `script/figure5/recompute_limma.R` and `run_figure5.R` |

Run with R 4.4 and the packages used by the scripts, including `data.table`, `Matrix`, `limma`, `vegan`, `ape`, `phangorn`, `ggplot2`, `ggtree`, `patchwork`, `ggh4x`, `sf`, `countrycode`, `scatterpie`, `svglite` and `ragg`. The upstream Slurm workflows have their own software and database requirements. 

# Downstream analyses and figure reproduction

The current assembled figures can be previewed in [`../figures/`](../figures/); this directory contains the code and processed inputs used to regenerate them.

Run `bash run_figures.sh` from this directory, or from anywhere using its path. The script writes PDF, SVG and PNG figures in `Figure1-Map/` through `Figure5/`. It reproduces the current main figures, the four-distance SGB/KO diet supplement, and the 44-trait representative-MAG supplement. Figure numbers follow the manuscript's December 2026 renumbering: Figure 1 is the map; Figures 2–5 are the host/diversity, KO, community and functional-potential figures.

This package has two levels: `script/` contains the analysis and plotting code, and `data/` contains the smallest processed inputs needed by the public figure runner. The original processing code is in [`../upstream/`](../upstream/). Intermediate trials, adjusted limma models, platform/project diagnostics, raw reads, assembly files, and sample-to-study accession crosswalks are not part of this public figure package.

| Output | Public input and entry point |
| --- | --- |
| Figure 1 map | Country-level plotting fields and public world geometry; `script/figure1-map/plot_figure1_map.R` |
| Figure 2 | SGB abundances, taxonomy and Faith's PD; `script/figure2/plot_tarsier_stacked_bars_in_R.R` and `assemble_figure2_balanced_183mm_no_background_in_R.R` |
| Figure 3 | Representative-MAG SGB × KO binary matrix; `script/figure3/run_fisher_ko_carriage.R` and `plot_figure2.R` |
| Figure 4 | A compact ordination/tree cache and plotted taxon values; `script/figure4/plot_figure3_schemeA_in_R.R` |
| Four-distance supplement | The same Figure 4 cache, with species-level diet results; `script/figure4/plot_figure3b_supplement_in_R.R` |
| Figure 5 | Pseudonymized KO functional-potential matrix and heatmap source values; `script/figure5/recompute_limma.R` and `run_figure5.R` |
| 44-trait supplement | Representative-MAG binary matrix and SGB group assignments; `script/figure5/supplement_sgb_traits/analyze_sgb_binary_fisher.R` and `draw_figure5_supplement.R` |

The Figure 5 limma inputs use diet groups alone; project and sequencing platform are not model covariates. The 44-trait Fisher analysis uses one representative MAG per SGB. Its public binary input has SGB IDs and presence/absence only. The original annotation-to-binary code is retained as `build_representative_binary_from_annotations.R` for researchers with access to the underlying annotation tables. Those larger MAG-level records are not distributed here.

The runner recalculates four pairs of PERMANOVA and PCo1 PGLS tests from the processed SGB and KO matrices. The PGLS models use Brownian-motion covariance from the host phylogeny and 9,999 residual permutations. The eight PGLS results are also supplied as a compact table.

Sample IDs other than the four focal sample labels are replaced by stable `S0001`-style codes across the public inputs. The private ID crosswalk is not distributed. Project IDs, sequencing-platform fields, personal filesystem paths, source provenance manifests, and raw annotation records were removed from this package. `.rds` files are included only where they preserve compact derived matrices; their contents were inspected and sanitized like text files. They are not treated as a privacy mechanism.

Run with R 4.4 and the packages used by the scripts, including `data.table`, `Matrix`, `limma`, `vegan`, `ape`, `phangorn`, `ggplot2`, `ggtree`, `patchwork`, `ggh4x`, `sf`, `countrycode`, `scatterpie`, `svglite` and `ragg`. The upstream Slurm workflows have their own software and database requirements. Re-running every upstream computation requires the original sequencing data and reference databases; the public command reproduces the manuscript graphics from derived inputs.

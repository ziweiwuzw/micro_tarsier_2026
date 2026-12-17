#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

Rscript script/figure1-map/plot_figure1_map.R
Rscript script/figure2/plot_tarsier_stacked_bars_in_R.R
Rscript -e 'options(figure2_add_family_donut=TRUE); source("script/figure2/assemble_figure2_balanced_183mm_no_background_in_R.R")'
Rscript script/figure3/run_fisher_ko_carriage.R
Rscript script/figure3/plot_figure2.R
Rscript script/figure4/plot_figure3_schemeA_in_R.R
Rscript script/figure5/analysis_recompute/08_PCoA_PGLS_SGB_KO.R
Rscript script/figure4/prepare_figure3b_diet_tests_in_R.R
FIGURE3B_SUPP_ONLY_FOUR_SGB_KO=1 Rscript script/figure4/plot_figure3b_supplement_in_R.R
Rscript script/figure5/recompute_limma.R
Rscript script/figure5/run_figure5.R
Rscript script/figure5/supplement_sgb_traits/analyze_sgb_binary_fisher.R
Rscript script/figure5/supplement_sgb_traits/draw_figure5_supplement.R

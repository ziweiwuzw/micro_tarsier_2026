#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TARSIER_ROOT="$PWD"
Rscript script/prepare_public_inputs.R
Rscript script/figure2/run_primary_limma.R data/meta/sample_x_sgb_tpm.tsv data/meta/analysis_metadata.tsv data/meta/sgb_taxonomy_gtdbtk.tsv data/statiscal/limma
cp data/statiscal/limma/aligned_raw_matrices.rds data/statiscal/aligned_raw_matrices.rds
Rscript script/figure2/run_sgb_three_group_limma_in_R.R
Rscript script/figure2/run_genus_three_group_limma_in_R.R
Rscript -e 'source("script/figure2/run_western_omnivore_vs_herbivores_limma_in_R.R")'

Rscript script/figure1-map/plot_figure1_map.R
Rscript script/figure2/plot_tarsier_stacked_bars_in_R.R
Rscript -e 'options(figure2_add_family_donut=TRUE); source("script/figure2/assemble_figure2_balanced_183mm_no_background_in_R.R")'
Rscript script/figure3/run_fisher_ko_carriage.R
Rscript script/figure3/plot_figure2.R
Rscript script/figure4/plot_figure3_schemeA_in_R.R
Rscript script/figure4/prepare_figure3b_diet_tests_in_R.R
Rscript script/figure4/plot_figure3b_supplement_in_R.R
Rscript script/figure5/recompute_limma.R
Rscript script/figure5/run_figure5.R
Rscript script/figure5/supplement_sgb_traits/analyze_sgb_binary_fisher.R
Rscript script/figure5/supplement_sgb_traits/draw_figure5_supplement.R

# Additional manuscript panels use the same public inputs and saved tree draws.
Rscript script/figure1-species/plot_species_by_continent.R
Rscript script/figure1-map/rarefaction_figure1_map.R
Rscript script/figure1-map/plot_alpha_diversity_250k_diet_484_vertical.R
Rscript script/figure2/plot_gtdb_bac120_sgb_host_origin_circular.R
Rscript script/figure4/plot_diet_groups.R
Rscript script/figure4/plot_sampletree.R
FIGURE4_CD_PDF_ONLY=1 Rscript script/figure4/plot_all_taxa.R

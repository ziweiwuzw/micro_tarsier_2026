# Primate gut metagenome analysis

Code and processed inputs accompanying the western tarsier comparative metagenome study. 

| Directory | Contents | Start here |
| --- | --- | --- |
| [`upstream/`](upstream/README.md) | Read filtering, assembly, genome recovery, annotation and KMA profiling | [`upstream/README.md`](upstream/README.md) |
| [`downstream/`](downstream/README.md) | Processed inputs, statistical analyses and figure generation | [`downstream/run_figures.sh`](downstream/run_figures.sh) |
| [`figures/`](figures/) | PNG previews of the current manuscript figures | [Figure 1](figures/Figure1.png) |

## Reproduce the figures

With R 4.4 and the packages listed in the [downstream guide](downstream/README.md), run:

```bash
bash downstream/run_figures.sh
```

The command writes figures under `downstream/Figure1-Map/` through `downstream/Figure5/`. It recalculates the published diet-only limma contrasts, the two Fisher analyses, and the four-distance PERMANOVA and PCo1 PGLS results before plotting. Figure 4's resampled microbiome trees are supplied in a derived plotting cache; the raw read and MAG-level files needed to regenerate them from the beginning are not distributed.

The `upstream/` scripts document processing from reads to SGBs, but require the original reads, host references, annotation databases and a Slurm environment. The public `downstream/data/` directory contains the processed inputs needed for the figures. See [software and parameters](upstream/SOFTWARE_AND_PARAMETERS.md) for the upstream tool versions.

## Current figures

The PNGs below are previews of the final assembled figures. Run `downstream/run_figures.sh` to regenerate the corresponding PDF, SVG and PNG files from the public inputs.

### Figure 1

![Figure 1 map](figures/Figure1.png)

### Figure 2

![Figure 2 host and diversity profiles](figures/Figure2.png)

### Figure 3

![Figure 3 SGB genomic functions](figures/Figure3.png)

### Figure 4

![Figure 4 microbiome structure and selected taxa](figures/Figure4.png)

### Figure 5

![Figure 5 dietary functional potential](figures/Figure5.png)

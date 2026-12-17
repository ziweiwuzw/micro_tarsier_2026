# Upstream processing

These scripts cover the read-to-SGB workflow described in the Materials and Methods. They were developed for Slurm; set the input, reference database, Conda and output paths before running them. `/path/to/` entries are placeholders.

| Stage | Entry point | Main output |
| --- | --- | --- |
| 1. Read quality control and host removal | [`01_reads_qc_host/process_reads_fastp.sh`](01_reads_qc_host/process_reads_fastp.sh), then [`remove_host_reads.slurm`](01_reads_qc_host/remove_host_reads.slurm) | Filtered paired reads; four focal samples also have a CCMetagen branch in `01_reads_qc_host/ccmetagen/` |
| 2. Assembly and binning | [`02_assembly_binning/assemble_samples.slurm`](02_assembly_binning/assemble_samples.slurm), [`submit_joint_binning.sh`](02_assembly_binning/submit_joint_binning.sh), [`submit_comebin.sh`](02_assembly_binning/submit_comebin.sh), then [`refinement/submit.sh`](02_assembly_binning/refinement/submit.sh) | Candidate MAGs from SemiBin2, VAMB and COMEBin after refinement |
| 3. Quality, SGBs and abundance | [`03_mag_sgb_kma/submit.sh`](03_mag_sgb_kma/submit.sh) | CheckM2-filtered MAGs, dRep SGBs, GTDB-Tk assignments, KMA counts/TPM and rarefaction profiles |
| 4. Gene and function annotation | [`04_sgb_annotation/submit.sh`](04_sgb_annotation/submit.sh) | Prodigal, DRAM2/KOfam, dbCAN, VFDB and FeGenie outputs |

The two binning paths meet at refinement. KMA profiling and annotation begin after SGB construction. Software versions and main settings are in [SOFTWARE_AND_PARAMETERS.md](SOFTWARE_AND_PARAMETERS.md). The processed abundance and annotation matrices used for manuscript figures are in [`../downstream/data/`](../downstream/data/).

The public scripts do not include sequencing reads, assemblies, MAG FASTA files, host references, reference databases, Slurm job logs or the private sample-to-study ID crosswalk.

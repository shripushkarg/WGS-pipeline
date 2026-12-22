# WGS germline variant calling

A Snakemake workflow that takes paired FASTQ files to a filtered, jointly genotyped VCF.

```
FASTQ -> fastp -> BWA-MEM -> MarkDuplicates -> (BQSR) -> HaplotypeCaller GVCFs -> joint genotyping -> hard filters -> VCF
                                                 QC: flagstat, mosdepth, bcftools stats, MultiQC
```

## Run it

1. Install Snakemake 8 or later: `conda create -n snakemake -c conda-forge -c bioconda "snakemake>=8" pandas`
2. List your samples in `config/samples.csv` (`sample,R1,R2`).
3. Set the reference in `config/config.yaml`.
4. Preview, then run:

```bash
./run_pipeline.sh --cores 16 --dry-run
./run_pipeline.sh --cores 16
```

For an SGE cluster, install `snakemake-executor-plugin-cluster-generic` and use the command at the top of `run_pipeline.sh`. Each tool's version is pinned in `workflow/envs/`, and Snakemake installs them on first run.

## Output

| File | What it is |
|---|---|
| `results/variants/cohort.filtered.vcf.gz` | All samples, joint genotyped. `FILTER` is `PASS` or the name of the filter that failed |
| `results/multiqc/multiqc_report.html` | Read, alignment, duplicate, coverage and variant QC |
| `results/bam/*.bam` | Analysis-ready alignments, duplicates marked |

## Choices worth knowing

- **Duplicates are marked, not removed.** GATK ignores them, and the BAM keeps every read.
- **Base recalibration is optional.** It runs when `known_sites` lists VCFs such as dbSNP and Mills indels. Without them it is skipped.
- **Hard filters** follow GATK's published thresholds, which suit small cohorts. For larger whole-genome cohorts, consider VQSR.
- **Calling is split by contig** and run in parallel. Contig names in the config must match the reference.
- Germline only. For tumor samples use Mutect2 instead.

## Test it

This simulates two samples with known variants, runs everything, and compares the calls with the truth:

```bash
python tests/make_toy_data.py toy
snakemake -s workflow/Snakefile --configfile toy/config.yaml --cores 2 --software-deployment-method conda
python tests/make_toy_data.py toy --check
```

#!/usr/bin/env bash
# Local:  ./run_pipeline.sh --cores 16
# SGE:    ./run_pipeline.sh --executor cluster-generic --jobs 32 \
#           --cluster-generic-submit-cmd "qsub -cwd -P YOUR_PROJECT -pe smp {threads}"
set -euo pipefail
cd "$(dirname "$0")"
snakemake -s workflow/Snakefile --software-deployment-method conda "$@"

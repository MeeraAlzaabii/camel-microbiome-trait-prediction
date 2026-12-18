#!/bin/bash
#SBATCH -J fcmp_sra
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/sra_%j.out
set -eo pipefail
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
export MAMBA_ROOT_PREFIX=$W/mamba
$W/bin/micromamba install -y -q -p $W/env_proc -c conda-forge -c bioconda sra-tools
$W/env_proc/bin/fasterq-dump --version 2>&1 | head -3 || true
$W/env_proc/bin/vdb-validate --version 2>&1 | head -2 || true
for t in fastp bowtie2 samtools seqkit pigz; do command -v $W/env_proc/bin/$t > /dev/null && echo "$t ok"; done
echo "== done"

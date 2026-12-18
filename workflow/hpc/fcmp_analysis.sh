#!/bin/bash
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 04:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/analysis_%j.out
set -eo pipefail
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
export MAMBA_ROOT_PREFIX=$W/mamba MODE=${1:-published}
[ -x $W/env_py/bin/python ] || $W/bin/micromamba create -y -q -p $W/env_py -c conda-forge python=3.11 numpy pandas scipy 'scikit-learn>=1.6' matplotlib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
$W/env_py/bin/python -u $W/age_validation.py --mode $MODE

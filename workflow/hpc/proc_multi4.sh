#!/bin/bash
#SBATCH -J fcmp_multi
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 64
#SBATCH --mem=160G
#SBATCH -t 24:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/multi_%j.out
# Runs the given sample numbers 4 at a time in ONE job: the 45 GB XTree database is cached once, and each sample's
# scratch lives on node-local disk ($TMPDIR), so the NFS quota only ever holds the small result files.
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
cd $W; echo "== start $(date) host=$(hostname) TMPDIR=$TMPDIR samples: $*"
run_one(){ export SLURM_ARRAY_TASK_ID=$1 SLURM_CPUS_PER_TASK=16
  if bash $W/proc_sample_v4.sh > $W/logs/lane_$1.out 2>&1; then echo "ok $1 $(date +%T)"; else echo "FAILED $1 $(date +%T)"; fi; }
export -f run_one; export W
printf '%s\n' "$@" | xargs -P 4 -I{} bash -c 'run_one {}'
echo "== end $(date)"

#!/bin/bash
#SBATCH -J mitogate
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -t 10:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/ext_gate/logs/mitogate_%j.out
#SBATCH -e /home/meera.alzaabi/claude-science-jobs/ext_gate/logs/mitogate_%j.out
set -u
BASE=/home/meera.alzaabi/claude-science-jobs/ext_gate
PROC=/home/meera.alzaabi/claude-science-jobs/fcmp_run/env_proc
export PATH=$PROC/bin:$PATH
SCRATCH=${TMPDIR:-/tmp}/mitogate.$SLURM_JOB_ID
mkdir -p "$SCRATCH" "$BASE/res" "$BASE/logs"
trap 'rm -rf "$SCRATCH"' EXIT
export NCBI_HOME="$SCRATCH/ncbi"; mkdir -p "$NCBI_HOME"
vdb-config --restore-defaults >/dev/null 2>&1 || true

cd "$BASE"
if [ ! -f ref/mito.1.bt2 ]; then
  cat ref/NC_009849.1.fa ref/NC_009628.2.fa > ref/mito.fa
  # shorten names: dromedary / bactrianus
  sed -i 's/^>NC_009849.1.*/>dromedary/; s/^>NC_009628.2.*/>bactrianus/' ref/mito.fa
  bowtie2-build -q ref/mito.fa ref/mito
fi

run_one () {
  local ACC=$1 ALIAS=$2
  local W="$SCRATCH/$ACC"; mkdir -p "$W"
  if [ -s "$BASE/res/$ACC.tsv" ]; then echo "[$ACC] cached"; return 0; fi
  echo "[$ACC] start $(date +%T)"
  ( cd "$W" && timeout 5400 fastq-dump --split-spot --skip-technical -X 2000000 -Z "$ACC" 2>"$W/dump.err" ) \
    | bowtie2 --very-sensitive-local -p 5 -x "$BASE/ref/mito" -U - --no-unal -S "$W/hits.sam" 2>"$W/bt2.err"
  local NMAP; NMAP=$(grep -vc '^@' "$W/hits.sam" 2>/dev/null || echo 0)
  python3 - "$ACC" "$ALIAS" "$W/hits.sam" "$BASE/res/$ACC.tsv" <<'PY'
import sys,re
acc,alias,sam,out=sys.argv[1:5]
best={}
for line in open(sam):
    if line.startswith('@'): continue
    f=line.rstrip('\n').split('\t')
    qn,flag,ref=f[0],int(f[1]),f[2]
    if flag & 0x100 or flag & 0x800: continue
    AS=NM=None
    for t in f[11:]:
        if t.startswith('AS:i:'): AS=int(t[5:])
        elif t.startswith('NM:i:'): NM=int(t[5:])
    alen=sum(int(n) for n,o in re.findall(r'(\d+)([MIDNSHP=X])',f[5]) if o in 'MID')
    if AS is None: continue
    cur=best.get(qn)
    if cur is None or AS>cur[1]: best[qn]=(ref,AS,NM,alen)
    elif AS==cur[1] and ref!=cur[0]: best[qn]=('tie',AS,NM,alen)
cnt={'dromedary':0,'bactrianus':0,'tie':0}
ident={'dromedary':[],'bactrianus':[]}
for ref,AS,NM,alen in best.values():
    cnt[ref]=cnt.get(ref,0)+1
    if ref in ident and NM is not None and alen>0: ident[ref].append(1-NM/alen)
def mn(v): return round(sum(v)/len(v),5) if v else ''
tot=cnt['dromedary']+cnt['bactrianus']
with open(out,'w') as fh:
    fh.write("run\talias\tn_mito_reads\tn_best_dromedary\tn_best_bactrianus\tn_tie\tfrac_dromedary\tmean_ident_dromedary\tmean_ident_bactrianus\n")
    fh.write(f"{acc}\t{alias}\t{len(best)}\t{cnt['dromedary']}\t{cnt['bactrianus']}\t{cnt['tie']}\t"
             f"{round(cnt['dromedary']/tot,5) if tot else ''}\t{mn(ident['dromedary'])}\t{mn(ident['bactrianus'])}\n")
PY
  echo "[$ACC] done mapped=$NMAP $(date +%T)"
  rm -rf "$W"
}

N=0
tail -n +2 runs.tsv | while IFS=$'\t' read -r acc samp alias title rc bc sn cd; do
  run_one "$acc" "$alias" &
  N=$((N+1))
  if [ $((N % 6)) -eq 0 ]; then wait; fi
done
wait

head -1 "$(ls res/*.tsv | head -1)" >| mito_species_gate.tsv
for f in res/*.tsv; do tail -n +2 "$f" >> mito_species_gate.tsv; done
echo "=== RESULT ==="
cat mito_species_gate.tsv
touch "$BASE/GATE_DONE"

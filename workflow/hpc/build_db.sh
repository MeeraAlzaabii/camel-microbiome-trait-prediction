#!/bin/bash
#SBATCH -J fcmp_db
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 16
#SBATCH --mem=128G
#SBATCH -t 06:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/db_%j.out
set -eo pipefail
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
export PATH=$W/bin:$W/env_proc/bin:/usr/bin:/bin
cd $W; mkdir -p ref/db; echo "== start $(date) $(hostname)"

echo "== linearise MAGs: one record per genome, named by file (lingenome-style)"
if [ ! -s ref/fcmp.lin.fa ]; then
  for f in ref/mags/FCMP_MAGs/*.fa.gz; do
    n=$(basename $f .fa.gz); echo ">$n"
    { pigz -dc $f | grep -v '^>' || true; } | tr -d '\n\r'; echo
  done > ref/fcmp.lin.fa.tmp
  mv ref/fcmp.lin.fa.tmp ref/fcmp.lin.fa
fi
awk 'NR%2==1{h++} NR%2==0{n++; s+=length($0)} END{print "records",h,"seqs",n,"total_bp",s}' ref/fcmp.lin.fa
echo "duplicate names: $(grep '^>' ref/fcmp.lin.fa | sort | uniq -d | wc -l)"
grep '^>' ref/fcmp.lin.fa | sed 's/^>//' | awk '{print $1"\tFCMP;"$1}' > ref/fcmp.map
wc -l ref/fcmp.map

echo "== build XTree databases (k=29): comp2 (README-recommended for large DBs) and comp0 (all k-mers)"
for spec in "k29c2 2" "k29c0 0"; do
  set -- $spec
  if [ ! -s ref/db/fcmp_$1.xtr ]; then
    if xtree BUILD --seqs ref/fcmp.lin.fa --map ref/fcmp.map --db ref/db/tmp_$1.xtr --comp $2 --k 29 --threads 16 --log-out ref/db/fcmp_$1.buildlog > logs/xtbuild_$1.log 2>&1; then
      mv ref/db/tmp_$1.xtr ref/db/fcmp_$1.xtr; echo "built $1"
    else echo "BUILD $1 FAILED"; tail -5 logs/xtbuild_$1.log; rm -f ref/db/tmp_$1.xtr; fi
  fi
done
ls -l ref/db/*.xtr
[ -n "$(ls ref/db/*.xtr 2>/dev/null)" ] || { echo "no database built"; exit 1; }

echo "== XTree smoke test on 1M real reads (names, columns, multi-member gzip)"
set +o pipefail
curl -sS --fail -L https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR292/077/SRR29277977/SRR29277977_1.fastq.gz 2>/dev/null | zcat 2>/dev/null | head -n 4000000 | gzip -1 > ref/test_1M.fq.gz
set -o pipefail
ls -l ref/test_1M.fq.gz
cat ref/test_1M.fq.gz ref/test_1M.fq.gz > ref/test_2M.fq.gz
for d in $(ls ref/db/*.xtr | xargs -n1 basename | sed 's/^fcmp_//;s/\.xtr$//'); do
  for t in 1M 2M; do
    xtree ALIGN --db ref/db/fcmp_$d.xtr --seqs ref/test_$t.fq.gz --threads 16 --cov-out ref/test_$t.$d.cov --ref-out ref/test_$t.$d.ref > ref/test_$t.$d.stdout 2>&1
    echo "-- $d $t : cov rows $(wc -l < ref/test_$t.$d.cov)"; tail -3 ref/test_$t.$d.stdout
  done
  head -1 ref/test_1M.$d.cov | tr '\t' '\n' | cat -n | sed -n '1,25p' | tr '\n' ' '; echo
  sed -n '2,4p' ref/test_1M.$d.cov | cut -f1-3
done
echo "== done $(date)"

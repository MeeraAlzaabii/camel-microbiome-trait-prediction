#!/bin/bash
#SBATCH -J fcmp_proc
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 16
#SBATCH --mem=56G
#SBATCH -t 24:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/proc_%a_%A.out
set -eo pipefail
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
export PATH=$W/bin:$W/env_proc/bin:/usr/bin:/bin
T=${SLURM_CPUS_PER_TASK:-16}
IFS=$'\t' read -r RUN SID ALIAS PAIRS <<< "$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $W/samples2.tsv)"
OUT=$W/out/$SID; mkdir -p $OUT
[ -f $OUT/DONE ] && { echo "already done $SID"; exit 0; }
S=${TMPDIR:-/tmp}/fcmp_$SID; rm -rf $S; mkdir -p $S; cd $S; trap 'cd /; rm -rf "$S"' EXIT   # node-local scratch (3.5 TB per node); never the NFS quota
DBS=k29c0
tm(){ echo -e "$1\t$(date +%s)" >> $OUT/timing.tsv; }
: > $OUT/timing.tsv; tm start
echo "== $SID $RUN $(hostname) T=$T DBS=$DBS"

# 1. download .sra from the NCBI AWS open-data mirror (ENA was ~0.35 MB/s), validate, convert to FASTQ
dl(){ for i in 1 2 3 4 5 6 7 8; do curl -sS --fail -L -C - -o "$2" "$1" && return 0; sleep 30; done; return 1; }
dl https://sra-pub-run-odp.s3.amazonaws.com/sra/$RUN/$RUN $RUN.sra
tm download
vdb-validate $RUN.sra > $OUT/vdb_validate.txt 2>&1 || true
grep -qi 'consistent' $OUT/vdb_validate.txt || { echo "vdb-validate did not report a consistent file"; cat $OUT/vdb_validate.txt; exit 1; }
mkdir -p fqtmp
fasterq-dump $RUN.sra -O $S -e $T -t $S/fqtmp --split-3 > $OUT/fasterq.log 2>&1
rm -rf fqtmp $RUN.sra
pigz -p $T -1 ${RUN}_1.fastq ${RUN}_2.fastq; mv ${RUN}_1.fastq.gz r1.fq.gz; mv ${RUN}_2.fastq.gz r2.fq.gz
seqkit stats -T -j $T r1.fq.gz r2.fq.gz > $OUT/seqkit_raw.tsv
N1=$(awk 'NR==2{print $4}' $OUT/seqkit_raw.tsv); N2=$(awk 'NR==3{print $4}' $OUT/seqkit_raw.tsv)
[ "$N1" = "$PAIRS" ] && [ "$N2" = "$PAIRS" ] || { echo "READ COUNT MISMATCH: got $N1/$N2 expected $PAIRS pairs"; exit 1; }
( set +o pipefail; zcat r1.fq.gz | awk 'NR%4==0' | head -n 20000 | fold -w1 | sort -u | wc -l ) > $OUT/quality_symbols.txt
echo "distinct quality symbols in first 5000 reads: $(cat $OUT/quality_symbols.txt)"
tm convert

xt(){ for d in $DBS; do xtree ALIGN --db $W/ref/db/fcmp_$d.xtr --seqs $1 --threads $T --cov-out $OUT/$2.$d.cov --ref-out $OUT/$2.$d.ref --log-out $OUT/$2.$d.xlog > $OUT/$2.$d.stdout 2>&1; done; }

# 2. AUTHOR-EQUIVALENT: reads as deposited (provider-cleaned), no host removal -> XTree
cat r1.fq.gz r2.fq.gz > all.fq.gz
xt all.fq.gz A; rm -f all.fq.gz; tm xtree_A
for d in $DBS; do
  { [ "$(wc -l < $OUT/A.$d.cov)" -gt 500 ] && head -1 $OUT/A.$d.cov | grep -q XCov_adamantium; } || { echo "SANITY FAIL: XTree output for $d"; exit 1; }
done

# 3. STANDARD preprocessing: adapter/quality trimming + length/complexity filters (fastp)
fastp -i r1.fq.gz -I r2.fq.gz -o c1.fq.gz -O c2.fq.gz --detect_adapter_for_pe \
  --qualified_quality_phred 15 --unqualified_percent_limit 40 --n_base_limit 5 --length_required 50 \
  --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
  --low_complexity_filter --complexity_threshold 30 \
  --thread 16 --json $OUT/fastp.json --html $OUT/fastp.html > $OUT/fastp.log 2>&1
rm -f r1.fq.gz r2.fq.gz; tm fastp

# 4. host removal: map to C. dromedarius RefSeq GCF_036321535.1, keep pairs with BOTH mates unmapped
bowtie2 -x $W/ref/camdro --very-sensitive-local -p $T -1 c1.fq.gz -2 c2.fq.gz 2> $OUT/bowtie2_host.log \
 | samtools view -@ 4 -u -f 12 -F 256 - \
 | samtools fastq -@ 4 -n -c 4 -1 nh_1.fq.gz -2 nh_2.fq.gz -0 /dev/null -s /dev/null -
rm -f c1.fq.gz c2.fq.gz; tm host_removal
seqkit stats -T -j 8 nh_1.fq.gz > $OUT/seqkit_hostdepleted_R1.tsv

# 5. STANDARD-processed reads -> XTree
cat nh_1.fq.gz nh_2.fq.gz > all.fq.gz
xt all.fq.gz B; tm xtree_B

cd $W; rm -rf $S; touch $OUT/DONE; tm done
echo "== finished $SID"

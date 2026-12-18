#!/bin/bash
#SBATCH -J fcmp_setup
#SBATCH -p cscc-cpu-p
#SBATCH -A cscc-users
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -o /home/meera.alzaabi/claude-science-jobs/fcmp_run/logs/setup_%j.out
set -eo pipefail
W=/home/meera.alzaabi/claude-science-jobs/fcmp_run
cd $W; export PATH=$W/bin:/usr/bin:/bin
echo "== start $(date)"; hostname

echo "== micromamba + processing env"
[ -x bin/micromamba ] || tar -xjf /home/meera.alzaabi/claude-science-jobs/mm.tar.bz2 -C $W bin/micromamba
export MAMBA_ROOT_PREFIX=$W/mamba
[ -x env_proc/bin/fastp ] || bin/micromamba create -y -q -p $W/env_proc -c conda-forge -c bioconda fastp bowtie2 samtools seqkit pigz
for t in fastp bowtie2 samtools seqkit pigz; do ($W/env_proc/bin/$t --version 2>&1 || $W/env_proc/bin/$t version 2>&1 || true) | head -1; done

echo "== XTree from source"
X=/home/meera.alzaabi/claude-science-jobs/2FP-XTree
( cd $X && git rev-parse HEAD )
if gcc -O3 -std=gnu11 -fopenmp $X/src/xtree.c -o bin/xtree -lz -lm 2>bin/xtree_compile.err; then echo "compiled from source"; else echo "COMPILE FAILED, using repo prebuilt"; head -5 bin/xtree_compile.err; cp $X/xtree bin/xtree; chmod +x bin/xtree; fi
sha256sum bin/xtree; (bin/xtree 2>&1 || true) | head -3

echo "== host genome GCF_036321535.1 (Camelus dromedarius, RefSeq reference)"
H=GCF_036321535.1_mCamDro1.pat; U=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/036/321/535/$H
mkdir -p ref
[ -s ref/host.fna.gz ] || curl -sS --fail -L -o ref/host.fna.gz $U/${H}_genomic.fna.gz
EXP=$(curl -sS --fail -L $U/md5checksums.txt | grep "${H}_genomic.fna.gz" | cut -d' ' -f1)
echo "$EXP  ref/host.fna.gz" | md5sum -c -
[ -s ref/camdro.1.bt2 ] || $W/env_proc/bin/bowtie2-build --threads 16 ref/host.fna.gz ref/camdro > logs/bt2build.log 2>&1
ls -l ref/camdro*.bt2

echo "== FCMP MAGs (Zenodo 11423595)"
[ -s ref/FCMP_MAGs.zip ] || curl -sS --fail -L -o ref/FCMP_MAGs.zip 'https://zenodo.org/records/11423595/files/FCMP_MAGs.zip?download=1'
echo "1ad42d5854c48466ff5fb27c07b8c3c4  ref/FCMP_MAGs.zip" | md5sum -c -
[ -d ref/mags ] || unzip -q -o ref/FCMP_MAGs.zip -d ref/mags
find ref/mags -type f | sed 's/.*\.//' | sort | uniq -c
find ref/mags -type f | head -5; find ref/mags -type f | wc -l; du -sh ref/mags
echo "== done $(date)"

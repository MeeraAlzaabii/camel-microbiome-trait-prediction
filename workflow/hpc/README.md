# workflow/hpc - FCMP reprocessing on the MBZUAI SLURM cluster

These scripts re-profiled the raw reads of all 55 FCMP samples (BioProject PRJNA1119051)
against the authors' 3,165 MAGs, with and without host-read removal, and compared the result
with the published coverage tables. They also contain the host-species test on the candidate
external cohort (PRJNA1256226). 


Since this code specifically was just a sensitivity check (reprofiling; not part of the main analysis. It is also **incomplete**), it was conducted with the assistance of Claude Science and reviewed by the authors. 
 **Requirements.** These scripts run only on a SLURM cluster. Absolute paths under `/home/meera.alzaabi/claude-science-jobs/` are hard-coded in each script, and they need a ~60 GB reference folder (the XTree database alone is 42 GB), 56–160 GB of RAM per job, and about 800 GB of reads streamed from NCBI.

## Run order

| # | File | What it does |
|---|------|--------------|
| 1 | `mk_samples.py` | Builds a sample sheet from the ENA run report (`ena_PRJNA1119051.tsv`). |
| 2 | `setup.sh` | Creates the tool environment, compiles XTree, downloads the *C. dromedarius* genome (GCF_036321535.1) and builds its Bowtie 2 index, downloads the MAGs (Zenodo 11423595). |
| 3 | `build_db.sh` | Builds the XTree database from the MAGs (k = 29). |
| 4 | `sra_install.sh` | Adds sra-tools for faster downloads from the NCBI mirror. |
| 5 | `mk_samples2.py` | Writes `samples2.tsv`: run, camel ID and expected read-pair count. |
| 6 | `proc_sample_v4.sh`, run 4 at a time by `proc_multi4.sh` | Per sample: download and verify reads → **A**: XTree on reads as deposited (as the authors did) → **B**: fastp trimming, Bowtie 2 host removal, XTree again. |
| 7 | `fcmp_analysis.sh` → `age_validation.py` | Compares A and B with the published tables and reruns the age models (`--mode published`, then `--mode full`). |
| 8 | `mitogate.sh` | Maps 2M reads per library of PRJNA1256226 (`runs.tsv`) to the dromedary and Bactrian mitogenomes to check the host species. |

Earlier versions of the per-sample script processed the first 18 samples; they differ from v4
only in database list, memory and scratch location, not in any tool or setting, so they are not
included.

## Software

XTree (2FP-XTree commit `1662e9d`), sra-tools 3.4.1, fastp 1.4.0, Bowtie 2 2.5.5,
samtools 1.25, seqkit 2.14.0; Python 3.11 with scikit-learn 1.9.1. Versions were not pinned;
these are what the environments resolved to.

## Not scripted

Done by hand and not included: cloning XTree, downloading the authors' tables (in this
repository, `scripts/download_data.py` does that), fetching the ENA run reports and the two
mitogenomes, and all `sbatch` job submissions.

## Known defects left as run

- `age_validation.py`: the last summary line fails on a text column, after all other outputs
  are written; only `concordance_summary.tsv` was lost (recomputed afterwards on a laptop).
- `build_db.sh`: its optional smoke test fails silently if ENA is unreachable.
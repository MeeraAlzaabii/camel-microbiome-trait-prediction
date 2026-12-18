# Camel Gut Microbiome and host traits

This is reanalysis of the Fathi Camel Microbiome Project (FCMP) dataset: 55 dromedary camels from 27 herds, 3,165 MAGs grouped into 729 genera.

 Our research question asks which host traits (age, diet, pregnancy, body condition) relate to the gut microbiome, and which can be predicted using the microbiome profiles

This is part of the course project for CBIO7102 at MBZUAI (Fall 2026) by **Meera Alzaabi** and **Esraa Alameri**.


## Data

Input files come from the original authors' repository ([mubar003/Camel_microbiome_paper](https://github.com/mubar003/Camel_microbiome_paper), commit `50ddb37`) and are not stored here. They are downloaded into `data/raw/` and checked against `metadata/checksums.sha256`. The data remain under the authors' terms.

Original study: Mubaraki et al. (2025), *PLOS ONE*, doi:[10.1371/journal.pone.0328194](https://doi.org/10.1371/journal.pone.0328194).

## Run

Requires [Pixi](https://pixi.sh).

```bash
git clone https://github.com/MeeraAlzaabii/camel-microbiome-trait-prediction.git
cd camel-microbiome-trait-prediction
pixi run reproduce
```


This downloads and verifies the data, runs `notebooks/camel-microbiome.ipynb` and renders it to HTML
(about 40 minutes). Tables and figures are written to `results/`. With the default settings, the run
reproduces our report's numbers.

Settings (paths, seed, quick test mode) are in `config/config.yaml`.


## Layout

```
config/         settings
metadata/       data sources and checksums
scripts/        download and verification
notebooks/      analysis notebook
workflow/hpc/   raw-read reprocessing on SLURM (sensitivity check, see its README)
```


## License

Code: MIT. Data: original authors' terms.
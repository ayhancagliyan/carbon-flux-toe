# Time of emergence of ecosystem carbon flux trends

This repository contains the R code and data for our manuscript:

**When Do Ecosystem Carbon Flux Trends Emerge? Evidence from Long-Term Eddy Covariance Observations**

Ayhan Cagliyan and Ankur Desai

## Overview

We study how long it takes to detect trends in ecosystem carbon fluxes (NEE, GPP and RECO). We use long-term eddy covariance data, dynamical adjustment and moving averages to study the time of emergence (ToE) of these trends.

## Data sources

- [FLUXNET Shuttle](https://fluxnet.org/download-data/)
- [AmeriFlux](https://ameriflux.lbl.gov/data/)
- [ERA5](https://doi.org/10.24381/cds.f17050d7)

The data include annual carbon flux records from 171 screened sites and ERA5 sea-level pressure data. Site DOIs and PIDs are listed in [DATA_SOURCES.csv](DATA_INPUT/DATA_SOURCES.csv).

## Repository structure

- `CODE/`: R scripts for the analysis, figures and tables.
- `DATA_INPUT/`: Input data and data sources.
- `METADATA/`: Site coordinates.
- `docs/`: R package versions and technical notes.
- `run_all.R`: Main script to run the analysis.

## Running the analysis

Download and extract the repository. Use R 4.5.1 and install the packages listed in [tested_R_environment.txt](docs/tested_R_environment.txt).

Open the main repository folder as your working directory in RStudio and run:

```r
source("run_all.R")
```

The results are saved in the `RUNS/` folder. The original workflow has been tested. A final test of this repository is pending.

## Citation and license

If you use this code, please cite our manuscript and the original data sources.

The FLUXNET and AmeriFlux data are shared under CC BY 4.0. See [DATA_README.md](DATA_INPUT/DATA_README.md) for data licenses and acknowledgments.

This repository is private for author review. The code license is not yet final.

# Time of emergence of ecosystem carbon flux trends

R analysis code for the manuscript **When Do Ecosystem Carbon Flux Trends Emerge? Evidence from Long-Term Eddy Covariance Observations** (Ayhan Cagliyan and Ankur Desai).

**Private working repository. Not a public release.** Data provenance, redistribution permissions, author approval and the final code license are pending.

## Analysis workflow

The analysis starts with annual eddy covariance carbon flux series and ERA5 sea-level pressure inputs. It estimates time of emergence (ToE) of net ecosystem exchange (NEE), gross primary productivity (GPP), and ecosystem respiration (RECO). The workflow includes dynamical adjustment, centered moving averages, statistical summaries, sensitivity analyses, and paper figures and tables.

- `CODE/`: 37 analysis scripts and one shared ToE function.
- `SCRIPT_ORDER.txt`: execution order (historical script numbering is retained).
- `run_all.R`: tested integrated runner and validation routine.
- `REFERENCE_MAP.csv`, `FIGURE_MAP.csv`: validation targets and figure mapping, not reference data.
- `docs/`: test environment and methodological recovery notes.

## Running the analysis

This code-only draft is **not runnable by itself**. The tested runner is unchanged and requires the matching `DATA_INPUT/`, `METADATA/` and `REFERENCE/` directories from the private integrated package. These directories are deliberately not distributed here while data permissions are under review. Reference files are used for validation only, not as analysis inputs.

The required input layout is:

```text
DATA_INPUT/flux_sites/           # 171 annual site CSV files
DATA_INPUT/slp/era5_djf_slp_global_1989_2025.nc
DATA_INPUT/site_metadata.csv
DATA_INPUT/fluxnet_shuttle_snapshot_clean_20260507.csv
METADATA/site_coords.csv
REFERENCE/                       # matching private validation files
```

Once the authorized inputs and references are in place, use R 4.5.1 and the package versions in `docs/tested_R_environment.txt`. Open the repository root as the working directory in RStudio and run:

```r
source("run_all.R")
```

The runner creates an isolated directory under `RUNS/`, executes each script in order, and saves logs, intermediate files, tables, figures and a validation report. No packages are installed automatically. The final data acquisition instructions and a public execution workflow without private reference files remain to be completed.

## Validation status

The author reported a successful integrated Windows/R test: 37/37 scripts completed, 243/243 CSV checks passed, and 9/9 target figures were generated (7 exact image matches and 2 requiring visual review; similar jitter differences had been reviewed in earlier tests). This validates the tested annual-input workflow against its reference files, not every methodological assumption or the complete upstream processing of original tower observations.

## Known methodological and reporting notes

- The 0/360-degree longitude wrapping issue and the effect of observation-index rather than calendar-year trend estimation with gaps have not been assessed in this release.
- Table S4 was reconstructed from historical simulations. The historical-style reporting rule for equivalent baseline definitions is explicit; independent estimates are retained in diagnostic output. Table S6 uses the historical uncapped baseline. See `docs/synthetic_recovery.md`.
- Main Table 2 is reconstructed using paired Wilcoxon tests without continuity correction. The first W statistic is 636.5 rather than 636 in the manuscript; manuscript correction is pending author approval.
- Figure 6 uses verified numerical data with a reconstructed plotting layout. Exact visual reproduction of the original artwork is not claimed.

## Data availability and license

Dataset citations, access instructions and redistribution permissions are under review. No input data, reference results, manuscript, or generated figures are included in this code-only draft. The code license will be selected with the authors before public release.

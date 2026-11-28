# Data inputs and attribution — private review draft

This package contains the annual analysis inputs for *When Do Ecosystem Carbon Flux Trends Emerge? Evidence from Long-Term Eddy Covariance Observations* (Ayhan Cagliyan and Ankur Desai). Keep the repository private until the authors have confirmed final attribution and release arrangements.

## Files and provenance

- `DATA_INPUT/flux_sites/`: 171 original analysis-input CSVs, annual YEAR, NEE, GPP and RECO. Values are annual carbon fluxes (g C m−2 yr−1), extracted from the original FLUXNET annual products. Missing values are represented as in the tested input files. See `DATA_INPUT/DATA_SOURCES.csv` for the exact archive names, annual member names, NEE column selection, DOI/Handle links, existing citation text and verification status. All 171 inputs matched the selected archive's annual values in the author's source verification. No annual values have been changed in this package.
- `DATA_INPUT/site_metadata.csv` and `METADATA/site_coords.csv`: unchanged analysis metadata.
- `DATA_INPUT/fluxnet_shuttle_snapshot_clean_20260507.csv`: reduced copy of the original Shuttle snapshot, preserving all 716 rows and the exact three fields used by the Figure 1 script (site_id, location_lat, location_long). All other fields, including contact information, have been removed. This is not a complete provider metadata export.
- `DATA_INPUT/slp/era5_djf_slp_global_1989_2025.nc`: unchanged ERA5 sea-level pressure analysis input. Source: Copernicus Climate Data Store, ERA5 monthly averaged data on single levels, https://doi.org/10.24381/cds.f17050d7. Contains modified Copernicus Climate Change Service information. Data are licensed under CC BY 4.0; source information: https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-monthly-means.
- `DATA_INPUT/INPUT_SHA256.csv`: checksums of the distributed input files (excluding the checksum list itself).

The source archives are available through https://fluxnet.org/download-data/ and https://ameriflux.lbl.gov/data/. The original ZIP files and high-frequency observations are not redistributed here. The annual extracts are a subset of the providers' data, not newly processed tower measurements. The authors' download dates remain to be confirmed; the snapshot filename alone is not proof of the download dates.

## Data rights and required attribution

FLUXNET products are distributed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). See the included provider license documents and the AmeriFlux policy https://ameriflux.lbl.gov/data/data-policy/. The 24 legacy AmeriFlux FLUXNET FULLSET products have a product-level licensing basis in https://ameriflux.lbl.gov/introducing-the-ameriflux-fluxnet-data-product/. Data rights remain with the respective data providers; no code license supersedes their rights. See the individual dataset records in DATA_SOURCES.csv. Fourteen historical AmeriFlux product versions and one earlier ICOS record (DE-Hai) retain their existing verification caveats; some official citation text is incomplete. Final citation and journal placement requirements are pending author review. This is not a representation that public-release attribution is complete.

FLUXNET data products were produced and harmonized by eddy covariance regional networks and data processing centers, including AmeriFlux, ChinaFlux, European Fluxes Database, ICOS, JapanFlux, KoFlux, OzFlux, SAEON, and TERN. These products also include a modified version of ERA5 hourly data provided by the Copernicus Climate Change Service.

Funding for the AmeriFlux data service was provided by the U.S. Department of Energy Office of Science.

ChinaFlux data are from the National ecosystem science data center https://www.nesdc.org.cn

TERN data are from the TERN Data Discovery Portal https://portal.tern.org.au/browse/theme

Required network references: Yu et al. (2006), https://doi.org/10.1016/j.agrformet.2006.02.011; Ueyama et al. (2025), https://doi.org/10.5194/essd-17-3807-2025; Beringer et al. (2016), https://doi.org/10.5194/bg-13-5895-2016; Isaac et al. (2017), https://doi.org/10.5194/bg-14-2903-2017. ONEFlux reference: Pastorello et al. (2020), https://doi.org/10.1038/s41597-020-0534-3. ERA5 reference: Hersbach et al. (2020), https://doi.org/10.1002/qj.3803.

## Running the code

The data are placed in the existing directory structure. The 37 analysis scripts are unchanged. The current `run_all.R` also requires the private REFERENCE directory for validation. That directory is not included here. A reference-independent runner is still needed for a standalone public workflow. This data package has been checked for file identity and map-field equality, but the R pipeline has not been rerun on the reduced snapshot in this environment.

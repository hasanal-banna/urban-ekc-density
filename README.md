# City CO2, income and density: replication code

Code for the article "City carbon emissions do not fall as incomes rise, and denser cities emit less at every income level: evidence from 11,421 urban centres, 1990 to 2020" by Hasan Al Banna, Sultana Yeasmin and Shajidul Islam.

The code builds a panel of 11,421 urban centres (GHS Urban Centre Database R2024A, 1990 to 2020) and reproduces every table and figure in the article and the Supplementary Information. All input data are public; none are included here because of their size.

## Requirements

R 4.4 or later (the results were produced with R 4.6.2) and these packages, with the versions used:

| Package | Version | Package | Version |
|---|---|---|---|
| fixest | 0.14.2 | terra | 1.9.60 |
| sf | 1.1.4 | exactextractr | 0.10.1 |
| spdep | 1.4.3 | ggplot2 | 4.0.3 |
| spatialreg | 1.4.3 | scales | 1.4.0 |
| Matrix | 1.7.6 | rnaturalearth | 1.2.0 |
| ggrepel | 0.9.8 | patchwork | 1.3.2 |

```r
install.packages(c("fixest", "sf", "spdep", "spatialreg", "Matrix", "terra", "exactextractr",
                   "ggplot2", "scales", "rnaturalearth", "ggrepel", "patchwork"))
```

The download scripts need `bash` and `curl`. The journal figure export (`SN=1`) uses `sips`, which exists only on macOS; the standard PNG and PDF figures do not need it.

## Data

Run every script from the repository root. Small inputs go in `data/raw/`; large rasters go in `data/external/` (or set the environment variable `EXT_DATA` to another folder).

| Data | Source | Place in |
|---|---|---|
| GHS-UCDB R2024A V1.2, theme CSVs (GHSL, emissions, socioeconomic, climate) | European Commission JRC, https://human-settlement.emergency.copernicus.eu | `data/raw/ucdb2024/` |
| GHS-UCDB R2024A climate theme GeoPackage (centre polygons) | same | `data/external/ucdb2024/climate_gpkg/GHS_UCDB_THEME_CLIMATE_GLOBE_R2024A.gpkg` |
| GHS-UCDB R2019A V1.2 (CSV and GeoPackage) | same, data.europa.eu/89h/53473144-b88c-44bc-b4a3-4583ed1f547e | `data/raw/ucdb/GHS_STAT_UCDB2015MT_GLOBE_R2019A/` |
| ODIAC2023 monthly 1 km rasters | NIES, https://doi.org/10.17595/20170411.001 | downloaded by the scripts to `data/external/odiac/` |
| Harmonized DMSP/VIIRS night lights (Li et al. 2020, version 10) | figshare, https://doi.org/10.6084/m9.figshare.9828827 | `data/external/ntl/ntl2000.tif`, `ntl2005.tif`, `ntl2010.tif`, `ntl2015.tif`, `ntl2020.tif` (rename the downloaded files) |

EDGAR v8.0 CO2 and the gridded GDP of Kummu et al. (2025, constant 2017 international dollars) come inside the GHS-UCDB R2024A files.

## Run order

Main analysis (2024 release, `code/v24/`):

| Step | Script | Produces |
|---|---|---|
| 1 | `01_build_panel24.R` | `data/clean/city_panel24.csv`; Table 1 |
| 2 | `02_main24.R` | Tables 2 to 7 (income curve, density, sectors, IV, SLX, robustness) in `output/v24/` |
| 3 | `03_figures.R` | Figures 1 to 5 in `output/v24/figures/` (`SN=1 Rscript ...` for the journal TIFF versions) |
| 4 | `04_spatial_error.R` | SEM and SDEM estimates (Section 5.5); slow |
| 5 | `05_overid.R` | Sargan and cluster-robust Hansen J tests for the panel IV |
| 6 | `06_odiac24.sh` (calls `06_odiac24_extract.R`) | ODIAC CO2 summed over the centres, 60 months; downloads about 60 rasters and deletes each after use |
| 7 | `07_odiac24.R` | ODIAC results (Section 6.2, Supplementary Section S2) |
| 8 | `08_nonpoint_longdiff.R` | Non-point-source CO2 and 1990 to 2020 long differences (Section 6.4, Supplementary Section S3) |
| 9 | `09_ntl_extract.R` | Night lights summed over the centres |
| 10 | `10_ntl_check.R` | Night-light control for the ODIAC density effect (Section 6.2) |

Results with the 2019 release (Supplementary Section S1, `code/`): run `01_build_panel.R`, then `02_baseline.R`, `03_robustness.R`, `04_odiac_download.sh` (calls `04_odiac_extract.R`), `05_odiac_ekc.R`, `06_density.R`, `07_sectors.R`, `08_iv.R`, `09_spatial.R` and `10_slx.R`. `tp_info.R` holds the turning-point and Lind and Mehlum test functions used by several scripts, and `pdownload.sh` is the parallel downloader used by the ODIAC scripts.

```bash
Rscript code/v24/01_build_panel24.R
Rscript code/v24/02_main24.R
Rscript code/v24/03_figures.R
```

Standard errors are clustered by country throughout, except for regions with fewer than ten countries, where they are clustered by city.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). If you use it, please cite the article and this repository (see `CITATION.cff`).

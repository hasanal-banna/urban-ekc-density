# Sum one ODIAC monthly 1 km raster over GHS-UCDB urban centre polygons.
# Called by code/v24/06_odiac24.sh once per month:
#   Rscript code/04_odiac_extract.R <tif path> <year> <month> <output csv>
# ODIAC values are tonnes of carbon per cell per month (ODIAC2023 readme).
# Multiply by 44/12 for tonnes of CO2.

suppressPackageStartupMessages({ library(terra); library(sf); library(exactextractr) })
a <- commandArgs(trailingOnly = TRUE)
tif <- a[1]; yr <- as.integer(a[2]); mo <- as.integer(a[3]); out <- a[4]

gpkg <- file.path(Sys.getenv("EXT_DATA", "data/external"), "ucdb2024/climate_gpkg/GHS_UCDB_THEME_CLIMATE_GLOBE_R2024A.gpkg")
poly <- st_read(gpkg, layer = "GHSL_UCDB_THEME_CLIMATE_GLOBE_R2024A", quiet = TRUE)[, "ID_UC_G0"]
r <- rast(tif)
if (st_crs(poly) != st_crs(crs(r))) poly <- st_transform(poly, crs(r))

# "sum" weights each cell by the share of it inside the polygon.
s <- exact_extract(r, poly, "sum", progress = FALSE)
res <- data.frame(city_id = poly$ID_UC_G0, year = yr, month = mo, odiac_tC = s)
write.table(res, out, sep = ",", row.names = FALSE, append = file.exists(out),
            col.names = !file.exists(out))
cat(sprintf("%d-%02d: %d cities, total %.1f MtC\n", yr, mo, nrow(res), sum(s, na.rm = TRUE) / 1e6))

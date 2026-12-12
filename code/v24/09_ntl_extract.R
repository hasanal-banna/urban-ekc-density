# Sum harmonized night lights (Li et al. 2020, figshare v10, DN 0-63) over the 2025 UCDB polygons.
# Rasters in $EXT_DATA/ntl/ntlYYYY.tif (default data/external). Output: data/clean/ntl24_city.csv
suppressPackageStartupMessages({ library(terra); library(sf); library(exactextractr) })
g <- file.path(Sys.getenv("EXT_DATA", "data/external"), "ucdb2024/climate_gpkg/GHS_UCDB_THEME_CLIMATE_GLOBE_R2024A.gpkg")
poly <- st_read(g, layer = "GHSL_UCDB_THEME_CLIMATE_GLOBE_R2024A", quiet = TRUE)[, "ID_UC_G0"]
out <- do.call(rbind, lapply(c(2000, 2005, 2010, 2015, 2020), function(y) {
  r <- rast(file.path(Sys.getenv("EXT_DATA", "data/external"), sprintf("ntl/ntl%d.tif", y)))
  p <- st_transform(poly, crs(r))
  s <- exact_extract(r, p, function(v, w) c(sum = sum(v * w, na.rm = TRUE), cells = sum(w),
                    sat = sum(w[v >= 62], na.rm = TRUE)), progress = FALSE)
  s <- as.data.frame(t(s)); cat(y, "done\n")
  data.frame(city_id = poly$ID_UC_G0, year = y, ntl_sum = s$sum, ntl_cells = s$cells, ntl_sat = s$sat / s$cells)
}))
write.csv(out, "data/clean/ntl24_city.csv", row.names = FALSE)

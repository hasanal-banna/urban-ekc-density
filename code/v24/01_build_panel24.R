# Build the six-year city panel from GHS-UCDB R2024A V1.2 (main analysis).
# Run from the paper folder: Rscript code/v24/01_build_panel24.R
# Output: data/clean/city_panel24.csv (long), same column names as the 2019 panel
# where possible, so the analysis code reads either.
#
# Sources (theme CSVs in data/raw/ucdb2024; centroids from the climate theme gpkg):
#   CO2: EM_CO2_<sector>_yyyy, tonnes/year, EDGAR v8.0. Sectors AGR ENE IND RES TRA WAS.
#   GDP: SC_GDP_SUM_yyyy, PPP (Kummu et al. 2025; constant 2017 international dollars).
#   Population GH_POP_TOT_yyyy; built-up surface GH_BUS_TOT_yyyy (m2); built-up
#   volume GH_BUV_TOT_yyyy (m3). Every 5 years.
#   Temperature CL_B01_CUR_yyyy, decadal means (1990, 2000, 2010); 2005 uses 2000,
#   2015 and 2020 use 2010.
#   1975 population and built-up surface for the IV.
# Boundaries are the 2025 urban centres, fixed over time (ID_UC_G0).

suppressPackageStartupMessages(library(sf))
raw <- "data/raw/ucdb2024/"
# Read raw bytes (no re-encoding: some city names hold bytes that R's UTF-8
# conversion rejects, which silently truncated the file to a few rows). The emissions
# and socioeconomic CSVs start with a byte-order mark that ends up in the first
# column name, so that name is reset explicitly.
rd <- function(t) {
  x <- read.csv(paste0(raw, "GHS_UCDB_THEME_", t, "_GLOBE_R2024A.csv"),
                check.names = FALSE, quote = "\"", comment.char = "")
  names(x)[grepl("ID_UC_G0$", names(x))] <- "ID_UC_G0"
  stopifnot(nrow(x) == 11422)
  x
}
e <- rd("EMISSIONS"); s <- rd("SOCIOECONOMIC"); g <- rd("GHSL"); cl <- rd("CLIMATE")
# Theme files list cities in different orders: sort all by city ID and check the
# ID sets match exactly.
e <- e[order(e$ID_UC_G0), ]; s <- s[order(s$ID_UC_G0), ]
g <- g[order(g$ID_UC_G0), ]; cl <- cl[order(cl$ID_UC_G0), ]
stopifnot(anyDuplicated(e$ID_UC_G0) == 0,
          identical(e$ID_UC_G0, s$ID_UC_G0), identical(e$ID_UC_G0, g$ID_UC_G0),
          identical(e$ID_UC_G0, cl$ID_UC_G0))
num <- function(x) suppressWarnings(as.numeric(x))

gp <- file.path(Sys.getenv("EXT_DATA", "data/external"), "ucdb2024/climate_gpkg/GHS_UCDB_THEME_CLIMATE_GLOBE_R2024A.gpkg")
geo <- st_read(gp, quiet = TRUE)
idcol <- grep("^ID_UC_G0$", names(geo), value = TRUE)
cen <- suppressWarnings(st_coordinates(st_centroid(st_transform(st_make_valid(geo), 4326))))
xy <- data.frame(city_id = geo[[idcol]], lon = cen[, 1], lat = cen[, 2])

years <- c(1990, 2000, 2005, 2010, 2015, 2020)
tyear <- c(`1990` = 1990, `2000` = 2000, `2005` = 2000, `2010` = 2010, `2015` = 2010, `2020` = 2010)
sec <- c(agriculture = "AGR", energy = "ENE", industry = "IND", residential = "RES",
         transport = "TRA", waste = "WAS")

panel <- do.call(rbind, lapply(years, function(y) {
  out <- data.frame(
    city_id = e$ID_UC_G0, city = e$GC_UCN_MAI_2025, country = e$GC_CNT_GAD_2025,
    region = e$GC_DEV_USR_2025, income_group = e$GC_DEV_WIG_2025, year = y,
    pop = num(g[[paste0("GH_POP_TOT_", y)]]),
    co2 = num(e[[paste0("EM_CO2_TOT_", y)]]),
    gdp = num(s[[paste0("SC_GDP_SUM_", y)]]),
    builtup_km2 = num(g[[paste0("GH_BUS_TOT_", y)]]) / 1e6,
    volume_m3 = num(g[[paste0("GH_BUV_TOT_", y)]]),
    temp = num(cl[[paste0("CL_B01_CUR_", tyear[as.character(y)])]]),
    hdi = num(s[[paste0("SC_SEC_HDI_", y)]]),
    ghg = num(e[[paste0("EM_GHG_TOT_", y)]]),
    pm25_emis = num(e[[paste0("EM_PM2_TOT_", y)]]),
    nox_emis = num(e[[paste0("EM_NOX_TOT_", y)]]))
  for (nm in names(sec)) out[[paste0("co2_", nm)]] <- num(e[[paste0("EM_CO2_", sec[nm], "_", y)]])
  out
}))

tiv <- data.frame(city_id = g$ID_UC_G0, pop75 = num(g$GH_POP_TOT_1975),
                  builtup75_km2 = num(g$GH_BUS_TOT_1975) / 1e6)
tiv$density75 <- ifelse(tiv$pop75 > 0 & tiv$builtup75_km2 > 0, tiv$pop75 / tiv$builtup75_km2, NA)
panel <- merge(panel, tiv, by = "city_id")
panel <- merge(panel, xy, by = "city_id", all.x = TRUE)

panel$co2pc   <- panel$co2 / panel$pop
panel$gdppc   <- panel$gdp / panel$pop
panel$density <- panel$pop / panel$builtup_km2
panel$floorpc <- panel$volume_m3 / panel$pop          # built volume per person, m3
panel$ghgpc   <- panel$ghg / panel$pop

# Same sample rule as the 2019 panel: drop implausible GDP per person (< 200).
panel$in_sample <- with(panel, pop >= 1000 & gdppc >= 200 & co2pc > 0 &
                          is.finite(density) & builtup_km2 > 0)
panel <- panel[order(panel$city_id, panel$year), ]
dir.create("data/clean", showWarnings = FALSE)
write.csv(panel, "data/clean/city_panel24.csv", row.names = FALSE)

ok <- panel$in_sample
cat("Rows:", nrow(panel), " usable:", sum(ok), " cities:", length(unique(panel$city_id)),
    " countries:", length(unique(panel$country)), "\n")
cat("Cities usable in all 6 years:", sum(tapply(ok, panel$city_id, sum) == 6), "\n")
cat("Dropped for GDP per person < 200:", sum(panel$gdppc < 200, na.rm = TRUE), "\n")
cat("Missing coordinates:", sum(is.na(panel$lat[panel$year == 2020])), "\n")
print(aggregate(cbind(co2pc, gdppc, density, floorpc, temp) ~ year, panel[ok, ], median))
print(table(panel$region[panel$year == 2020 & ok]))

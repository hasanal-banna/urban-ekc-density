# Build the city panel from GHS-UCDB R2019A V1.2.
# Run from the paper folder: Rscript code/01_build_panel.R
#
# Units (from the UCDB documentation):
#   E_EC2E_<sector><yy>: fossil CO2, tonnes per year. Sectors E energy, R residential,
#     I industry, T transport, A agriculture. EDGAR v5.0; the "15" epoch holds 2012 values.
#   GDPyy_SM: GDP PPP, US dollars (2007), summed over the urban centre.
#   Pyy: population. Byy: built-up area, km2.
#   E_CPM2_Tyy: PM2.5 concentration, ug/m3 (2000, 2005, 2010, 2014).
#   E_WR_T_yy: mean temperature, E_WR_P_yy: precipitation (1990, 2000, 2014).
# All variables are measured over the fixed 2015 urban centre boundary.

raw <- "data/raw/ucdb/GHS_STAT_UCDB2015MT_GLOBE_R2019A/GHS_STAT_UCDB2015MT_GLOBE_R2019A_V1_2.csv"
u <- read.csv(raw, encoding = "UTF-8", na.strings = c("NAN", "NA", ""))
u <- u[!is.na(u$ID_HDC_G0), ]

num <- function(x) suppressWarnings(as.numeric(x))
sectors <- c("E", "R", "I", "T", "A")

# A sector missing in a city means no EDGAR source there; treat as zero unless
# every sector is missing.
co2_sum <- function(yy) {
  m <- sapply(sectors, function(s) num(u[[paste0("E_EC2E_", s, yy)]]))
  tot <- rowSums(m, na.rm = TRUE)
  tot[rowSums(!is.na(m)) == 0] <- NA
  tot
}

years <- list(
  list(year = 1990, yy = "90", clim = "90", pm = NA),
  list(year = 2000, yy = "00", clim = "00", pm = "00"),
  list(year = 2015, yy = "15", clim = "14", pm = "14")
)

panel <- do.call(rbind, lapply(years, function(y) {
  pop <- num(u[[paste0("P", y$yy)]])
  data.frame(
    city_id = u$ID_HDC_G0,
    city    = u$UC_NM_MN,
    country = u$CTR_MN_ISO,
    region  = u$GRGN_L1,
    subregion = u$GRGN_L2,
    lat = num(u$GCPNT_LAT), lon = num(u$GCPNT_LON),
    year = y$year,
    pop  = pop,
    co2  = co2_sum(y$yy),
    co2_transport   = num(u[[paste0("E_EC2E_T", y$yy)]]),
    co2_residential = num(u[[paste0("E_EC2E_R", y$yy)]]),
    co2_energy      = num(u[[paste0("E_EC2E_E", y$yy)]]),
    co2_industry    = num(u[[paste0("E_EC2E_I", y$yy)]]),
    co2_agriculture = num(u[[paste0("E_EC2E_A", y$yy)]]),
    gdp  = num(u[[paste0("GDP", y$yy, "_SM")]]),
    builtup_km2 = num(u[[paste0("B", y$yy)]]),
    temp   = num(u[[paste0("E_WR_T_", y$clim)]]),
    precip = num(u[[paste0("E_WR_P_", y$clim)]]),
    pm25 = if (is.na(y$pm)) NA_real_ else num(u[[paste0("E_CPM2_T", y$pm)]])
  )
}))

# Time-invariant variables for the IV models: density in 1975 (population over
# built-up km2 within the 2015 boundary), mean elevation (m) and travel time to the
# country capital (minutes).
tiv <- data.frame(city_id = u$ID_HDC_G0,
                  pop75 = num(u$P75), builtup75_km2 = num(u$B75),
                  elev = num(u$EL_AV_ALS), tt2cc = num(u$TT2CC))
tiv$density75 <- ifelse(tiv$builtup75_km2 > 0 & tiv$pop75 > 0,
                        tiv$pop75 / tiv$builtup75_km2, NA)
panel <- merge(panel, tiv, by = "city_id", all.x = TRUE)

panel$co2pc   <- panel$co2 / panel$pop
panel$gdppc   <- panel$gdp / panel$pop
panel$density <- panel$pop / panel$builtup_km2

# GDP per person under $200 (2007 PPP) is implausible for an urban centre and comes from
# gridded GDP failures (about 4% of city-years, mostly Sahel and Horn of Africa).
ok <- with(panel, pop >= 1000 & gdppc >= 200 & co2pc > 0 & is.finite(density))
panel$in_sample <- ok

dir.create("data/clean", recursive = TRUE, showWarnings = FALSE)
write.csv(panel, "data/clean/city_panel.csv", row.names = FALSE)

cat("Rows:", nrow(panel), " usable:", sum(ok), "\n")
cat("Cities with all 3 years usable:",
    sum(tapply(ok, panel$city_id, sum) == 3), "\n")
print(aggregate(cbind(co2pc, gdppc, density, pm25) ~ year, panel[ok, ], median,
                na.action = na.pass))

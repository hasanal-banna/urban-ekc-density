# Instrumental-variable estimates of the density effect.
# Instruments: ln density in 1975 (population per built-up km2 within the 2015
# boundary) and mean elevation. Run from the paper folder: Rscript code/08_iv.R
#
# Designs
#   A. Cross-section (2000, 2015), country FE: ln density instrumented by ln density
#      1975; elevation added for the over-identified version.
#   B. Panel, city + year FE: the time-invariant 1975 density is absorbed by the city
#      effect, so the instrument is ln density 1975 x year dummies (initial density
#      predicts later change in density).
# Controls: income and its square, temperature, ln population (city size), and
# ln travel time to the capital.

library(fixest)
options(width = 200)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

d <- subset(read.csv("data/clean/city_panel.csv"), in_sample)
o <- read.csv("data/clean/odiac_city_monthly.csv")
o <- aggregate(odiac_tC ~ city_id + year, o, sum)
d <- merge(d, o, by = c("city_id", "year"), all.x = TRUE)

d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density)
d$lpop <- log(d$pop); d$ltt <- log1p(d$tt2cc)
d$ldens75 <- log(d$density75)
d$elev_km <- d$elev / 1000
d$lco2 <- log(d$co2pc)
d$lco2_od <- ifelse(d$odiac_tC > 0, log(d$odiac_tC * 44 / 12 / d$pop), NA)
d$lco2_tr <- ifelse(d$co2_transport > 0, log(d$co2_transport / d$pop), NA)

# Drop the top and bottom 0.5% of 1975 density (centres with almost no 1975 built-up
# area inside the 2015 boundary give implausible densities).
q <- quantile(d$ldens75, c(.005, .995), na.rm = TRUE)
d <- subset(d, is.finite(ldens75) & ldens75 > q[1] & ldens75 < q[2])

ctrl <- "ly + ly2 + temp + lpop + ltt"

ivx <- function(dep, data, inst, fe) {
  fml <- as.formula(paste(dep, "~", ctrl, "|", fe, "| ldens ~", inst))
  feols(fml, data, cluster = ~country)
}
olsx <- function(dep, data, fe)
  feols(as.formula(paste(dep, "~ ldens +", ctrl, "|", fe)), data, cluster = ~country)

res <- list(); tabs <- list()
add <- function(name, m, design, outcome, method) {
  # fitstat names look like "ivwald1::ldens", "wh", "sargan".
  get <- function(key, what) {
    if (method == "OLS") return(NA)
    ft <- tryCatch(fitstat(m, as.formula(paste("~", key))), error = function(e) NULL)
    if (is.null(ft) || !length(ft)) return(NA)
    v <- tryCatch(ft[[1]][[what]], error = function(e) NULL); if (is.null(v)) NA else v
  }
  k <- grep("ldens", names(coef(m)))[1]
  res[[name]] <<- data.frame(model = name, design = design, outcome = outcome, method = method,
    b_dens = coef(m)[k], se_dens = se(m)[k], n = nobs(m),
    first_stage_F_clustered = get("ivwald1", "stat"),
    wu_hausman_p = get("wh", "p"),
    sargan_p = get("sargan", "p"), row.names = NULL)
  tabs[[name]] <<- m
}

# A. Cross-sections
for (yr in c(2000, 2015)) {
  s <- subset(d, year == yr)
  for (dep in c("lco2", "lco2_od", "lco2_tr")) {
    if (dep == "lco2_od" && yr == 2000 && all(is.na(s$lco2_od))) next
    lab <- c(lco2 = "EDGAR total", lco2_od = "ODIAC total", lco2_tr = "EDGAR transport")[dep]
    add(paste0("cs", yr, "_", dep, "_ols"), olsx(dep, s, "country"), paste("cross-section", yr), lab, "OLS")
    add(paste0("cs", yr, "_", dep, "_iv1"), ivx(dep, s, "ldens75", "country"), paste("cross-section", yr), lab, "IV: density 1975")
    add(paste0("cs", yr, "_", dep, "_iv2"), ivx(dep, s, "ldens75 + elev_km", "country"), paste("cross-section", yr), lab, "IV: density 1975 + elevation")
  }
}

# B. Panel with city and year FE, instrument = ldens75 x year
d$z00 <- d$ldens75 * (d$year == 2000); d$z15 <- d$ldens75 * (d$year == 2015)
for (dep in c("lco2", "lco2_od", "lco2_tr")) {
  lab <- c(lco2 = "EDGAR total", lco2_od = "ODIAC total", lco2_tr = "EDGAR transport")[dep]
  inst <- if (dep == "lco2_od") "z15" else "z00 + z15"
  add(paste0("panel_", dep, "_ols"), olsx(dep, d, "city_id + year"), "panel", lab, "OLS")
  add(paste0("panel_", dep, "_iv"), ivx(dep, d, inst, "city_id + year"), "panel", lab, "IV: density 1975 x year")
}

out <- do.call(rbind, res)
write.csv(out, "output/tables/iv_density.csv", row.names = FALSE)
print(out[, -1], digits = 3)

# First-stage coefficients for the main cross-section (2015, EDGAR, just-identified).
print(summary(tabs[["cs2015_lco2_iv1"]], stage = 1))
etable(tabs[grep("cs2015", names(tabs))], tex = TRUE, file = "output/tables/iv_density_2015.tex",
       replace = TRUE, fitstat = ~ n + ivwald1 + wh + sargan)

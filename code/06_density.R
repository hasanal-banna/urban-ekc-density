# Density-focused models and summary statistics for the manuscript.
# Run from the paper folder: Rscript code/06_density.R

library(fixest)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
options(width = 200)

d <- subset(read.csv("data/clean/city_panel.csv"), in_sample)
d$lco2 <- log(d$co2pc); d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density)

o <- read.csv("data/clean/odiac_city_monthly.csv")
o <- aggregate(odiac_tC ~ city_id + year, o, sum)
d <- merge(d, o, by = c("city_id", "year"), all.x = TRUE)
d$lco2_od <- ifelse(d$odiac_tC > 0, log(d$odiac_tC * 44 / 12 / d$pop), NA)

# Summary statistics by year ----------------------------------------------------
v <- c("pop", "gdppc", "co2pc", "density", "builtup_km2", "temp", "pm25")
d$co2pc_od <- exp(d$lco2_od)
v <- c(v, "co2pc_od")
ss <- do.call(rbind, lapply(split(d, d$year), function(s) do.call(rbind, lapply(v, function(x) {
  z <- s[[x]]; z <- z[is.finite(z)]
  if (!length(z)) return(NULL)
  data.frame(year = s$year[1], var = x, n = length(z), mean = mean(z), median = median(z),
             sd = sd(z), p10 = quantile(z, .1), p90 = quantile(z, .9), row.names = NULL)
}))))
write.csv(ss, "output/tables/summary_stats.csv", row.names = FALSE)
print(ss, digits = 3)
cat("Cities in sample:", length(unique(d$city_id)), " countries:", length(unique(d$country)), "\n")
print(table(d$region[!duplicated(d$city_id)]))

# Density models ----------------------------------------------------------------
d$ldens_c <- d$ldens - mean(d$ldens)
d$ly_c <- d$ly - mean(d$ly)
f <- function(dep, rhs, fe, data) feols(as.formula(paste(dep, "~", rhs, "|", fe)), data,
                                         cluster = ~country)
m <- list(
  ed_base  = f("lco2", "ly + ly2 + ldens + temp", "city_id + year", d),
  ed_int   = f("lco2", "ly_c + I(ly_c^2) + ldens_c + ldens_c:ly_c + temp", "city_id + year", d),
  ed_cy    = f("lco2", "ly + ly2 + ldens + temp", "city_id + country^year", d),
  od_base  = f("lco2_od", "ly + ly2 + ldens + temp", "city_id + year", d),
  od_int   = f("lco2_od", "ly_c + I(ly_c^2) + ldens_c + ldens_c:ly_c + temp", "city_id + year", d),
  od_cy    = f("lco2_od", "ly + ly2 + ldens + temp", "city_id + country^year", d)
)
etable(m, tex = TRUE, file = "output/tables/density_models.tex", replace = TRUE)
print(etable(m))

# Density elasticity by region (EDGAR and ODIAC, within city) ----------------------
reg <- do.call(rbind, lapply(sort(unique(d$region)), function(r) {
  s <- subset(d, region == r)
  g <- function(dep) {
    mm <- try(f(dep, "ly + ly2 + ldens + temp", "city_id + year", s), silent = TRUE)
    if (inherits(mm, "try-error")) return(c(NA, NA, NA))
    c(coef(mm)["ldens"], se(mm)["ldens"], nobs(mm))
  }
  e <- g("lco2"); od <- g("lco2_od")
  data.frame(region = r, ed_b = e[1], ed_se = e[2], ed_n = e[3],
             od_b = od[1], od_se = od[2], od_n = od[3], row.names = NULL)
}))
write.csv(reg, "output/tables/density_by_region.csv", row.names = FALSE)
print(reg, digits = 3)

# Density elasticity by income tercile (cross-section 2015, country FE) ------------
s <- subset(d, year == 2015)
s$tercile <- cut(s$ly, quantile(s$ly, c(0, 1/3, 2/3, 1)), include.lowest = TRUE,
                 labels = c("low", "middle", "high"))
ter <- do.call(rbind, lapply(levels(s$tercile), function(t) {
  q <- subset(s, tercile == t)
  a <- f("lco2", "ly + ldens + temp", "country", q)
  b <- f("lco2_od", "ly + ldens + temp", "country", q)
  data.frame(tercile = t, gdppc_median = median(q$gdppc),
             ed_b = coef(a)["ldens"], ed_se = se(a)["ldens"],
             od_b = coef(b)["ldens"], od_se = se(b)["ldens"], n = nrow(q), row.names = NULL)
}))
write.csv(ter, "output/tables/density_by_income.csv", row.names = FALSE)
print(ter, digits = 3)

# Division-bias check -------------------------------------------------------------
# Population sits in the denominator of both CO2 per person and density, so error in
# population alone would make the density coefficient negative. Regress log TOTAL CO2
# on log population and log built-up area separately. Holding population fixed, a
# positive area coefficient means sprawl raises emissions (density lowers them).
d$lpop <- log(d$pop); d$larea <- log(d$builtup_km2)
d$lco2_tot <- log(d$co2); d$lco2od_tot <- ifelse(d$odiac_tC > 0, log(d$odiac_tC * 44 / 12), NA)
dv <- list(
  ed_within = f("lco2_tot", "ly + ly2 + lpop + larea + temp", "city_id + year", d),
  od_within = f("lco2od_tot", "ly + ly2 + lpop + larea + temp", "city_id + year", d),
  ed_cs2015 = f("lco2_tot", "ly + ly2 + lpop + larea + temp", "country", subset(d, year == 2015)),
  od_cs2015 = f("lco2od_tot", "ly + ly2 + lpop + larea + temp", "country", subset(d, year == 2015))
)
etable(dv, tex = TRUE, file = "output/tables/density_division_bias.tex", replace = TRUE)
print(etable(dv, keep = c("lpop", "larea")))

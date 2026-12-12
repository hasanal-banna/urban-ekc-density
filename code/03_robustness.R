# Robustness checks for the urban EKC.
# Run from the paper folder: Rscript code/03_robustness.R
# Writes output/tables/robustness_*.csv and .tex

library(fixest)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

d <- read.csv("data/clean/city_panel.csv")
d <- subset(d, in_sample)
d$lco2  <- log(d$co2pc)
d$ly    <- log(d$gdppc)
d$ly2   <- d$ly^2
d$ldens <- log(d$density)
d$lpm   <- log(d$pm25)

# Turning point in USD with delta-method 95% CI, plus Lind-Mehlum U test:
# the slope must have opposite signs at the sample min and max of log income.
tp_info <- function(m, x = d$ly) {
  b <- coef(m); V <- vcov(m)[c("ly", "ly2"), c("ly", "ly2")]
  tp <- -b["ly"] / (2 * b["ly2"])
  g  <- c(-1 / (2 * b["ly2"]), b["ly"] / (2 * b["ly2"]^2))
  se <- sqrt(c(t(g) %*% V %*% g))
  lo <- min(x, na.rm = TRUE); hi <- max(x, na.rm = TRUE)
  slope <- function(v) { a <- c(1, 2 * v); c(est = sum(a * b[c("ly", "ly2")]),
                                             se = sqrt(c(t(a) %*% V %*% a))) }
  s_lo <- slope(lo); s_hi <- slope(hi)
  t_lo <- s_lo["est"] / s_lo["se"]; t_hi <- s_hi["est"] / s_hi["se"]
  inv_u <- t_lo > 0 & t_hi < 0
  lm_t <- if (inv_u) min(t_lo, -t_hi) else if (t_lo < 0 & t_hi > 0) min(-t_lo, t_hi) else NA
  data.frame(b1 = b["ly"], b2 = b["ly2"],
             tp_usd = exp(tp), tp_lo = exp(tp - 1.96 * se), tp_hi = exp(tp + 1.96 * se),
             tp_in_range = tp > lo & tp < hi,
             slope_min = s_lo["est"], slope_max = s_hi["est"],
             shape = ifelse(b["ly2"] < 0, "inverted U", "U / convex"),
             lind_mehlum_t = lm_t, lind_mehlum_p = ifelse(is.na(lm_t), NA, pnorm(-lm_t)),
             n = nobs(m), row.names = NULL)
}

out <- list()

# 1. Between-city comparisons (cross-section) ---------------------------------
for (yr in c(1990, 2000, 2015)) {
  s <- subset(d, year == yr)
  out[[paste0("between_", yr, "_noFE")]] <-
    tp_info(feols(lco2 ~ ly + ly2 + ldens + temp, s, cluster = ~country), s$ly)
  out[[paste0("between_", yr, "_countryFE")]] <-
    tp_info(feols(lco2 ~ ly + ly2 + ldens + temp | country, s, cluster = ~country), s$ly)
}
out[["pooled_yearFE"]] <-
  tp_info(feols(lco2 ~ ly + ly2 + ldens + temp | year, d, cluster = ~country))

# 2. Region splits (within-city, city + year FE) -------------------------------
for (r in sort(unique(d$region))) {
  s <- subset(d, region == r)
  m <- try(feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, s, cluster = ~country),
           silent = TRUE)
  if (!inherits(m, "try-error")) out[[paste0("region_", r)]] <- tp_info(m, s$ly)
}

# 3. PM2.5 (2000 and 2015 only) -----------------------------------------------
p <- subset(d, !is.na(lpm))
out[["pm25_within"]] <-
  tp_info(feols(lpm ~ ly + ly2 + ldens + temp | city_id + year, p, cluster = ~country), p$ly)
out[["pm25_between_2015"]] <-
  tp_info(feols(lpm ~ ly + ly2 + ldens + temp, subset(p, year == 2015), cluster = ~country),
          subset(p, year == 2015)$ly)
out[["pm25_between_2015_countryFE"]] <-
  tp_info(feols(lpm ~ ly + ly2 + ldens + temp | country, subset(p, year == 2015),
                cluster = ~country), subset(p, year == 2015)$ly)

# 4. Mechanical correlation checks --------------------------------------------
# 4a. How much income variation is within country-year? If gridded GDP were pure
#     population downscaling, GDP per person would barely vary inside a country.
vd <- with(d, {
  cy <- interaction(country, year)
  c(total_var = var(ly),
    within_country_year_share = var(ly - ave(ly, cy)) / var(ly),
    within_city_share = var(ly - ave(ly, city_id)) / var(ly))
})
write.csv(data.frame(stat = names(vd), value = vd), "output/tables/robustness_variance.csv",
          row.names = FALSE)

# 4b. Sector outcomes: EDGAR places residential CO2 by population, transport by roads,
#     energy and industry by point sources. A curve driven by the proxies would show up
#     mostly in residential.
for (sec in c("co2_residential", "co2_transport")) {
  s <- subset(d, d[[sec]] > 0)
  s$ly_sec <- log(s[[sec]] / s$pop)
  m <- feols(ly_sec ~ ly + ly2 + ldens + temp | city_id + year, s, cluster = ~country)
  out[[paste0("sector_", sec)]] <- tp_info(m, s$ly)
}

# 4c. Total CO2 with log population as a control, so per-person division by the
#     same population used in both proxies is not doing the work.
d$ltot <- log(d$co2); d$lpop <- log(d$pop)
out[["total_co2_popcontrol"]] <-
  tp_info(feols(ltot ~ ly + ly2 + lpop + ldens + temp | city_id + year, d, cluster = ~country))

# 4d. Drop cities in the top and bottom 1% of income growth (outliers from downscaling).
g <- with(d, ave(ly, city_id, FUN = function(v) max(v) - min(v)))
q <- quantile(g, c(.01, .99))
out[["trim_income_growth"]] <-
  tp_info(feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year,
                subset(d, g > q[1] & g < q[2]), cluster = ~country))

res <- do.call(rbind, Map(function(n, x) cbind(check = n, x), names(out), out))
write.csv(res, "output/tables/robustness_turning_points.csv", row.names = FALSE)

options(width = 200)
print(res[, c("check", "b1", "b2", "shape", "tp_usd", "tp_in_range", "slope_min",
              "slope_max", "lind_mehlum_p", "n")], digits = 3)
print(vd)

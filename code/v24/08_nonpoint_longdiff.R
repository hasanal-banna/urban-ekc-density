# Two robustness checks on the 2024 panel.
# (1) Density effect on CO2 without point sources: transport + residential + waste + agriculture
#     (drops energy and industry, which EDGAR places at facilities).
# (2) Long difference 1990-2020: change in ln CO2 per person on change in ln density.
# Run from the paper folder: Rscript code/v24/08_nonpoint_longdiff.R
suppressPackageStartupMessages(library(fixest))
od <- "output/v24/"; cl <- ~country
d <- subset(read.csv("data/clean/city_panel24.csv"), in_sample)
z <- function(v) ifelse(is.na(v), 0, v)
d$np <- z(d$co2_transport) + z(d$co2_residential) + z(d$co2_waste) + z(d$co2_agriculture)
d <- subset(d, np > 0)
d$lnp <- log(d$np / d$pop); d$lco2 <- log(d$co2pc)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density); d$lpop <- log(d$pop)
d$ldens75 <- log(d$density75)
for (y in c(2000, 2005, 2010, 2015, 2020)) d[[paste0("z", y)]] <- d$ldens75 * (d$year == y)
s20 <- subset(d, year == 2020)
row <- function(tag, out, m, iv = FALSE) {
  k <- if (iv) "fit_ldens" else "ldens"
  data.frame(check = tag, outcome = out, est = coef(m)[k], se = se(m)[k],
             F_first = if (iv) fitstat(m, "ivwald1")[[1]]$stat else NA, n = nobs(m), row.names = NULL)
}
R <- list()
for (o in c("lnp", "lco2")) {
  f <- function(rhs, data) feols(as.formula(paste(o, rhs)), data, cluster = cl)
  R[[length(R)+1]] <- row("within", o, f("~ ly + ly2 + ldens + temp | city_id + year", d))
  R[[length(R)+1]] <- row("country-year", o, f("~ ly + ly2 + ldens + temp | city_id + country^year", d))
  R[[length(R)+1]] <- row("cs2020", o, f("~ ly + ly2 + ldens + temp | country", s20))
  R[[length(R)+1]] <- row("iv_cs2020", o, f("~ ly + ly2 + temp + lpop | country | ldens ~ ldens75", s20), TRUE)
  R[[length(R)+1]] <- row("iv_panel", o, f("~ ly + ly2 + temp + lpop | city_id + year | ldens ~ z2000 + z2005 + z2010 + z2015 + z2020", d), TRUE)
}
# Long difference: 1990 to 2020, cities observed in both years.
a <- subset(d, year == 1990); b <- subset(d, year == 2020)
L <- merge(a, b, by = c("city_id", "country", "region"), suffixes = c("0", "1"))
for (v in c("lnp", "lco2", "ly", "ly2", "ldens", "temp", "lpop")) L[[paste0("D", v)]] <- L[[paste0(v, 1)]] - L[[paste0(v, 0)]]
L$ldens75 <- L$ldens750
for (o in c("Dlnp", "Dlco2")) {
  out <- sub("D", "", o)
  m1 <- feols(as.formula(paste(o, "~ Dly + Dly2 + Dldens + Dtemp | country")), L, cluster = cl)
  m0 <- feols(as.formula(paste(o, "~ Dly + Dly2 + Dldens + Dtemp")), L, cluster = cl)
  m2 <- feols(as.formula(paste(o, "~ Dly + Dly2 + Dtemp + Dlpop | country | Dldens ~ ldens75")), L, cluster = cl)
  R[[length(R)+1]] <- data.frame(check = "longdiff_noFE", outcome = out, est = coef(m0)["Dldens"], se = se(m0)["Dldens"], F_first = NA, n = nobs(m0))
  R[[length(R)+1]] <- data.frame(check = "longdiff_countryFE", outcome = out, est = coef(m1)["Dldens"], se = se(m1)["Dldens"], F_first = NA, n = nobs(m1))
  R[[length(R)+1]] <- data.frame(check = "longdiff_iv", outcome = out, est = coef(m2)["fit_Dldens"], se = se(m2)["fit_Dldens"],
                                 F_first = fitstat(m2, "ivwald1")[[1]]$stat, n = nobs(m2))
}
R <- do.call(rbind, R); rownames(R) <- NULL
sh <- with(subset(d, year == 2020), sum(np) / sum(co2))
cat("Non-point share of CO2 in 2020:", round(sh, 3), "\n")
cat("Median change in ln density 1990-2020:", round(median(L$Dldens), 3), " cities:", nrow(L), "\n")
print(R, digits = 3)
write.csv(R, paste0(od, "H_nonpoint_longdiff.csv"), row.names = FALSE)

# Which emission sectors carry the density effect? EDGAR v5.0 sectors.
# Run from the paper folder after 01_build_panel.R: Rscript code/07_sectors.R

library(fixest)
options(width = 200)
d <- subset(read.csv("data/clean/city_panel.csv"), in_sample)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density)
d$lpop <- log(d$pop); d$larea <- log(d$builtup_km2)

sectors <- c(transport = "co2_transport", residential = "co2_residential",
             industry = "co2_industry", energy = "co2_energy", agriculture = "co2_agriculture")

# Sector shares of urban fossil CO2 (sum over cities), by year.
sh <- sapply(sectors, function(s) tapply(d[[s]], d$year, sum, na.rm = TRUE))
sh <- sh / rowSums(sh)
print(round(100 * sh, 1))
write.csv(round(100 * sh, 2), "output/tables/sector_shares.csv")

# Share of cities with any emissions recorded in each sector.
print(round(100 * sapply(sectors, function(s) mean(!is.na(d[[s]]) & d[[s]] > 0)), 1))

fit <- function(s, rhs, fe, data) {
  data$y <- log(data[[s]] / if (grepl("lpop", rhs)) 1 else data$pop)
  data <- subset(data, is.finite(y))
  m <- feols(as.formula(paste("y ~", rhs, "|", fe)), data, cluster = ~country)
  m
}

rows <- list(); models <- list()
for (nm in names(sectors)) {
  s <- sectors[[nm]]
  a <- fit(s, "ly + ly2 + ldens + temp", "city_id + year", d)
  b <- fit(s, "ly + ly2 + ldens + temp", "country", subset(d, year == 2015))
  cc <- fit(s, "ly + ly2 + lpop + larea + temp", "city_id + year", d)
  e <- fit(s, "ly + ly2 + lpop + larea + temp", "country", subset(d, year == 2015))
  models[[nm]] <- a
  rows[[nm]] <- data.frame(
    sector = nm,
    dens_within = coef(a)["ldens"], dens_within_se = se(a)["ldens"], n_within = nobs(a),
    dens_cs2015 = coef(b)["ldens"], dens_cs2015_se = se(b)["ldens"], n_cs = nobs(b),
    area_within = coef(cc)["larea"], area_within_se = se(cc)["larea"],
    area_cs2015 = coef(e)["larea"], area_cs2015_se = se(e)["larea"], row.names = NULL)
}
res <- do.call(rbind, rows)
write.csv(res, "output/tables/sector_density.csv", row.names = FALSE)
etable(models, tex = TRUE, file = "output/tables/sector_density.tex", replace = TRUE)
print(res, digits = 3)

# Contribution of each sector to the total density effect: the elasticity of
# total CO2 per person to density is approximately the share-weighted sum of the
# sector elasticities (shares from 2015).
w <- sh["2015", ]
cat("Share-weighted sum of within-city sector elasticities:",
    round(sum(w * res$dens_within), 3), "\n")
cat("Contribution by sector (within city):\n")
print(round(w * res$dens_within / sum(w * res$dens_within), 3))

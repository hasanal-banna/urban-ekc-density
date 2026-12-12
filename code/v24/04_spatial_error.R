# Spatial error (SEM) and spatial Durbin error (SDEM) models, 2020 cross-section, ML.
# Same sample, controls and weights as the SLX in 02_main24.R (k = 5, symmetric, row-standardised).
# Run from the paper folder: Rscript code/v24/04_spatial_error.R  (slow: ML with 11,000 cities)
suppressPackageStartupMessages({ library(spdep); library(spatialreg) })
d <- subset(read.csv("data/clean/city_panel24.csv"), in_sample & year == 2020)
d$lco2 <- log(d$co2pc); d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density); d$lpop <- log(d$pop)
X <- c("ly", "ly2", "ldens", "temp", "lpop")
d <- d[complete.cases(d[, c("lco2", X, "lon", "lat")]), ]
lw <- nb2listw(make.sym.nb(knn2nb(knearneigh(cbind(d$lon, d$lat), k = 5, longlat = TRUE))), style = "W")
f <- as.formula(paste("lco2 ~", paste(X, collapse = " + "), "+ factor(country)"))
t0 <- Sys.time()
sem  <- errorsarlm(f, d, lw, method = "LU")
cat("SEM done", format(Sys.time() - t0), "\n")
# SDEM: spatial lags of the substantive regressors only (not the country dummies).
for (v in X) d[[paste0("W_", v)]] <- lag.listw(lw, d[[v]])
f2 <- as.formula(paste("lco2 ~", paste(c(X, paste0("W_", X)), collapse = " + "), "+ factor(country)"))
sdem <- errorsarlm(f2, d, lw, method = "LU")
cat("SDEM done", format(Sys.time() - t0), "\n")
row <- function(m, tag) {
  s <- summary(m)$Coef
  data.frame(model = tag, lambda = m$lambda, lambda_se = m$lambda.se,
             own = s["ldens", 1], own_se = s["ldens", 2],
             nbr = if ("W_ldens" %in% rownames(s)) s["W_ldens", 1] else NA,
             nbr_se = if ("W_ldens" %in% rownames(s)) s["W_ldens", 2] else NA,
             n = length(m$y), loglik = as.numeric(logLik(m)), aic = AIC(m))
}
out <- rbind(row(sem, "SEM"), row(sdem, "SDEM"))
write.csv(out, "output/v24/F_spatial_error.csv", row.names = FALSE)
print(out, digits = 3)

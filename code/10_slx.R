# SLX models with Conley (spatial HAC) standard errors.
# Run from the paper folder: Rscript code/10_slx.R
#
# Why SLX: in 09_spatial.R the robust LM tests favour spatial error dependence over
# a spatial lag of CO2, the 2SLS spatial-lag coefficient is small and insignificant,
# and in the spatial Durbin model rho is weakly identified (first-stage F 5 to 14)
# and estimated at or above 1. The SLX model y = X b + W X t + FE + e is estimated
# by least squares; t gives the spillover from neighbours' characteristics directly,
# and Conley standard errors allow errors to be correlated across nearby cities.

suppressPackageStartupMessages({ library(spdep); library(spatialreg); library(fixest); library(Matrix) })
options(width = 200)

d <- subset(read.csv("data/clean/city_panel.csv"), in_sample)
o <- read.csv("data/clean/odiac_city_monthly.csv")
o <- aggregate(odiac_tC ~ city_id + year, o, sum)
d <- merge(d, o, by = c("city_id", "year"), all.x = TRUE)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density); d$lpop <- log(d$pop)
d$lco2 <- log(d$co2pc)
d$lco2_od <- ifelse(d$odiac_tC > 0, log(d$odiac_tC * 44 / 12 / d$pop), NA)
X <- c("ly", "ly2", "ldens", "temp", "lpop")

make_W <- function(s, k) {
  nb <- make.sym.nb(knn2nb(knearneigh(cbind(s$lon, s$lat), k = k, longlat = TRUE)))
  as(as_dgRMatrix_listw(nb2listw(nb, style = "W")), "CsparseMatrix")
}
add_wx <- function(s, W) { for (v in X) s[[paste0("W_", v)]] <- as.numeric(W %*% s[[v]]); s }
rhs <- paste(c(X, paste0("W_", X)), collapse = " + ")

rows <- list(); models <- list()
grab <- function(tag, m, vc, lab) {
  v <- function(n) c(coef(m)[n], se(m, vcov = vc)[n])
  a <- v("ldens"); b <- v("W_ldens")
  data.frame(model = tag, vcov = lab,
             dens_own = a[1], dens_own_se = a[2], dens_nbr = b[1], dens_nbr_se = b[2],
             inc_own = coef(m)["ly"], inc_nbr = coef(m)["W_ly"], n = nobs(m),
             row.names = NULL)
}

# Cross-section 2015, country FE
for (dep in c("lco2", "lco2_od")) for (k in c(5, 10)) {
  s <- subset(d, year == 2015); s <- s[complete.cases(s[, c(dep, X, "lon", "lat")]), ]
  s <- add_wx(s, make_W(s, k))
  m <- feols(as.formula(paste(dep, "~", rhs, "| country")), s)
  tag <- paste0("cs2015_", dep, "_k", k)
  models[[tag]] <- m
  rows[[paste(tag, "cl")]] <- grab(tag, m, ~country, "country cluster")
  rows[[paste(tag, "c100")]] <- grab(tag, m, vcov_conley(lat = ~lat, lon = ~lon, cutoff = 100), "Conley 100 km")
  rows[[paste(tag, "c500")]] <- grab(tag, m, vcov_conley(lat = ~lat, lon = ~lon, cutoff = 500), "Conley 500 km")
}

# Panel, city + year FE (balanced), k = 5
for (dep in c("lco2", "lco2_od")) {
  yrs <- if (dep == "lco2") c(1990, 2000, 2015) else c(2000, 2015)
  b <- subset(d, year %in% yrs); b <- b[complete.cases(b[, c(dep, X, "lon", "lat")]), ]
  b <- b[b$city_id %in% names(which(table(b$city_id) == length(yrs))), ]
  b <- b[order(b$year, b$city_id), ]
  W <- make_W(b[b$year == yrs[1], ], 5)
  b <- do.call(rbind, lapply(yrs, function(y) add_wx(b[b$year == y, ], W)))
  m <- feols(as.formula(paste(dep, "~", rhs, "| city_id + year")), b)
  tag <- paste0("panel_", dep, "_k5")
  models[[tag]] <- m
  rows[[paste(tag, "cl")]] <- grab(tag, m, ~country, "country cluster")
  rows[[paste(tag, "c100")]] <- grab(tag, m, vcov_conley(lat = ~lat, lon = ~lon, cutoff = 100), "Conley 100 km")
  rows[[paste(tag, "c500")]] <- grab(tag, m, vcov_conley(lat = ~lat, lon = ~lon, cutoff = 500), "Conley 500 km")
}

# Baseline density model (no WX) with Conley SEs, to show inference survives
# spatially correlated errors.
base <- feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, d)
bl <- data.frame(vcov = c("country cluster", "Conley 100 km", "Conley 500 km"),
  b_dens = unname(coef(base)["ldens"]),
  se = c(se(base, vcov = ~country)["ldens"],
         se(base, vcov = vcov_conley(lat = ~lat, lon = ~lon, cutoff = 100))["ldens"],
         se(base, vcov = vcov_conley(lat = ~lat, lon = ~lon, cutoff = 500))["ldens"]))

out <- do.call(rbind, rows)
write.csv(out, "output/tables/slx_density.csv", row.names = FALSE)
write.csv(bl, "output/tables/baseline_conley.csv", row.names = FALSE)
models <- lapply(models, summary, cluster = ~country)
etable(models, tex = TRUE, file = "output/tables/slx.tex", replace = TRUE)
print(out, digits = 3)
print(bl, digits = 3)
print(etable(models, keep = c("ldens", "ly$", "W_ly$")))

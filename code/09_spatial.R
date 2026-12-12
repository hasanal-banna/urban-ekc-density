# Spatial dependence and spatial Durbin models.
# Run from the paper folder: Rscript code/09_spatial.R
#
# Weights: k nearest neighbours by great-circle distance between city centroids,
# symmetrised and row-standardised (k = 5 main, k = 10 robustness).
#
# 1. Cross-section 2015 (EDGAR, ODIAC): OLS with country FE, Moran's I on the
#    residuals and (robust) LM tests for lag and error dependence.
# 2. Spatial Durbin model y = rho W y + X b + W X t + FE + e, estimated by spatial
#    two-stage least squares (Kelejian and Prucha 1998): W y is instrumented with
#    W^2 X and W^3 X. Maximum likelihood (spatialreg::lagsarlm) took 11 minutes per
#    model with 150 country dummies; 2SLS handles fixed effects directly and gives
#    country-clustered standard errors.
#    Cross-section: country FE. Panel (balanced, EDGAR 1990/2000/2015 and ODIAC
#    2000/2015): city and year FE.
# 3. Direct, indirect (spillover) and total impacts (LeSage and Pace 2009):
#    S = (I - rho W)^-1 (b I + t W); direct = mean diag(S), total = (b + t)/(1 - rho).
#    Standard errors by simulation from the estimated coefficient covariance.

suppressPackageStartupMessages({ library(spdep); library(spatialreg); library(fixest); library(Matrix) })
options(width = 200)
set.seed(20261205)
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)

d <- subset(read.csv("data/clean/city_panel.csv"), in_sample)
o <- read.csv("data/clean/odiac_city_monthly.csv")
o <- aggregate(odiac_tC ~ city_id + year, o, sum)
d <- merge(d, o, by = c("city_id", "year"), all.x = TRUE)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density); d$lpop <- log(d$pop)
d$lco2 <- log(d$co2pc)
d$lco2_od <- ifelse(d$odiac_tC > 0, log(d$odiac_tC * 44 / 12 / d$pop), NA)
X <- c("ly", "ly2", "ldens", "temp", "lpop")

make_w <- function(s, k) {
  nb <- make.sym.nb(knn2nb(knearneigh(cbind(s$lon, s$lat), k = k, longlat = TRUE)))
  lw <- nb2listw(nb, style = "W")
  list(lw = lw, W = as(as_dgRMatrix_listw(lw), "CsparseMatrix"))
}

# Impacts from rho, b, t using traces of W^j (power series, 60 terms).
imp_fun <- function(rho, b, t, trp, n) {
  pw <- rho^(0:59)
  trA <- n + sum(pw[-1] * trp[1:59])      # tr (I - rho W)^-1
  trAW <- sum(pw * trp[1:60])             # tr (I - rho W)^-1 W
  direct <- (b * trA + t * trAW) / n
  total <- (b + t) / (1 - rho)
  c(direct = direct, indirect = total - direct, total = total)
}
impacts_sim <- function(m, trp, n, R = 2000) {
  cf <- coef(m); V <- vcov(m)
  rn <- "fit_Wy"
  draws <- MASS::mvrnorm(R, cf, V)
  do.call(rbind, lapply(X, function(v) {
    pt <- imp_fun(cf[rn], cf[v], cf[paste0("W_", v)], trp, n)
    sim <- t(apply(draws, 1, function(r) imp_fun(r[rn], r[v], r[paste0("W_", v)], trp, n)))
    se <- apply(sim, 2, sd)
    data.frame(var = v, direct = pt[1], direct_se = se[1], indirect = pt[2], indirect_se = se[2],
               total = pt[3], total_se = se[3], row.names = NULL)
  }))
}

# Add W-lags of y and X (and W^2 X, W^3 X instruments) year by year.
add_lags <- function(s, W, dep) {
  s[["Wy"]] <- as.numeric(W %*% s[[dep]])
  for (v in X) {
    w1 <- as.numeric(W %*% s[[v]]); w2 <- as.numeric(W %*% w1); w3 <- as.numeric(W %*% w2)
    s[[paste0("W_", v)]] <- w1; s[[paste0("W2_", v)]] <- w2; s[[paste0("W3_", v)]] <- w3
  }
  s
}
iv_rhs <- paste(c(paste0("W2_", X), paste0("W3_", X)), collapse = " + ")
sdm_fml <- function(dep, fe) as.formula(paste(dep, "~", paste(c(X, paste0("W_", X)), collapse = " + "),
                                              "|", fe, "| Wy ~", iv_rhs))
sar_fml <- function(dep, fe) as.formula(paste(dep, "~", paste(X, collapse = " + "),
                                              "|", fe, "| Wy ~", gsub("W3_[a-z0-9]+ \\+ ?", "", iv_rhs)))

tests <- list(); sdm_tab <- list(); imps <- list(); models <- list()

# ------------------------------------------------------------- 1-3. Cross-section 2015
for (dep in c("lco2", "lco2_od")) for (k in c(5, 10)) {
  s <- subset(d, year == 2015)
  s <- s[complete.cases(s[, c(dep, X, "lon", "lat")]), ]
  s <- s[ave(seq_len(nrow(s)), s$country, FUN = length) > 1, ]
  w <- make_w(s, k)
  tag <- paste0("cs2015_", dep, "_k", k)

  ols <- lm(as.formula(paste(dep, "~", paste(X, collapse = " + "), "+ factor(country)")), s)
  mi <- lm.morantest(ols, w$lw)
  lmt <- lm.RStests(ols, w$lw, test = c("RSerr", "RSlag", "adjRSerr", "adjRSlag"))

  s <- add_lags(s, w$W, dep)
  sdm <- feols(sdm_fml(dep, "country"), s, cluster = ~country)
  sar <- feols(sar_fml(dep, "country"), s, cluster = ~country)
  trp <- trW(w$W, m = 60, type = "mult")

  fs <- fitstat(sdm, ~ivwald1)[[1]]$stat
  tests[[tag]] <- data.frame(model = tag, n = nrow(s),
    moran_I = unname(mi$estimate[1]), moran_p = mi$p.value,
    RSlag_p = lmt$RSlag$p.value, RSerr_p = lmt$RSerr$p.value,
    adjRSlag_p = lmt$adjRSlag$p.value, adjRSerr_p = lmt$adjRSerr$p.value,
    rho_sar = coef(sar)["fit_Wy"], rho_sar_se = se(sar)["fit_Wy"],
    rho_sdm = coef(sdm)["fit_Wy"], rho_sdm_se = se(sdm)["fit_Wy"],
    first_stage_F = fs,
    wald_WX_p = wald(sdm, keep = "^W_", print = FALSE)$p, row.names = NULL)
  imps[[tag]] <- cbind(model = tag, impacts_sim(sdm, trp, nrow(s)))
  models[[tag]] <- sdm
  cat("done", tag, format(Sys.time()), "\n")
}

# ------------------------------------------------------------- Panel SDM, city + year FE
for (dep in c("lco2", "lco2_od")) {
  yrs <- if (dep == "lco2") c(1990, 2000, 2015) else c(2000, 2015)
  b <- subset(d, year %in% yrs)
  b <- b[complete.cases(b[, c(dep, X, "lon", "lat")]), ]
  keep <- names(which(table(b$city_id) == length(yrs)))
  b <- b[b$city_id %in% keep, ]
  b <- b[order(b$year, b$city_id), ]
  w <- make_w(b[b$year == yrs[1], ], 5)
  b <- do.call(rbind, lapply(yrs, function(y) add_lags(b[b$year == y, ], w$W, dep)))
  tag <- paste0("panel_", dep, "_k5")
  sdm <- feols(sdm_fml(dep, "city_id + year"), b, cluster = ~country)
  trp <- trW(w$W, m = 60, type = "mult")
  tests[[tag]] <- data.frame(model = tag, n = nrow(b), moran_I = NA, moran_p = NA,
    RSlag_p = NA, RSerr_p = NA, adjRSlag_p = NA, adjRSerr_p = NA,
    rho_sar = NA, rho_sar_se = NA,
    rho_sdm = coef(sdm)["fit_Wy"], rho_sdm_se = se(sdm)["fit_Wy"],
    first_stage_F = fitstat(sdm, ~ivwald1)[[1]]$stat,
    wald_WX_p = wald(sdm, keep = "^W_", print = FALSE)$p, row.names = NULL)
  imps[[tag]] <- cbind(model = tag, impacts_sim(sdm, trp, nrow(w$W)))
  models[[tag]] <- sdm
  cat("done", tag, format(Sys.time()), "\n")
}

tt <- do.call(rbind, tests); ii <- do.call(rbind, imps)
write.csv(tt, "output/tables/spatial_tests.csv", row.names = FALSE)
write.csv(ii, "output/tables/spatial_sdm_impacts.csv", row.names = FALSE)
etable(models, tex = TRUE, file = "output/tables/spatial_sdm.tex", replace = TRUE)
print(tt, digits = 3)
print(ii, digits = 3)
cat("ALL DONE\n")

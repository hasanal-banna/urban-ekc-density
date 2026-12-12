# Main analysis on the six-year GHS-UCDB 2024 panel (1990, 2000, 2005, 2010, 2015, 2020).
# Run from the paper folder: Rscript code/v24/02_main24.R
# Writes CSV and LaTeX tables to output/v24/.
#
# Sections
#   A  income-CO2 curve: within city, country-year FE, cubic, without 2020, binned income
#   B  robustness: pooled, cross-sections by year, total CO2 with population, trimmed
#      income growth, total GHG
#   C  density: baseline, interaction with income, income terciles, regions,
#      division-bias check, built volume per person
#   D  sectors (six EDGAR v8.0 sectors)
#   E  IV: density 1975 (cross-sections 2000 and 2020; panel with density 1975 x year)
#   F  SLX with Conley standard errors (cross-section 2020; panel)

suppressPackageStartupMessages({ library(fixest); library(spdep); library(spatialreg); library(Matrix) })
options(width = 200)
sys.source("code/tp_info.R", envir = environment())
od <- "output/v24/"; dir.create(od, recursive = TRUE, showWarnings = FALSE)
say <- function(...) cat("\n====", ..., format(Sys.time(), "%H:%M:%S"), "\n")

d <- subset(read.csv("data/clean/city_panel24.csv"), in_sample)
d$lco2 <- log(d$co2pc); d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ly3 <- d$ly^3
d$ldens <- log(d$density); d$lpop <- log(d$pop); d$larea <- log(d$builtup_km2)
d$lfloor <- log(d$floorpc); d$ldens75 <- log(d$density75)
d$lghg <- ifelse(d$ghgpc > 0, log(d$ghgpc), NA)
cl <- ~country
res <- list(); add <- function(tag, m, x = NULL) {
  x <- if (is.null(x)) model.matrix(m)[, "ly"] else x
  res[[tag]] <<- cbind(check = tag, tp_info(m, x))
}

# ------------------------------------------------------------------ A. Curve
say("A curve")
A <- list(
  base   = feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = cl),
  noctrl = feols(lco2 ~ ly + ly2 | city_id + year, d, cluster = cl),
  cy     = feols(lco2 ~ ly + ly2 + ldens + temp | city_id + country^year, d, cluster = cl),
  cubic  = feols(lco2 ~ ly + ly2 + ly3 + ldens + temp | city_id + year, d, cluster = cl),
  no2020 = feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, subset(d, year < 2020), cluster = cl)
)
for (n in setdiff(names(A), "cubic")) add(paste0("A_", n), A[[n]])
etable(A, tex = TRUE, file = paste0(od, "A_curve.tex"), replace = TRUE)
print(etable(A))

# Binned income: deciles of log income (pooled cut points), city + year FE.
d$ybin <- cut(d$ly, quantile(d$ly, 0:10 / 10), include.lowest = TRUE, labels = paste0("D", 1:10))
mb <- feols(lco2 ~ i(ybin, ref = "D1") + ldens + temp | city_id + year, d, cluster = cl)
bins <- data.frame(bin = paste0("D", 2:10), coef = coef(mb)[grep("ybin", names(coef(mb)))],
                   se = se(mb)[grep("ybin", names(coef(mb)))],
                   median_gdppc = tapply(d$gdppc, d$ybin, median)[-1])
write.csv(bins, paste0(od, "A_income_bins.csv"), row.names = FALSE)
print(bins, digits = 3)

# ------------------------------------------------------------------ B. Robustness
say("B robustness")
add("B_pooled_yearFE", feols(lco2 ~ ly + ly2 + ldens + temp | year, d, cluster = cl))
for (yr in c(1990, 2000, 2010, 2020)) {
  s <- subset(d, year == yr)
  add(paste0("B_cs", yr), feols(lco2 ~ ly + ly2 + ldens + temp, s, cluster = cl), s$ly)
  add(paste0("B_cs", yr, "_countryFE"), feols(lco2 ~ ly + ly2 + ldens + temp | country, s, cluster = cl), s$ly)
}
add("B_total_popctrl", feols(log(co2) ~ ly + ly2 + lpop + larea + temp | city_id + year, d, cluster = cl))
g <- with(d, ave(ly, city_id, FUN = function(v) max(v) - min(v))); q <- quantile(g, c(.01, .99))
add("B_trim_growth", feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, subset(d, g > q[1] & g < q[2]), cluster = cl))
add("B_ghg", feols(lghg ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = cl))
for (r in sort(unique(d$region))) {
  s <- subset(d, region == r)
  m <- try(feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, s, cluster = cl), silent = TRUE)
  if (!inherits(m, "try-error")) add(paste0("B_region_", r), m, s$ly)
}
vd <- with(d, c(within_city_share = var(ly - ave(ly, city_id)) / var(ly),
                within_country_year_share = var(ly - ave(ly, interaction(country, year))) / var(ly)))
print(vd)
write.csv(data.frame(stat = names(vd), value = vd), paste0(od, "B_variance.csv"), row.names = FALSE)

# ------------------------------------------------------------------ C. Density
say("C density")
d$ldens_c <- d$ldens - mean(d$ldens); d$ly_c <- d$ly - mean(d$ly)
C <- list(
  base  = A$base,
  cy    = A$cy,
  inter = feols(lco2 ~ ly_c + I(ly_c^2) + ldens_c + ldens_c:ly_c + temp | city_id + year, d, cluster = cl),
  area  = feols(log(co2) ~ ly + ly2 + lpop + larea + temp | city_id + year, d, cluster = cl),
  floor = feols(lco2 ~ ly + ly2 + lfloor + temp | city_id + year, d, cluster = cl),
  cs20  = feols(lco2 ~ ly + ly2 + ldens + temp | country, subset(d, year == 2020), cluster = cl),
  cs20_area = feols(log(co2) ~ ly + ly2 + lpop + larea + temp | country, subset(d, year == 2020), cluster = cl),
  cs20_floor = feols(lco2 ~ ly + ly2 + lfloor + temp | country, subset(d, year == 2020), cluster = cl)
)
etable(C, tex = TRUE, file = paste0(od, "C_density.tex"), replace = TRUE)
print(etable(C, keep = c("dens", "area", "lpop", "floor", "ly_c x")))

s <- subset(d, year == 2020)
s$terc <- cut(s$ly, quantile(s$ly, 0:3 / 3), include.lowest = TRUE, labels = c("low", "middle", "high"))
ter <- do.call(rbind, lapply(levels(s$terc), function(t) {
  m <- feols(lco2 ~ ly + ldens + temp | country, subset(s, terc == t), cluster = cl)
  data.frame(tercile = t, median_gdppc = median(s$gdppc[s$terc == t]),
             b = coef(m)["ldens"], se = se(m)["ldens"], n = nobs(m), row.names = NULL)
}))
write.csv(ter, paste0(od, "C_density_terciles_2020.csv"), row.names = FALSE); print(ter, digits = 3)

# Regions with fewer than 10 countries (Australia and New Zealand, Northern America,
# Oceania) are clustered by city: country clustering with 2 to 8 clusters is not valid.
reg <- do.call(rbind, lapply(sort(unique(d$region)), function(r) {
  s <- subset(d, region == r); nc <- length(unique(s$country))
  cr <- if (nc < 10) ~city_id else cl
  m <- try(feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, s, cluster = cr), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  data.frame(region = r, b = coef(m)["ldens"], se = se(m)["ldens"], n = nobs(m),
             cities = length(unique(s$city_id)), countries = nc,
             cluster = if (nc < 10) "city" else "country", row.names = NULL)
}))
write.csv(reg, paste0(od, "C_density_regions.csv"), row.names = FALSE); print(reg, digits = 3)

# ------------------------------------------------------------------ D. Sectors
say("D sectors")
secs <- c("transport", "residential", "industry", "energy", "waste", "agriculture")
sh <- sapply(secs, function(x) sum(d[[paste0("co2_", x)]][d$year == 2020], na.rm = TRUE))
sh <- sh / sum(sh)
D <- do.call(rbind, lapply(secs, function(x) {
  v <- d[[paste0("co2_", x)]]; dd <- d[!is.na(v) & v > 0, ]; dd$y <- log(dd[[paste0("co2_", x)]] / dd$pop)
  a <- feols(y ~ ly + ly2 + ldens + temp | city_id + year, dd, cluster = cl)
  b <- feols(y ~ ly + ly2 + ldens + temp | country, subset(dd, year == 2020), cluster = cl)
  data.frame(sector = x, share_2020 = sh[x], present = mean(!is.na(v) & v > 0),
             within = coef(a)["ldens"], within_se = se(a)["ldens"],
             cs2020 = coef(b)["ldens"], cs2020_se = se(b)["ldens"], row.names = NULL)
}))
cat("share-weighted within sum:", round(sum(D$share_2020 * D$within), 3), "\n")
write.csv(D, paste0(od, "D_sectors.csv"), row.names = FALSE); print(D, digits = 3)

# ------------------------------------------------------------------ E. IV
say("E IV")
e <- subset(d, is.finite(ldens75)); qq <- quantile(e$ldens75, c(.005, .995))
e <- subset(e, ldens75 > qq[1] & ldens75 < qq[2])
ivrow <- function(tag, m, ols) {
  ft <- function(k, w) tryCatch(fitstat(m, as.formula(paste("~", k)))[[1]][[w]], error = function(z) NA)
  data.frame(model = tag, ols = coef(ols)["ldens"], ols_se = se(ols)["ldens"],
             iv = coef(m)["fit_ldens"], iv_se = se(m)["fit_ldens"], n = nobs(m),
             F_first = ft("ivwald1", "stat"), wh_p = ft("wh", "p"), row.names = NULL)
}
E <- list()
for (yr in c(2000, 2020)) {
  s <- subset(e, year == yr)
  E[[paste0("cs", yr)]] <- ivrow(paste0("cs", yr),
    feols(lco2 ~ ly + ly2 + temp + lpop | country | ldens ~ ldens75, s, cluster = cl),
    feols(lco2 ~ ldens + ly + ly2 + temp + lpop | country, s, cluster = cl))
  st <- subset(s, co2_transport > 0); st$ltr <- log(st$co2_transport / st$pop)
  E[[paste0("cs", yr, "_transport")]] <- ivrow(paste0("cs", yr, "_transport"),
    feols(ltr ~ ly + ly2 + temp + lpop | country | ldens ~ ldens75, st, cluster = cl),
    feols(ltr ~ ldens + ly + ly2 + temp + lpop | country, st, cluster = cl))
}
for (yy in c(2000, 2005, 2010, 2015, 2020)) e[[paste0("z", yy)]] <- e$ldens75 * (e$year == yy)
zz <- paste0("z", c(2000, 2005, 2010, 2015, 2020), collapse = " + ")
E[["panel"]] <- ivrow("panel",
  feols(as.formula(paste("lco2 ~ ly + ly2 + temp + lpop | city_id + year | ldens ~", zz)), e, cluster = cl),
  feols(lco2 ~ ldens + ly + ly2 + temp + lpop | city_id + year, e, cluster = cl))
E <- do.call(rbind, E); write.csv(E, paste0(od, "E_iv.csv"), row.names = FALSE); print(E, digits = 3)

# ------------------------------------------------------------------ F. SLX + Conley
say("F SLX")
X <- c("ly", "ly2", "ldens", "temp", "lpop"); rhs <- paste(c(X, paste0("W_", X)), collapse = " + ")
mkW <- function(s) {
  nb <- make.sym.nb(knn2nb(knearneigh(cbind(s$lon, s$lat), k = 5, longlat = TRUE)))
  as(as_dgRMatrix_listw(nb2listw(nb, style = "W")), "CsparseMatrix")
}
addW <- function(s, W) { for (v in X) s[[paste0("W_", v)]] <- as.numeric(W %*% s[[v]]); s }
F_ <- list()
s <- subset(d, year == 2020); s <- s[complete.cases(s[, c("lco2", X, "lon", "lat")]), ]
s <- addW(s, mkW(s))
ols <- lm(as.formula(paste("lco2 ~", paste(X, collapse = " + "), "+ factor(country)")), s)
nbw <- nb2listw(make.sym.nb(knn2nb(knearneigh(cbind(s$lon, s$lat), k = 5, longlat = TRUE))))
mi <- lm.morantest(ols, nbw); lmt <- lm.RStests(ols, nbw, test = c("adjRSerr", "adjRSlag"))
cat("Moran I 2020:", round(mi$estimate[1], 3), " adjRSerr p:", signif(lmt$adjRSerr$p.value, 3),
    " adjRSlag p:", signif(lmt$adjRSlag$p.value, 3), "\n")
m <- feols(as.formula(paste("lco2 ~", rhs, "| country")), s)
cv <- list(country = ~country, c100 = vcov_conley(lat = ~lat, lon = ~lon, cutoff = 100),
           c500 = vcov_conley(lat = ~lat, lon = ~lon, cutoff = 500))
F_$cs2020 <- data.frame(model = "cs2020", own = coef(m)["ldens"], nbr = coef(m)["W_ldens"],
  t(sapply(cv, function(v) c(own_se = se(m, vcov = v)["ldens"], nbr_se = se(m, vcov = v)["W_ldens"]))) |> as.vector() |> t(),
  row.names = NULL)
b <- d[complete.cases(d[, c("lco2", X, "lon", "lat")]), ]
b <- b[b$city_id %in% names(which(table(b$city_id) == 6)), ]
b <- b[order(b$year, b$city_id), ]
W <- mkW(b[b$year == 1990, ])
b <- do.call(rbind, lapply(sort(unique(b$year)), function(y) addW(b[b$year == y, ], W)))
m2 <- feols(as.formula(paste("lco2 ~", rhs, "| city_id + year")), b)
F_$panel <- data.frame(model = "panel", own = coef(m2)["ldens"], nbr = coef(m2)["W_ldens"],
  t(sapply(cv, function(v) c(own_se = se(m2, vcov = v)["ldens"], nbr_se = se(m2, vcov = v)["W_ldens"]))) |> as.vector() |> t(),
  row.names = NULL)
F_ <- do.call(rbind, F_)
names(F_)[4:9] <- c("own_se_country", "nbr_se_country", "own_se_c100", "nbr_se_c100", "own_se_c500", "nbr_se_c500")
write.csv(F_, paste0(od, "F_slx.csv"), row.names = FALSE); print(F_, digits = 3)
write.csv(data.frame(moran_I = mi$estimate[1], moran_p = mi$p.value,
                     adjRSerr_p = lmt$adjRSerr$p.value, adjRSlag_p = lmt$adjRSlag$p.value),
          paste0(od, "F_spatial_tests_2020.csv"), row.names = FALSE)

# ------------------------------------------------------------------ Turning points
out <- do.call(rbind, res)
write.csv(out, paste0(od, "turning_points.csv"), row.names = FALSE)
say("turning points")
print(out[, c("check", "b1", "b2", "shape", "tp_usd", "tp_in_range", "slope_min", "slope_max",
              "lind_mehlum_p", "n")], digits = 3)
say("ALL DONE")

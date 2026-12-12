# Night-light check: is the ODIAC density effect produced by night lights?
# ODIAC places non-point emissions with night lights; lights per person may fall with density.
suppressPackageStartupMessages(library(fixest)); cl <- ~country; od <- "output/v24/"
n <- read.csv("data/clean/ntl24_city.csv")
o <- read.csv("data/clean/odiac24_city_monthly.csv")
o <- aggregate(odiac_tC ~ city_id + year, o, sum); o$odiac_co2 <- o$odiac_tC * 44 / 12
d <- merge(merge(subset(read.csv("data/clean/city_panel24.csv"), in_sample), o), n)
d <- subset(d, odiac_co2 > 0 & ntl_sum > 0)
d$lod <- log(d$odiac_co2 / d$pop); d$led <- log(d$co2pc); d$lntl <- log(d$ntl_sum / d$pop)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density)
cat("city-years:", nrow(d), " mean saturated share:", round(mean(d$ntl_sat), 3), "\n")
s20 <- subset(d, year == 2020)
f <- function(fml, data) feols(as.formula(fml), data, cluster = cl)
M <- list(
  ntl_within  = f("lntl ~ ly + ly2 + ldens + temp | city_id + year", d),
  ntl_cs20    = f("lntl ~ ly + ly2 + ldens + temp | country", s20),
  od_within   = f("lod ~ ly + ly2 + ldens + temp | city_id + year", d),
  od_within_c = f("lod ~ ly + ly2 + ldens + lntl + temp | city_id + year", d),
  od_cs20     = f("lod ~ ly + ly2 + ldens + temp | country", s20),
  od_cs20_c   = f("lod ~ ly + ly2 + ldens + lntl + temp | country", s20),
  ed_within   = f("led ~ ly + ly2 + ldens + temp | city_id + year", d),
  ed_within_c = f("led ~ ly + ly2 + ldens + lntl + temp | city_id + year", d),
  ed_cs20_c   = f("led ~ ly + ly2 + ldens + lntl + temp | country", s20),
  od_unsat_c  = f("lod ~ ly + ly2 + ldens + lntl + temp | country", subset(s20, ntl_sat < 0.01)))
R <- do.call(rbind, lapply(names(M), function(k) data.frame(model = k,
  dens = coef(M[[k]])["ldens"], dens_se = se(M[[k]])["ldens"],
  ntl = if ("lntl" %in% names(coef(M[[k]]))) coef(M[[k]])["lntl"] else NA,
  ntl_se = if ("lntl" %in% names(coef(M[[k]]))) se(M[[k]])["lntl"] else NA, n = nobs(M[[k]]), row.names = NULL)))
print(R, digits = 3)
write.csv(R, paste0(od, "I_ntl_check.csv"), row.names = FALSE)

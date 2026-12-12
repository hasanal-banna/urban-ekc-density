# ODIAC check on the 2024 panel (2025 boundaries), 2000, 2005, 2010, 2015, 2020.
# Run after code/v24/06_odiac24.sh: Rscript code/v24/07_odiac24.R
suppressPackageStartupMessages(library(fixest))
sys.source("code/tp_info.R", envir = environment())
od <- "output/v24/"
o <- read.csv("data/clean/odiac24_city_monthly.csv")
cnt <- aggregate(month ~ city_id + year, o, length); stopifnot(all(cnt$month == 12))
o <- aggregate(odiac_tC ~ city_id + year, o, sum); o$odiac_co2 <- o$odiac_tC * 44 / 12
d <- merge(subset(read.csv("data/clean/city_panel24.csv"), in_sample), o, by = c("city_id", "year"))
d <- subset(d, odiac_co2 > 0)
d$lco2_od <- log(d$odiac_co2 / d$pop); d$lco2_ed <- log(d$co2pc)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density); d$lpop <- log(d$pop)
d$ldens75 <- log(d$density75)
cat("City-years:", nrow(d), " cities:", length(unique(d$city_id)), "\n")
dm <- function(v) v - ave(v, d$city_id)
cr <- c(levels = cor(d$lco2_od, d$lco2_ed), within = cor(dm(d$lco2_od), dm(d$lco2_ed)))
print(round(cr, 3))
cl <- ~country; s20 <- subset(d, year == 2020)
m <- list(
  od_within = feols(lco2_od ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = cl),
  ed_within = feols(lco2_ed ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = cl),
  od_cy     = feols(lco2_od ~ ly + ly2 + ldens + temp | city_id + country^year, d, cluster = cl),
  od_cs20   = feols(lco2_od ~ ly + ly2 + ldens + temp | country, s20, cluster = cl))
xs <- list(d$ly, d$ly, d$ly, s20$ly)
tp <- do.call(rbind, Map(function(n, mm, x) cbind(check = n, tp_info(mm, x)), names(m), m, xs))
print(tp); print(etable(m))
for (y in c(2005, 2010, 2015, 2020)) d[[paste0("z", y)]] <- d$ldens75 * (d$year == y)
iv <- list(
  iv_cs20 = feols(lco2_od ~ ly + ly2 + temp + lpop | country | ldens ~ ldens75, s20, cluster = cl),
  iv_panel = feols(lco2_od ~ ly + ly2 + temp + lpop | city_id + year | ldens ~ z2005 + z2010 + z2015 + z2020, d, cluster = cl))
print(etable(iv, fitstat = ~ ivwald1 + n))
den <- data.frame(model = c(names(m), names(iv)),
  dens = c(sapply(m, function(x) coef(x)["ldens"]), sapply(iv, function(x) coef(x)["fit_ldens"])),
  se = c(sapply(m, function(x) se(x)["ldens"]), sapply(iv, function(x) se(x)["fit_ldens"])),
  firstF = c(rep(NA, 4), sapply(iv, function(x) fitstat(x, "ivwald1")[[1]]$stat)),
  n = c(sapply(m, nobs), sapply(iv, nobs)))
print(den, digits = 3)
write.csv(tp, paste0(od, "G_odiac_tp.csv"), row.names = FALSE)
write.csv(den, paste0(od, "G_odiac_density.csv"), row.names = FALSE)
write.csv(data.frame(t(cr), n = nrow(d)), paste0(od, "G_odiac_cor.csv"), row.names = FALSE)

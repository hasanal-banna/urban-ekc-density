# Urban EKC with ODIAC CO2 instead of EDGAR (2000 and 2015).
# ODIAC places emissions with power-plant locations and night lights, not
# population or GDP, so it breaks the shared-proxy link with gridded GDP.
# Run from the paper folder after 04_odiac_download.sh: Rscript code/05_odiac_ekc.R

library(fixest)
source_tp <- new.env(); sys.source("code/tp_info.R", envir = source_tp)
tp_info <- source_tp$tp_info

o <- read.csv("data/clean/odiac_city_monthly.csv")
cnt <- aggregate(month ~ city_id + year, o, length)
stopifnot(all(cnt$month == 12))
o <- aggregate(odiac_tC ~ city_id + year, o, sum)
o$odiac_co2 <- o$odiac_tC * 44 / 12

d <- read.csv("data/clean/city_panel.csv")
d <- merge(subset(d, in_sample & year %in% c(2000, 2015)), o, by = c("city_id", "year"))
d <- subset(d, odiac_co2 > 0)
d$lco2_od <- log(d$odiac_co2 / d$pop)
d$lco2_ed <- log(d$co2pc)
d$ly <- log(d$gdppc); d$ly2 <- d$ly^2; d$ldens <- log(d$density)

cat("Cities x years:", nrow(d), "\n")
cat("Correlation of log CO2 per person, ODIAC vs EDGAR:",
    round(cor(d$lco2_od, d$lco2_ed), 3), "\n")
cat("Same, within city (change 2000-2015):",
    round(cor(d$lco2_od - ave(d$lco2_od, d$city_id),
              d$lco2_ed - ave(d$lco2_ed, d$city_id)), 3), "\n")

m <- list(
  od_within  = feols(lco2_od ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = ~country),
  ed_within  = feols(lco2_ed ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = ~country),
  od_cy      = feols(lco2_od ~ ly + ly2 + ldens + temp | city_id + country^year, d, cluster = ~country),
  od_between = feols(lco2_od ~ ly + ly2 + ldens + temp, subset(d, year == 2015), cluster = ~country),
  od_between_cfe = feols(lco2_od ~ ly + ly2 + ldens + temp | country, subset(d, year == 2015),
                         cluster = ~country)
)
xs <- list(d$ly, d$ly, d$ly, subset(d, year == 2015)$ly, subset(d, year == 2015)$ly)
res <- do.call(rbind, Map(function(n, mm, x) cbind(check = n, tp_info(mm, x)), names(m), m, xs))
write.csv(res, "output/tables/odiac_turning_points.csv", row.names = FALSE)
etable(m, tex = TRUE, file = "output/tables/odiac_ekc.tex", replace = TRUE)
options(width = 200)
print(etable(m))
print(res[, c("check", "b1", "b2", "shape", "tp_usd", "tp_in_range", "slope_min",
              "slope_max", "lind_mehlum_p", "n")], digits = 3)

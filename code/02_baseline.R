# Baseline urban EKC estimates.
# Input: data/clean/city_panel.csv built by 01_build_panel.R, long format with
# columns city_id, country, region, year, co2pc, gdppc, pm25, density, temp.
# Run from the paper folder: Rscript code/02_baseline.R

library(fixest)

d <- read.csv("data/clean/city_panel.csv")
d <- subset(d, in_sample)
d$lco2 <- log(d$co2pc)
d$ly   <- log(d$gdppc)
d$ly2  <- d$ly^2
d$ly3  <- d$ly^3
d$ldens <- log(d$density)

m1 <- feols(lco2 ~ ly + ly2 | city_id + year, d, cluster = ~country)
m2 <- feols(lco2 ~ ly + ly2 + ldens + temp | city_id + year, d, cluster = ~country)
m3 <- feols(lco2 ~ ly + ly2 + ldens + temp | city_id + country^year, d, cluster = ~country)
m4 <- feols(lco2 ~ ly + ly2 + ly3 + ldens + temp | city_id + year, d, cluster = ~country)

# Turning point exp(-b1 / (2 b2)) with delta-method SE on the log scale.
turning_point <- function(m) {
  b <- coef(m); V <- vcov(m)
  tp <- -b["ly"] / (2 * b["ly2"])
  g <- c(-1 / (2 * b["ly2"]), b["ly"] / (2 * b["ly2"]^2))
  se <- sqrt(t(g) %*% V[c("ly", "ly2"), c("ly", "ly2")] %*% g)
  c(log_tp = unname(tp), se = c(se), usd = exp(unname(tp)),
    lo = exp(unname(tp) - 1.96 * c(se)), hi = exp(unname(tp) + 1.96 * c(se)))
}

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
etable(m1, m2, m3, m4, tex = TRUE, file = "output/tables/baseline.tex", replace = TRUE)
tps <- t(sapply(list(m1 = m1, m2 = m2, m3 = m3), turning_point))
write.csv(tps, "output/tables/turning_points.csv")
print(etable(m1, m2, m3, m4)); print(tps)

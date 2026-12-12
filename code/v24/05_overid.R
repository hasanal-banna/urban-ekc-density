# Over-identification tests for the panel IV (Eq. 9): five instruments (ln density 1975
# x year dummies, 1990 as base) for one endogenous regressor, so 4 over-identifying restrictions.
# Same sample as section E of 02_main24.R. Reports the Sargan test (assumes homoskedastic,
# independent errors) and a cluster-robust Hansen J computed from the 2SLS residuals with
# instruments partialled out on the exogenous regressors and fixed effects.
# Run from the paper folder: Rscript code/v24/05_overid.R
suppressPackageStartupMessages(library(fixest))
d <- subset(read.csv("data/clean/city_panel24.csv"), in_sample)
d$lco2 <- log(d$co2pc); d$ly <- log(d$gdppc); d$ly2 <- d$ly^2
d$ldens <- log(d$density); d$lpop <- log(d$pop); d$ldens75 <- log(d$density75)
e <- subset(d, is.finite(ldens75)); qq <- quantile(e$ldens75, c(.005, .995))
e <- subset(e, ldens75 > qq[1] & ldens75 < qq[2])
yrs <- c(2000, 2005, 2010, 2015, 2020)
for (yy in yrs) e[[paste0("z", yy)]] <- e$ldens75 * (e$year == yy)
zz <- paste0("z", yrs)
e <- e[complete.cases(e[, c("lco2", "ldens", "ly", "temp", "lpop", zz)]), ]
m <- feols(as.formula(paste("lco2 ~ ly + ly2 + temp + lpop | city_id + year | ldens ~",
                            paste(zz, collapse = " + "))), e, cluster = ~country)
stopifnot(nobs(m) == nrow(e))
sg <- fitstat(m, ~sargan)[[1]]
u <- resid(m)
zt <- resid(feols(as.formula(paste("c(", paste(zz, collapse = ","), ") ~ ly + ly2 + temp + lpop | city_id + year")), e))
zt <- as.matrix(as.data.frame(zt))
g_c <- rowsum(zt * u, e$country)            # country-level moment sums
gbar <- colSums(g_c)
J <- as.numeric(t(gbar) %*% solve(crossprod(g_c)) %*% gbar)
df <- length(zz) - 1
out <- data.frame(model = "panel IV", instruments = length(zz), n = nobs(m),
                  iv = coef(m)["fit_ldens"], iv_se = se(m)["fit_ldens"],
                  sargan = sg$stat, sargan_p = sg$p,
                  hansen_j = J, hansen_df = df, hansen_p = pchisq(J, df, lower.tail = FALSE),
                  row.names = NULL)
# Just-identified check: each year's instrument alone (cluster-robust), to see whether the
# estimates agree across instruments, which is what the J test asks.
just <- do.call(rbind, lapply(zz, function(z) {
  mj <- feols(as.formula(paste("lco2 ~ ly + ly2 + temp + lpop | city_id + year | ldens ~", z)), e, cluster = ~country)
  data.frame(instrument = z, iv = coef(mj)["fit_ldens"], se = se(mj)["fit_ldens"],
             F = fitstat(mj, ~ivwald1)[[1]]$stat, row.names = NULL)
}))
write.csv(out, "output/v24/E_overid.csv", row.names = FALSE)
write.csv(just, "output/v24/E_overid_byinstrument.csv", row.names = FALSE)
print(out, digits = 3); print(just, digits = 3)

# Turning point, delta-method CI and Lind-Mehlum U test. Shared by 03 and 05.
tp_info <- function(m, x) {
  b <- coef(m); V <- vcov(m)[c("ly", "ly2"), c("ly", "ly2")]
  tp <- -b["ly"] / (2 * b["ly2"])
  g  <- c(-1 / (2 * b["ly2"]), b["ly"] / (2 * b["ly2"]^2))
  se <- sqrt(c(t(g) %*% V %*% g))
  lo <- min(x, na.rm = TRUE); hi <- max(x, na.rm = TRUE)
  slope <- function(v) { a <- c(1, 2 * v); c(est = sum(a * b[c("ly", "ly2")]),
                                             se = sqrt(c(t(a) %*% V %*% a))) }
  s_lo <- slope(lo); s_hi <- slope(hi)
  t_lo <- s_lo["est"] / s_lo["se"]; t_hi <- s_hi["est"] / s_hi["se"]
  inv_u <- t_lo > 0 & t_hi < 0
  lm_t <- if (inv_u) min(t_lo, -t_hi) else if (t_lo < 0 & t_hi > 0) min(-t_lo, t_hi) else NA
  data.frame(b1 = b["ly"], b2 = b["ly2"],
             tp_usd = exp(tp), tp_lo = exp(tp - 1.96 * se), tp_hi = exp(tp + 1.96 * se),
             tp_in_range = tp > lo & tp < hi,
             slope_min = s_lo["est"], slope_max = s_hi["est"],
             shape = ifelse(b["ly2"] < 0, "inverted U", "U / convex"),
             lind_mehlum_t = lm_t, lind_mehlum_p = ifelse(is.na(lm_t), NA, pnorm(-lm_t)),
             n = nobs(m), row.names = NULL)
}


# Five figures for the 2024 panel. Run from the paper folder: Rscript code/v24/03_figures.R
suppressPackageStartupMessages({library(ggplot2); library(scales); library(sf)
  library(rnaturalearth); library(ggrepel); library(patchwork)})
d <- read.csv("data/clean/city_panel24.csv"); d <- d[d$in_sample, ]
o <- "output/v24/"; fd <- paste0(o, "figures/")
ink <- "#191919"; ink2 <- "#666666"; blue <- "#257de0"; orange <- "#f47230"
th <- theme_minimal(base_size = 10) + theme(
  text = element_text(colour = ink), axis.text = element_text(colour = ink2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
  plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(colour = ink2),
  plot.caption = element_text(colour = ink2, hjust = 0), legend.position = "bottom")
save <- function(p, n, w, h) { ggsave(paste0(fd, n, ".png"), p, width = w, height = h, dpi = 400, bg = "white")
  ggsave(paste0(fd, n, ".pdf"), p, width = w, height = h, bg = "white", device = cairo_pdf)
  if (SN) { f <- paste0(fd, n, "_600.png"); ggsave(f, p, width = w, height = h, dpi = 600, bg = "white")
    system2("sips", c("-s", "format", "tiff", "-s", "formatOptions", "lzw", shQuote(f), "--out", shQuote(sub("_600.png", ".tif", f))), stdout = FALSE)
    file.remove(f) } }
# Springer Nature version (SN=1): no titles, subtitles or captions inside figures, 
# Helvetica (R default sans on macOS), 600 dpi TIFF, written to output/v24/figures_sn/.
SN <- Sys.getenv("SN") == "1"
if (SN) { fd <- paste0(o, "figures_sn/"); dir.create(fd, showWarnings = FALSE)
  th <- th + theme(plot.title = element_blank(), plot.subtitle = element_blank(),
                   plot.caption = element_blank()) }
d20 <- d[d$year == 2020, ]

# 1. Bivariate map: density tercile x CO2 per person tercile, dot size = population
tq <- function(x) cut(x, quantile(x, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = 1:3)
d20$dt <- tq(d20$density); d20$ct <- tq(d20$co2pc); d20$bi <- paste(d20$dt, d20$ct, sep = "-")
# rows: density 1..3 (low..high), cols: CO2 1..3. Blue = dense, orange = high CO2.
pal <- c("1-1"="#e8e8e8","2-1"="#b6d5f8","3-1"="#519ced","1-2"="#f9c9a8","2-2"="#c4b4c6","3-2"="#5b8cc2",
         "1-3"="#f47230","2-3"="#b0623e","3-3"="#3a3a5c")
w <- st_transform(subset(ne_countries(scale = 110, returnclass = "sf"), continent != "Antarctica"), "+proj=robin")
pts <- st_transform(st_as_sf(d20[order(d20$pop), ], coords = c("lon","lat"), crs = 4326), "+proj=robin")
m <- ggplot() + geom_sf(data = w, fill = "#f4f4f4", colour = "white", linewidth = 0.15) +
  geom_sf(data = pts, aes(colour = bi, size = pop), alpha = 0.85, stroke = 0) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_size_area(max_size = 5, breaks = c(1e5, 1e6, 1e7), labels = c("0.1 m","1 m","10 m"), name = "Population") +
  coord_sf(datum = NA) + th + theme(panel.grid.major = element_blank(), axis.text = element_blank()) +
  labs(title = expression(bold("Density and "*CO[2]*" per person in 11,421 urban centres, 2020")),
       subtitle = expression("Each city coloured by its tercile of density (blue) and of "*CO[2]*" per person (orange)"),
       caption = expression("Source: GHS-UCDB R2024A (EDGAR v8.0 "*CO[2]*", GHSL population and built-up surface)."))
key <- expand.grid(dt = 1:3, ct = 1:3); key$bi <- paste(key$dt, key$ct, sep = "-")
k <- ggplot(key, aes(ct, dt, fill = bi)) + geom_tile(colour = "white", linewidth = 0.8) +
  scale_fill_manual(values = pal, guide = "none") + coord_equal() +
  labs(x = expression(CO[2]*" per person: low to high"), y = "Density: low to high") + theme_void(base_size = 8) +
  theme(axis.title = element_text(colour = ink2), axis.title.y = element_text(angle = 90))
save(m + inset_element(k, 0.0, 0.08, 0.17, 0.38), "fig1_bivariate_map", 10, 5.6)
cat("Fig1 cells:\n"); print(table(d20$dt, d20$ct))

# 2. Plateau curve: income decile coefficients (D1 = 0) with 95% CI
b <- read.csv(paste0(o, "A_income_bins.csv"))
d1med <- median(d$gdppc[d$gdppc <= quantile(d$gdppc, 0.1)])
b <- rbind(data.frame(bin = "D1", coef = 0, se = 0, median_gdppc = d1med), b)
p2 <- ggplot(b, aes(median_gdppc, coef)) +
  geom_ribbon(aes(ymin = coef - 1.96*se, ymax = coef + 1.96*se), fill = "#cce3fd") +
  geom_line(colour = blue, linewidth = 0.7) + geom_point(colour = blue, size = 2.2) +
  geom_text(aes(label = bin), vjust = -1.1, size = 2.8, colour = ink2) +
  scale_x_log10(labels = label_dollar(accuracy = 1), breaks = c(1000, 3000, 10000, 30000)) +
  labs(x = "Median GDP per person of the decile (PPP, log scale)",
       y = expression("Log "*CO[2]*" per person relative to D1"),
       title = expression(bold(CO[2]*" per person rises with income and does not fall (EDGAR)")),
       subtitle = "Income-decile effects within cities, city and year fixed effects, 95% confidence band",
       caption = "68,483 city-years, 1990 to 2020. Standard errors clustered by country.") + th
save(p2, "fig2_plateau_curve", 6.5, 4.3)

# 3. Forest plot of density elasticities
rg <- read.csv(paste0(o, "C_density_regions.csv")); tc <- read.csv(paste0(o, "C_density_terciles_2020.csv"))
sc <- read.csv(paste0(o, "D_sectors.csv")); iv <- read.csv(paste0(o, "E_iv.csv"))
sc <- sc[sc$sector %in% c("transport","industry","residential","energy"), ]
f <- rbind(
  data.frame(g = "Region (within city)", lab = rg$region, b = rg$b, se = rg$se),
  data.frame(g = "Income tercile (2020)", lab = paste(tools::toTitleCase(tc$tercile), "income"), b = tc$b, se = tc$se),
  data.frame(g = "Sector (within city)", lab = tools::toTitleCase(sc$sector), b = sc$within, se = sc$within_se),
  data.frame(g = "OLS vs IV", lab = rep(c("2000 OLS","2000 IV","2020 OLS","2020 IV","Panel OLS","Panel IV"), 1),
             b = c(t(iv[iv$model %in% c("cs2000","cs2020","panel"), c("ols","iv")])),
             se = c(t(iv[iv$model %in% c("cs2000","cs2020","panel"), c("ols_se","iv_se")]))))
f$g <- factor(f$g, unique(f$g)); f$lab <- factor(f$lab, rev(unique(f$lab)))
p3 <- ggplot(f, aes(b, lab)) + geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = b - 1.96*se, xmax = b + 1.96*se), height = 0, colour = blue, linewidth = 0.5) +
  geom_point(colour = blue, size = 2) + facet_grid(g ~ ., scales = "free_y", space = "free_y") +
  labs(x = expression("Elasticity of "*CO[2]*" per person with respect to density (95% CI)"), y = NULL,
       title = expression(bold("Denser cities emit less "*CO[2]*" per person in every group")),
       caption = "IV: log density in 1975 as instrument. Residential is the one sector with no density effect.") +
  th + theme(strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"), panel.grid.major.y = element_blank())
save(p3, "fig3_density_forest", 7.5, 6.5)

# 4. Trajectories of 12 cities, 1990 to 2020
want <- data.frame(city = c("Shanghai","Beijing","New Delhi","Dhaka","Lagos","Cairo","São Paulo",
  "Mexico City","Los Angeles","Paris","London","Tokyo","Seoul","Riyadh"),
  country = c("China","China","India","Bangladesh","Nigeria","Egypt","Brazil","México","United States",
  "France","United Kingdom","Japan","South Korea","Saudi Arabia"))
tr <- merge(d, want, by = c("city","country")); tr <- tr[order(tr$city, tr$year), ]
cat("Trajectory cities found:", length(unique(tr$city)), "\n")
end <- tr[tr$year == 2020, ]; end$city <- iconv(end$city, "UTF-8", "UTF-8", sub = ""); end$city[grepl("Paulo", end$city)] <- "Sao Paulo"
p4 <- ggplot() + geom_point(data = d20, aes(gdppc, co2pc), colour = "#d9d9d9", size = 0.3, alpha = 0.5) +
  geom_path(data = tr, aes(gdppc, co2pc, group = city), colour = blue, linewidth = 0.6,
            arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_point(data = tr[tr$year == 1990, ], aes(gdppc, co2pc), colour = blue, size = 1.2) +
  geom_text_repel(data = end, aes(gdppc, co2pc, label = city), size = 2.8, colour = ink,
                  min.segment.length = 0, segment.colour = ink2, segment.size = 0.2, seed = 1) +
  scale_x_log10(labels = label_dollar()) + scale_y_log10(labels = label_number(accuracy = 0.01, drop0trailing = TRUE), breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100)) +
  labs(x = "GDP per person (PPP, log scale)", y = expression(CO[2]*" per person, tonnes (log scale)"),
       title = "City paths, 1990 to 2020", subtitle = "Dot marks 1990, arrow marks 2020; grey: all cities in 2020") + th
save(p4, "fig4_trajectories", 7, 5.2)

# 5. Counterfactual: cities below their country's 75th-percentile density raised to it
cf <- d20; p75 <- tapply(cf$density, cf$country, quantile, 0.75); cf$p75 <- p75[cf$country]
cf$ratio <- pmax(cf$p75 / cf$density, 1)
el <- c(`Within-city OLS (-0.34)` = -0.34, `Panel IV (-0.54)` = iv$iv[iv$model == "panel"])
s <- do.call(rbind, lapply(names(el), function(n) {
  sv <- cf$co2 * (1 - cf$ratio^el[n]) / 1e6
  a <- aggregate(sv, list(region = cf$region), sum); a$est <- n; a$share <- a$x / aggregate(cf$co2/1e6, list(cf$region), sum)$x; a }))
s$est <- factor(s$est, names(el))
ord <- s[s$est == names(el)[1], ]; s$region <- factor(s$region, ord$region[order(ord$x)])
tot <- aggregate(x ~ est, s, sum); print(tot); print(s)
write.csv(s, paste0(o, "G_counterfactual.csv"), row.names = FALSE)
p5 <- ggplot(s, aes(x, region, fill = est)) + geom_col(position = position_dodge(0.75), width = 0.7) +
  scale_fill_manual(values = c("#9dc8f7", "#1757ac"), name = NULL) +
  scale_x_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = expression(CO[2]*" saved per year, Mt"), y = NULL,
       title = expression(bold(CO[2]*" saved if every city reached its country's 75th-percentile density")),
       subtitle = sprintf("Total: %.0f Mt (within-city elasticity) to %.0f Mt (IV), 2020 emissions",
                          tot$x[1], tot$x[2]),
       caption = "Holds income and boundaries fixed; cities already above the 75th percentile are unchanged.") +
  th + theme(panel.grid.major.y = element_blank())
save(p5, "fig5_counterfactual", 7.5, 4.5)

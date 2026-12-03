#!/usr/bin/env Rscript
# ============================================================================
# AGU 2026 poster figures
# ============================================================================
# The poster compares the two flood-type classification methods on equal
# terms: depth threshold (Davenport et al. 2020) vs rain fraction (3-class).
# The 2-class rain-fraction variant is not shown.
#
# Figure titles DESCRIBE the figure; the poster's section headings carry the
# takeaways. Every figure is exported at its placed size on the 42 x 36 in
# poster (300 dpi), so its text prints at the AGU 2025 sizes: title 24,
# axis titles / legend / facet labels 16, tick labels 14.
#
# Run from the repo root:  Rscript _documentation/poster_figures.R
# Output: figures/*.png in the AGU 2026 folder in Google Drive, next to the
# poster (see agu_dir below). The example hydrograph's 15-minute flow is
# read from data/ in the same folder.
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(patchwork)
})
source("functions.R")

# The AGU 2026 poster folder in Google Drive. Found by pattern, so no account
# name is written into this (public) repo; set AGU2026_DIR to use another folder.
agu_dir <- Sys.getenv("AGU2026_DIR")
if (agu_dir == "") {
  agu_dir <- Sys.glob(path.expand(file.path(
    "~/Library/CloudStorage/GoogleDrive-*/My Drive/Documents/School",
    "Colorado State University/Conferences/AGU 2026")))
  if (length(agu_dir) != 1)
    stop("Found ", length(agu_dir), " AGU 2026 folders in Google Drive; set AGU2026_DIR to the one to use.")
}
stopifnot(dir.exists(agu_dir))
fig_dir  <- file.path(agu_dir, "figures")
data_dir <- file.path(agu_dir, "data")
dir.create(fig_dir, showWarnings = FALSE)

# ---- Data -------------------------------------------------------------------
ffa_q  <- readRDS("_data/ffa_quantiles_pgpd.rds")
ffa_c  <- readRDS("_data/ffa_curves_pgpd.rds")
ffa_p  <- readRDS("_data/ffa_params_pgpd.rds")
meta   <- readRDS("_data/site_metadata.rds")
stations <- readRDS("_data/station_spatial.rds")
basins <- readRDS("_data/boundaries_spatial.rds")
qual   <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
peaks  <- list(depth_thresh       = readRDS("_data/pot_peaks_classified_depth_thresh.rds"),
               frac_thresh_3class = readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds"))
sens_c <- readRDS("_data/sensitivity_curves_q100.rds")   # poster_sensitivity_curves.R
MIXED_SPLIT <- attr(peaks$frac_thresh_3class, "mixed_split")      # ~0.31

METHODS <- c("depth_thresh", "frac_thresh_3class")
method_labels <- c(depth_thresh = "Depth threshold", frac_thresh_3class = "Rain fraction")
method_colors <- c("Depth threshold" = "#E66100", "Rain fraction" = "#1A8A8A")   # orange / teal: equal weight, clear of type colours
CURVES_SITE <- "09361500"   # frequency curves: Animas River at Durango (regulated)
HEAT_SITE   <- "09255000"   # sensitivity heatmaps: Slater Fork near Slater
RP_BREAKS <- c(2, 5, 10, 25, 50, 100, 200, 500)

type_labels <- c(rainfall = "Rainfall", rain_on_snow = "Mixed", snowmelt = "Snowmelt",
                 unclassified = "Unclassified", mixture = "Mixture", single_sample = "Single sample")
# Flood-type colours match the dashboard (app.R type_colors).
type_colors <- c("Rainfall" = "#b2182b", "Mixed" = "#9970ab", "Snowmelt" = "#2166ac",
                 "Unclassified" = "#bdbdbd", "Mixture" = "black", "Single sample" = "#888888")
TYPE_LEVELS <- c("Rainfall", "Mixed", "Snowmelt", "Unclassified")

# ---- Print sizing -------------------------------------------------------------
TXT <- list(title = 24, axis_title = 16, axis_text = 14, legend = 16)
pt_mm <- function(pt) pt / ggplot2::.pt
poster_text <- theme(
  plot.title   = element_text(face = "bold", size = TXT$title, hjust = 0),
  plot.title.position = "plot",
  axis.title   = element_text(size = TXT$axis_title),
  axis.text    = element_text(size = TXT$axis_text),
  legend.title = element_text(size = TXT$legend),
  legend.text  = element_text(size = TXT$legend),
  strip.text   = element_text(size = TXT$legend, face = "bold"),
  strip.background = element_blank())
theme_poster <- theme_bw(base_size = 18) + poster_text +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
rp_axis <- scale_x_log10(breaks = RP_BREAKS, name = "Annual return period (years)")

save_fig <- function(name, p, w, h) {
  ggsave(file.path(fig_dir, name), p, width = w, height = h, units = "in", dpi = 300, bg = "white")
  message(sprintf("  %-34s %5.2f x %5.2f in", name, w, h))
}

co_state  <- st_as_sf(maps::map("state", "colorado", plot = FALSE, fill = TRUE)) %>% st_transform(4326)
co_county <- st_as_sf(maps::map("county", "colorado", plot = FALSE, fill = TRUE)) %>% st_transform(4326)
co_bb <- st_bbox(co_state)
co_base <- function() list(
  geom_sf(data = co_state, fill = "white", colour = NA),
  geom_sf(data = co_county, fill = NA, colour = "grey88", linewidth = 0.2),
  geom_sf(data = co_state, fill = NA, colour = "grey20", linewidth = 0.5))
co_coord <- coord_sf(xlim = co_bb[c("xmin", "xmax")], ylim = co_bb[c("ymin", "ymax")], expand = TRUE)
map_theme <- theme_void(base_size = 18) + poster_text +
  theme(legend.position = "right", strip.text = element_text(size = TXT$legend, face = "bold"),
        axis.text = element_blank(), axis.ticks = element_blank())

# ---- Shared tables --------------------------------------------------------------
# Peaks above each site's single-sample fitting threshold u (~1 per qualifying
# year), with an empirical annual return period from their rank.
above_u <- map_dfr(METHODS, function(m) {
  u <- ffa_p %>% filter(method == m, curve_type == "single_sample") %>% select(site_no, u, n_years)
  peaks[[m]] %>% filter(fit_eligible) %>%
    semi_join(qual, by = c("site_no", "water_year")) %>%
    inner_join(u, by = "site_no") %>% filter(peak_flow > u) %>%
    group_by(site_no) %>% arrange(desc(peak_flow), .by_group = TRUE) %>%
    mutate(rank = row_number(), ri = 1 / (1 - exp(-1 / ((n_years + 1) / rank)))) %>% ungroup() %>%
    mutate(method = m)
}) %>%
  mutate(method_label = factor(method_labels[method], levels = method_labels),
         type = factor(type_labels[flood_type_raw], levels = TYPE_LEVELS))

ratios <- ffa_q %>%
  filter(method %in% METHODS, curve_type %in% c("mixture", "single_sample")) %>%
  select(site_no, method, return_period, curve_type, discharge_cfs) %>%
  pivot_wider(names_from = curve_type, values_from = discharge_cfs) %>%
  filter(is.finite(mixture), is.finite(single_sample)) %>%
  mutate(ratio = mixture / single_sample,
         method_label = factor(method_labels[method], levels = method_labels))
n_mix <- ratios %>% distinct(method_label, site_no) %>% count(method_label)
method_n <- setNames(sprintf("%s (n = %d)", n_mix$method_label, n_mix$n), n_mix$method_label)

message("Writing figures to ", fig_dir)

# ============================================================================
# B  Study area
# ============================================================================
st <- stations %>% select(site_no) %>% left_join(meta %>% select(site_no, elev_mean_m), by = "site_no") %>%
  # same bands as the 100-year ratio by elevation figure
  mutate(band = cut(elev_mean_m, c(-Inf, 2500, 3000, Inf), labels = c("< 2,500 m", "2,500–3,000 m", "> 3,000 m"), right = FALSE))
p <- ggplot() + co_base() +
  geom_sf(data = st %>% arrange(elev_mean_m), aes(fill = band), shape = 21, size = 3.6, colour = "grey15", stroke = 0.4) +
  scale_fill_manual(values = c("#a1d99b", "#41ab5d", "#00441b"), name = "Mean basin\nelevation",
                    guide = guide_legend(override.aes = list(size = 6))) +
  co_coord + labs(title = "Study area",
                  subtitle = sprintf("USGS streamgages (n = %d) by mean basin elevation", nrow(st))) +
  map_theme + theme(plot.subtitle = element_text(size = TXT$axis_title + 1))
save_fig("station_map.png", p, 10, 6.3)

# ============================================================================
# C  The two classification rules, in rainfall-snowmelt space
# ============================================================================
# As in the preliminary proposal (Fig. 1.2): the depth threshold rules in
# rainfall-snowmelt space, and the rain-fraction rule as a histogram of alpha.
# No legends: the rule text beside each panel on the poster is coloured by type.
C_W <- 10; C_H <- 6.3
# All candidate peaks (fit-eligible, qualifying years), as in the seasonality panel.
cand_peaks <- function(m) peaks[[m]] %>% filter(fit_eligible) %>% semi_join(qual, by = c("site_no", "water_year")) %>%
  mutate(type = factor(type_labels[flood_type_raw], levels = TYPE_LEVELS))
dep <- cand_peaks("depth_thresh") %>% filter(is.finite(total_rain_mm), is.finite(total_melt_mm))
LIM <- c(0, 400)
ps  <- scales::pseudo_log_trans(sigma = 1, base = 10)
brk <- c(0, 1, 5, 10, 50, 100, 400)
p <- ggplot(dep %>% arrange(type != "Unclassified"), aes(total_rain_mm, total_melt_mm)) +
  geom_point(aes(colour = type), size = 0.8, alpha = 0.4, stroke = 0) +
  geom_vline(xintercept = c(5, 10), linetype = "dashed", colour = "grey20") +
  geom_hline(yintercept = c(5, 10), linetype = "dashed", colour = "grey20") +
  scale_x_continuous(trans = ps, breaks = brk, limits = LIM, expand = c(0, 0), name = "8-day rainfall (mm)") +
  scale_y_continuous(trans = ps, breaks = brk, limits = LIM, expand = c(0, 0), name = "8-day snowmelt (mm)") +
  scale_colour_manual(values = type_colors[TYPE_LEVELS], limits = TYPE_LEVELS, name = NULL,
                      guide = guide_legend(override.aes = list(shape = 15, size = 7, alpha = 1))) +
  labs(subtitle = "Depth threshold: antecedent rainfall\nand snowmelt for all candidate peaks") +
  theme_poster
p_dep <- p

rf <- cand_peaks("frac_thresh_3class") %>% filter(is.finite(rain_frac))
p <- ggplot(rf, aes(rain_frac, fill = type)) +
  geom_histogram(binwidth = 0.01, boundary = 0, closed = "left") +
  geom_vline(xintercept = c(MIXED_SPLIT, 0.99), linetype = "dashed", colour = "grey20") +
  scale_fill_manual(values = type_colors[TYPE_LEVELS], guide = "none") +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "0.25", "0.5", "0.75", "1"), expand = c(0, 0),
                     name = expression("Rain fraction " * alpha)) +
  scale_y_sqrt(name = "Peaks (square-root scale)", labels = scales::label_comma(), limits = c(0, 30000), expand = c(0, 0)) +
  labs(subtitle = "Rain fraction: distribution across\nall candidate peaks",
       caption = expression(alpha * " = rain / (rain + melt) over 5 + ln(" * italic(A) * ") days")) +
  theme_poster
p_rf <- p
# One shared title; each subtitle names the method and what is plotted.
p <- (p_dep | p_rf) / guide_area() + plot_layout(guides = "collect", heights = c(1, 0.07)) +
  plot_annotation(title = "How each method classifies candidate peaks",
                  theme = theme(plot.title = element_text(face = "bold", size = TXT$title))) &
  theme(legend.position = "bottom", legend.text = element_text(size = TXT$legend + 2),
        plot.subtitle = element_text(size = TXT$axis_title + 1),
        plot.caption = element_text(size = 14, hjust = 1, colour = "grey25"), plot.caption.position = "plot",
        legend.key.spacing.x = unit(0.6, "cm"), legend.margin = margin(0, 0, 0, 0), panel.grid = element_blank())
save_fig("classification_spaces.png", p, C_W, C_H)

# Agreement between the methods: the same candidate peaks labeled by each. One bar per
# depth threshold class, filled by what rain fraction calls those peaks (each bar sums
# to 100%): a single-colour bar means the methods agree.
ag <- inner_join(cand_peaks("depth_thresh") %>% select(site_no, peak_id, dt = type),
                 cand_peaks("frac_thresh_3class") %>% select(site_no, peak_id, rf = type),
                 by = c("site_no", "peak_id")) %>%
  mutate(dt = factor(dt, levels = rev(TYPE_LEVELS)), rf = factor(rf, levels = TYPE_LEVELS[1:3])) %>%
  count(dt, rf) %>% group_by(dt) %>% mutate(share = n / sum(n)) %>% ungroup()
p <- ggplot(ag, aes(share, dt, fill = rf)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(share >= 0.12, scales::percent(share, 1), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE), colour = "white", size = pt_mm(16)) +
  scale_fill_manual(values = type_colors, name = NULL) +
  scale_x_continuous(labels = scales::percent_format(1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  scale_y_discrete(labels = c(Rainfall = "Rainfall", "Mixed" = "Mixed", Snowmelt = "Snowmelt",
                              Unclassified = "Unclassified")) +
  labs(x = "Share labeled by rain fraction", y = "Depth threshold class", title = "Agreement between methods",
       subtitle = "Peaks in each depth threshold class") +
  theme_poster +
  theme(panel.grid = element_blank(), panel.border = element_blank(), axis.ticks.y = element_blank(),
        plot.subtitle = element_text(size = TXT$axis_title + 1),
        legend.location = "plot", legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(0.2, "in"),
        legend.key.spacing.x = unit(0.12, "in"), legend.text = element_text(margin = margin(l = 3)),
        plot.margin = margin(5, 22, 5, 5))   # right margin keeps the "100%" tick label inside
save_fig("method_agreement.png", p, 5, 4.4)

# Seasonality of each flood type, as in the first draft: all candidate peaks
# (fit-eligible, qualifying years), rain fraction classes.
S_W <- 5; S_H <- 4.4   # same size as method_agreement
season <- peaks$frac_thresh_3class %>% filter(fit_eligible) %>%
  semi_join(qual, by = c("site_no", "water_year")) %>%
  filter(flood_type_raw %in% c("rainfall", "snowmelt", "rain_on_snow")) %>%
  mutate(month = factor(month.abb[as.integer(format(peak_date, "%m"))], levels = month.abb),
         type = factor(type_labels[flood_type_raw], levels = c("Rainfall", "Mixed", "Snowmelt"))) %>%
  count(type, month, .drop = FALSE) %>%
  mutate(share = n / sum(n))   # share of all peaks, so the stacks add up
p <- ggplot(season, aes(month, share, fill = type)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = type_colors, name = NULL) +
  scale_x_discrete(labels = substr(month.abb, 1, 1)) +   # single letters fit 5 in
  # headroom above the tallest bar (May) for the legend in the top-left corner
  scale_y_continuous(labels = scales::percent_format(1), breaks = seq(0, 0.20, 0.05),
                     limits = c(0, 0.215), expand = c(0, 0)) +
  labs(x = NULL, y = "Share of peaks", title = "Peak types by month", subtitle = "All candidate peaks, rain fraction classes") +
  theme_poster +
  theme(plot.subtitle = element_text(size = TXT$axis_title + 1), panel.grid = element_blank(),
        legend.position = "inside", legend.position.inside = c(0.005, 0.99), legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA), legend.key.size = unit(0.24, "in"), legend.margin = margin(2, 2, 2, 2))
save_fig("season_by_type.png", p, S_W, S_H)

# ============================================================================
# D  Showcase site: flood frequency curves under each method
# ============================================================================
D_W <- 10; D_H <- 6.3
site_panel <- function(m, ylim) {
  pool <- peaks[[m]] %>% filter(site_no == CURVES_SITE, fit_eligible) %>%
    semi_join(qual, by = c("site_no", "water_year"))
  prm <- ffa_p %>% filter(site_no == CURVES_SITE, method == m)
  pts <- prm %>% filter(curve_type != "single_sample") %>%
    pmap_dfr(function(curve_type, u, n_years, ...)
      empirical_annual_rp(pool$peak_flow[pool$flood_type_raw == curve_type], u, n_years) %>%
        mutate(lab = type_labels[curve_type]))
  ss <- prm %>% filter(curve_type == "single_sample")
  ss_pts <- empirical_annual_rp(pool$peak_flow, ss$u, ss$n_years)
  cv <- ffa_c %>% filter(site_no == CURVES_SITE, method == m, is.finite(discharge_cfs)) %>%
    mutate(lab = type_labels[curve_type])
  brks <- c("Rainfall", "Mixed", "Snowmelt", "Mixture", "Single sample")
  ggplot() +
    geom_vline(xintercept = 100, linetype = "dotted", colour = "grey40") +
    geom_point(data = ss_pts, aes(ri, peak_flow, shape = "All peaks above u"), colour = "grey45", size = 2.6, stroke = 0.7) +
    geom_point(data = pts, aes(ri, peak_flow, colour = lab), size = 1.8, alpha = 0.75) +
    geom_line(data = cv, aes(ri, discharge_cfs, colour = lab, linetype = lab), linewidth = 1.1) +
    scale_colour_manual(values = type_colors[brks], breaks = brks, limits = brks, name = NULL) +
    scale_linetype_manual(values = c(Rainfall = "dashed", Mixed = "dashed", Snowmelt = "dashed",
                                     Mixture = "solid", `Single sample` = "solid"), breaks = brks, limits = brks, name = NULL) +
    scale_shape_manual(values = c("All peaks above u" = 1), name = NULL) +
    scale_x_log10(breaks = RP_BREAKS, limits = c(1.05, 500), name = "Annual return period (years)") +
    scale_y_log10(labels = scales::label_comma(), limits = ylim, name = "Peak discharge (cfs)") +
    labs(subtitle = method_labels[[m]]) +
    theme_poster + theme(plot.subtitle = element_text(size = TXT$legend, face = "bold", hjust = 0.5),
                         legend.key.width = unit(1.2, "cm"))
}
# One panel: the figure illustrates how the mixture is built (rain fraction classes).
rng <- ffa_c %>% filter(site_no == CURVES_SITE, method == "frac_thresh_3class", is.finite(discharge_cfs)) %>%
  pull(discharge_cfs) %>% range()
p <- site_panel("frac_thresh_3class", rng) +
  labs(title = "Flood frequency curves", subtitle = sprintf("Rain fraction, USGS %s", CURVES_SITE)) +
  theme(plot.subtitle = element_text(size = TXT$axis_title + 1, face = "plain", hjust = 0),
        legend.position = "right", legend.key.width = unit(1.4, "cm"), legend.spacing.y = unit(0.1, "cm"),
        panel.grid = element_blank())
save_fig(sprintf("curves_%s_rain_fraction.png", CURVES_SITE), p, D_W, D_H)

# ============================================================================
# E  Classification of peaks above the threshold, by rarity
# ============================================================================
bins <- c(1, 2, 5, 10, 25, Inf)
bin_lab <- c("1–2", "2–5", "5–10", "10–25", "> 25")
rar <- above_u %>%
  mutate(bin = cut(ri, bins, bin_lab, right = FALSE)) %>%
  count(method_label, bin, type, .drop = FALSE) %>%
  group_by(method_label, bin) %>% mutate(share = n / sum(n), N = sum(n)) %>% ungroup()
ntext <- rar %>% distinct(method_label, bin, N)
p <- ggplot(rar, aes(bin, share, fill = type)) +
  geom_col(width = 0.78) +
  geom_text(aes(label = ifelse(share >= 0.06, scales::percent(share, 1), "")),
            position = position_stack(vjust = 0.5), colour = "white", size = pt_mm(14)) +
  geom_text(data = ntext, aes(bin, 1.0, label = scales::comma(N)), inherit.aes = FALSE,
            vjust = -0.5, size = pt_mm(14), colour = "grey30") +
  facet_wrap(~ method_label) +
  scale_fill_manual(values = type_colors[TYPE_LEVELS], name = NULL) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.11))) +
  labs(x = "Empirical annual return period of the peak (years)", y = "Share of peaks",
       title = "Flood type by rarity", subtitle = "Peaks above the fitting threshold") +
  # No legend: the colours match the classification box above, and the type names in
  # this box's text are coloured to match.
  theme_poster + theme(panel.grid.major.x = element_blank(), legend.position = "none",
                       plot.subtitle = element_text(size = TXT$axis_title + 1),
                       legend.margin = margin(0, 0, 0, 0), legend.key.spacing.x = unit(0.5, "cm"),
                       panel.spacing = unit(0.8, "cm"))
save_fig("type_by_rarity.png", p, 13.0, 5.0)

# Mix of flood types at each gage: one column per gage, all candidate peaks (fit-eligible,
# qualifying years), rain fraction classes; sorted by snowmelt share, then rainfall share.
tgc <- peaks$frac_thresh_3class %>% filter(fit_eligible) %>%
  semi_join(qual, by = c("site_no", "water_year")) %>%
  semi_join(ratios %>% filter(method == "frac_thresh_3class"), by = "site_no") %>%
  mutate(type = factor(type_labels[flood_type_raw], levels = c("Rainfall", "Mixed", "Snowmelt"))) %>%
  count(site_no, type, .drop = FALSE) %>%
  group_by(site_no) %>% mutate(share = n / sum(n)) %>% ungroup()
tgc_ord <- tgc %>% select(site_no, type, share) %>% pivot_wider(names_from = type, values_from = share) %>%
  arrange(Snowmelt, desc(Rainfall))
tgc <- tgc %>% mutate(site_no = factor(site_no, levels = tgc_ord$site_no))
p <- ggplot(tgc, aes(site_no, share, fill = type)) +
  geom_col(width = 1) +
  scale_fill_manual(values = type_colors, name = NULL) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = sprintf("One column per gage (n = %d)", nrow(tgc_ord)), y = "Share of peaks", title = "Peak types by gage",
       subtitle = "All candidate peaks, rain fraction classes") +
  theme_poster +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        plot.subtitle = element_text(size = TXT$axis_title + 1),
        # legend on the subtitle line, above the right end of the panel
        legend.position = "inside", legend.position.inside = c(1, 1.02), legend.justification = c(1, 0),
        legend.direction = "horizontal", legend.background = element_blank(),
        legend.key.size = unit(0.24, "in"), legend.margin = margin(0, 0, 2, 0))
save_fig("type_by_gage.png", p, 9.25, 6.3)

# Numbers for the poster text
message("    unclassified above u (depth): ",
        scales::percent(mean(above_u$type[above_u$method == "depth_thresh"] == "Unclassified"), 1),
        "; record peak unclassified at ",
        sum(above_u$method == "depth_thresh" & above_u$rank == 1 & above_u$type == "Unclassified"), " sites")
xt <- above_u %>% filter(method == "depth_thresh", type == "Unclassified") %>%
  select(site_no, peak_id) %>% inner_join(above_u %>% filter(method == "frac_thresh_3class") %>% select(site_no, peak_id, type), by = c("site_no", "peak_id"))
message("    depth-unclassified peaks above u, rain-fraction labels: ", paste(capture.output(print(round(prop.table(table(xt$type)), 2))), collapse = " | "))
ntypes <- ffa_p %>% filter(method %in% METHODS, !curve_type %in% c("single_sample")) %>% count(method, site_no)
message("    sites by number of fitted types: ", paste(capture.output(print(table(ntypes$method, ntypes$n))), collapse = " | "))
cand <- peaks$depth_thresh %>% semi_join(qual, by = c("site_no", "water_year"))
message("    unclassified, all candidate peaks (depth): ", scales::percent(mean(cand$flood_type_raw == "unclassified"), 1))

# ============================================================================
# F  Mixture vs single sample, by method
# ============================================================================
rs <- ratios %>% group_by(method_label, return_period) %>%
  summarise(median = median(ratio), q25 = quantile(ratio, .25), q75 = quantile(ratio, .75), .groups = "drop")
p <- ggplot(rs, aes(return_period, median, colour = method_label, fill = method_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.3) + geom_point(size = 3) +
  rp_axis +
  scale_colour_manual(values = method_colors, labels = method_n, name = NULL, aesthetics = c("colour", "fill")) +
  labs(y = "Mixture / single sample",
       title = "Mixture vs single sample ratio by return period",
       subtitle = "Median and interquartile range across gages") +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
  theme_poster + theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
                       legend.justification = c(0, 1), legend.background = element_blank(),
                       panel.grid = element_blank(), plot.subtitle = element_text(size = TXT$axis_title + 1))
save_fig("ratio_by_rp.png", p, 9, 6.3)
p_rp <- p

# Share of gages where the mixture raises the 100-year flood by at least x%
# (exceedance curve of the per-gage ratio), one curve per method.
F_SC_W <- 9.4; F_SC_H <- 5.4
r100 <- ratios %>% filter(return_period == 100) %>% mutate(pct = 100 * (ratio - 1))
grid_x <- seq(-30, 100, 0.5)
exc <- r100 %>% group_by(method_label) %>%
  reframe(x = grid_x, share = sapply(grid_x, function(g) mean(pct >= g)))
marks <- exc %>% filter(x %in% c(0, 25)) %>%
  mutate(lab = scales::percent(share, 1),
         up = (method_label == "Rain fraction") == (x == 0),          # label above the higher curve
         hj = ifelse(up, -0.25, 1.25), vj = ifelse(up, -0.4, 1.4))
print(marks)
p <- ggplot(exc, aes(x, share, colour = method_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_step(linewidth = 1.4, direction = "vh") +
  geom_point(data = marks, size = 3.4) +
  geom_text(data = marks, aes(label = lab, hjust = hj, vjust = vj), size = pt_mm(16), fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = method_colors, labels = method_n, name = NULL) +
  scale_x_continuous(breaks = c(-25, 0, 25, 50, 75, 100), labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%"),
                     name = "Mixture vs single-sample 100-year discharge") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     name = "Share of gages at or above") +
  labs(title = "Change in the 100-year flood, mixture vs single sample") +
  theme_poster + theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
                       legend.justification = c(1, 1), legend.background = element_blank())
save_fig("q100_exceedance.png", p, F_SC_W, F_SC_H)

# 100-year mixture vs single sample, one point per gage, one pane per method (stacked).
# Method names sit inside each pane's empty upper-left corner (no strips), so the panes stay large.
mvs <- ratios %>% filter(return_period == 100)
mvs_lim <- range(c(mvs$mixture, mvs$single_sample))
mvs_lab <- n_mix %>% mutate(label = sprintf("%s\n(n = %d)", sub(" ", "\n", method_label), n))
cfs_short <- scales::label_number(scale_cut = scales::cut_short_scale())   # 100, 1K, 10K, 100K
p <- ggplot(mvs, aes(single_sample, mixture, colour = method_label)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.2, alpha = 0.7, stroke = 0) +
  geom_text(data = mvs_lab, aes(x = mvs_lim[1], y = mvs_lim[2], label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1, lineheight = 0.9, size = pt_mm(16), fontface = "bold", colour = "grey15") +
  facet_wrap(~ method_label, ncol = 1) +
  scale_colour_manual(values = method_colors, guide = "none") +
  scale_x_log10(labels = cfs_short, limits = mvs_lim) +
  scale_y_log10(labels = cfs_short, limits = mvs_lim) +
  coord_equal() +   # square panes
  labs(x = "Single sample (cfs)", y = "Mixture (cfs)", title = "Mixture vs\nsingle sample",
       subtitle = "100-year flood, one point\nper gage; dashed: 1:1") +
  theme_poster +
  theme(plot.subtitle = element_text(size = TXT$axis_title + 1), strip.text = element_blank(),
        panel.spacing = unit(0.25, "in"), panel.grid = element_blank())
save_fig("mixture_vs_single_q100.png", p, 3.6, 6.3)   # width fitted to square panes
p_mvs <- p

# 100-year mixture flood under each classification method, gages with a mixture under both.
mm <- ffa_q %>% filter(method %in% METHODS, curve_type == "mixture", return_period == 100, is.finite(discharge_cfs)) %>%
  select(site_no, method, discharge_cfs) %>% pivot_wider(names_from = method, values_from = discharge_cfs) %>% drop_na()
mm_r <- mm$frac_thresh_3class / mm$depth_thresh
message(sprintf("    method vs method Q100: %d gages; rain fraction / depth threshold median %.2f; differ by > 10%% at %.0f%%",
                nrow(mm), median(mm_r), 100 * mean(abs(log(mm_r)) > log(1.1))))
stopifnot(min(mm[-1]) >= 100, max(mm[-1]) <= 1e5)
p <- ggplot(mm, aes(depth_thresh, frac_thresh_3class)) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.6, alpha = 0.7, stroke = 0, colour = "grey20") +
  scale_x_log10(labels = cfs_short, limits = c(100, 1e5), breaks = 10^(2:5), expand = expansion(0)) +
  scale_y_log10(labels = cfs_short, limits = c(100, 1e5), breaks = 10^(2:5), expand = expansion(0)) +
  coord_equal() +
  labs(x = "Depth threshold (cfs)", y = "Rain fraction (cfs)", title = "Mixture by method",
       subtitle = sprintf("100-year flood, one point per gage\n(n = %d); dashed: 1:1", nrow(mm))) +
  theme_poster + theme(panel.grid = element_blank(), plot.subtitle = element_text(size = TXT$axis_title + 1),
                       plot.margin = margin(6, 22, 6, 6))
save_fig("q100_method_vs_method.png", p, 5.1, 6.3)   # width fitted to the square pane

# ============================================================================
# G  Which flood type controls the tail; elevation
# ============================================================================
dominant <- ffa_q %>%
  filter(method %in% METHODS, !curve_type %in% c("mixture", "single_sample"), is.finite(discharge_cfs)) %>%
  semi_join(ratios %>% distinct(site_no, method), by = c("site_no", "method")) %>%   # gages with a mixture
  group_by(site_no, method, return_period) %>% slice_max(discharge_cfs, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(type = factor(type_labels[curve_type], levels = TYPE_LEVELS[1:3]),
         method_label = factor(method_labels[method], levels = method_labels),
         method_n = factor(method_n[as.character(method_label)], levels = method_n))
# Rain fraction only: bars by return period, and a companion map for the 100-year
# flood. No legends (type names in the box text are coloured to match).
dom_rf <- dominant %>% filter(method == "frac_thresh_3class")
n_rf <- n_distinct(dom_rf$site_no)
g_theme <- theme(legend.position = "none", plot.subtitle = element_text(size = TXT$axis_title + 1))
p <- dom_rf %>% count(return_period, type) %>%
  group_by(return_period) %>% mutate(share = n / sum(n)) %>% ungroup() %>%
  ggplot(aes(factor(return_period), share, fill = type)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = type_colors) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = "Annual return period (years)", y = "Share of gages",
       title = "Controlling type",
       subtitle = sprintf("By return period, rain fraction (n = %d)", n_rf)) +
  theme_poster + theme(panel.grid.major.x = element_blank()) + g_theme
save_fig("dominant_type_by_rp.png", p, 5, 4.4)

dom_map <- stations %>% select(site_no) %>%
  inner_join(dom_rf %>% filter(return_period == 100) %>% select(site_no, type), by = "site_no")
stopifnot(nrow(dom_map) == n_rf)
message("    100-yr controlling type (map): ", paste(names(table(dom_map$type)), table(dom_map$type), collapse = ", "))
set.seed(1)   # random draw order, so no type systematically covers another
p <- ggplot() + co_base() +
  geom_sf(data = dom_map %>% slice_sample(prop = 1), aes(colour = type), shape = 16, size = 3.6) +
  scale_colour_manual(values = type_colors) +
  co_coord + labs(title = "Controlling type",
                  subtitle = sprintf("100-year flood, rain fraction (n = %d)", n_rf)) +
  map_theme + g_theme
save_fig("dominant_type_map_q100.png", p, 5, 4.4)

# Rain fraction only: 100-year mixture vs single sample, points coloured by the controlling type
# (the type with the largest 100-year quantile, as in the map).
rfsc <- ratios %>% filter(method == "frac_thresh_3class", return_period == 100) %>%
  inner_join(dom_rf %>% filter(return_period == 100) %>% select(site_no, type), by = "site_no")
stopifnot(nrow(rfsc) == n_rf)
set.seed(1)
p <- ggplot(rfsc %>% slice_sample(prop = 1), aes(single_sample, mixture, colour = type)) +   # random draw order
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.6, alpha = 0.85, stroke = 0) +
  scale_colour_manual(values = type_colors, breaks = TYPE_LEVELS[1:3], name = NULL,
                      guide = guide_legend(override.aes = list(size = 5, alpha = 1))) +
  scale_x_log10(labels = cfs_short, limits = range(c(rfsc$mixture, rfsc$single_sample))) +
  scale_y_log10(labels = cfs_short, limits = range(c(rfsc$mixture, rfsc$single_sample))) +
  coord_equal() +
  labs(x = "Single sample (cfs)", y = "Mixture (cfs)", title = "100-year flood",
       subtitle = sprintf("Rain fraction (n = %d)", n_rf)) +
  theme_poster +
  theme(plot.subtitle = element_text(size = TXT$axis_title + 1),
        panel.grid = element_blank(), legend.position = "right", legend.key = element_blank(),
        legend.key.size = unit(0.22, "in"), legend.text = element_text(size = 14))
save_fig("mixture_vs_single_q100_rain_fraction.png", p, 5.85, 4.4)   # width fitted to a square pane

# Rain fraction: 100-year mixture / single sample at each gage, sorted. Columns start at 1
# (no change), so each one shows how far the mixture moves the 100-year flood, up or down.
rcol <- ratios %>% filter(method == "frac_thresh_3class", return_period == 100) %>%
  inner_join(dom_rf %>% filter(return_period == 100) %>% select(site_no, type), by = "site_no") %>%   # controlling type
  arrange(ratio) %>% mutate(rank = row_number())
print(rcol %>% group_by(type) %>% summarise(n = n(), med = median(ratio), above_1.1 = sum(ratio > 1.1), below_0.9 = sum(ratio < 0.9), top20 = sum(rank > n_rf - 20)))
message(sprintf("    ratio column chart: n = %d; above 1: %d; median %.2f; range %.2f-%.2f; >1.1: %d; <0.9: %d",
                nrow(rcol), sum(rcol$ratio > 1), median(rcol$ratio), min(rcol$ratio), max(rcol$ratio),
                sum(rcol$ratio > 1.1), sum(rcol$ratio < 0.9)))
p <- ggplot(rcol) +
  geom_rect(aes(xmin = rank - 0.5, xmax = rank + 0.5, ymin = 1, ymax = ratio, fill = type)) +
  scale_fill_manual(values = type_colors, breaks = TYPE_LEVELS[1:3], name = NULL) +
  geom_hline(yintercept = 1, colour = "grey20", linewidth = 0.5) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_log10(breaks = c(0.8, 0.9, 1, 1.25, 1.5, 2), labels = c("0.8", "0.9", "1", "1.25", "1.5", "2")) +
  labs(x = "One column per gage, sorted", y = "Mixture / single sample",
       title = "Mixture vs single sample ratio, 100-year flood",
       subtitle = sprintf("Colored by controlling type, rain fraction (n = %d)", nrow(rcol))) +
  theme_poster +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        plot.subtitle = element_text(size = TXT$axis_title + 1),
        legend.position = "inside", legend.position.inside = c(0.01, 0.97), legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA), legend.key.size = unit(0.22, "in"))
save_fig("ratio_by_gage_q100_rain_fraction.png", p, 9.25, 6.3)
d100 <- dominant %>% filter(return_period == 100) %>% select(site_no, method, type) %>%
  pivot_wider(names_from = method, values_from = type) %>% drop_na()
print(dominant %>% filter(return_period %in% c(2, 100)) %>% count(method, return_period, type) %>% group_by(method, return_period) %>% mutate(p = round(n / sum(n), 2)))
message(sprintf("    Q100 controlling type agrees at %.0f%% of %d gages", 100 * mean(d100[[2]] == d100[[3]]), nrow(d100)))

band_lab <- c("< 2,500 m", "2,500–3,000 m", "> 3,000 m")
elev <- ratios %>% filter(return_period == 100) %>%
  left_join(meta %>% select(site_no, elev_mean_m), by = "site_no") %>% filter(is.finite(elev_mean_m)) %>%
  mutate(band = cut(elev_mean_m, c(-Inf, 2500, 3000, Inf), labels = band_lab, right = FALSE))
med <- elev %>% group_by(method_label, band) %>% summarise(m = median(ratio), n = n(), .groups = "drop")
print(med)
# Boxes only (no points or outliers), so limits are set in coord_cartesian():
# scale limits would drop data before the quartiles are computed.
p <- ggplot(elev, aes(band, ratio, fill = method_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  # no outlines: boxes and whiskers in the method colour, median as a white line
  geom_boxplot(aes(colour = method_label), outlier.shape = NA, linewidth = 0.7, width = 0.66,
               position = position_dodge(0.78), key_glyph = "rect") +
  geom_errorbar(data = med, aes(x = band, ymin = m, ymax = m, group = method_label), inherit.aes = FALSE,
                width = 0.66, position = position_dodge(0.78), colour = "white", linewidth = 1.2) +
  geom_text(data = med, aes(band, 0.62, label = n, colour = method_label), position = position_dodge(0.78),
            size = pt_mm(14), fontface = "bold", show.legend = FALSE) +
  scale_fill_manual(values = method_colors, name = NULL) +
  scale_colour_manual(values = method_colors, guide = "none") +
  scale_x_discrete(labels = c("< 2,500", "2,500–3,000", "> 3,000")) +
  scale_y_log10(breaks = c(0.75, 1, 1.5, 2)) +
  coord_cartesian(ylim = c(0.6, 2.1)) +
  labs(x = "Mean basin elevation (m)", y = "Mixture / single sample",
       title = "Mixture vs single sample\nratio by elevation", subtitle = "100-year flood",
       caption = "Numbers: gages per box; outliers not shown") +
  theme_poster + theme(panel.grid = element_blank(), legend.position = "top",
                       plot.subtitle = element_text(size = TXT$axis_title + 1),
                       legend.justification = "right", legend.margin = margin(0, 0, -6, 0),
                       plot.caption = element_text(size = 14, hjust = 1, colour = "grey25"), plot.caption.position = "plot")
save_fig("ratio_by_elevation.png", p, 5.0, 6.3)
p_elev <- p

# The three mixture-vs-single-sample figures side by side: one title, each panel's subtitle says what it shows.
sub_theme <- theme(plot.title = element_blank(), plot.subtitle = element_text(size = TXT$axis_title + 1))
pr <- wrap_elements(full = p_rp + labs(title = NULL, subtitle = "By return period: median and IQR across gages") + sub_theme) |
      wrap_elements(full = p_mvs + labs(title = NULL, subtitle = "100-year flood, each gage") + sub_theme) |
      wrap_elements(full = p_elev + labs(title = NULL, subtitle = "100-year flood by elevation") + sub_theme)
pr <- pr + plot_layout(widths = c(9, 3.9, 5)) +
  plot_annotation(title = "Mixture vs single sample ratio",
                  theme = theme(plot.title = element_text(face = "bold", size = TXT$title)))
save_fig("ratio_mixture_vs_single.png", pr, 9 + 3.9 + 5, 6.3)

# ============================================================================
# Bottom band: how much do methodological choices matter?
# ============================================================================
# Sensitivity teaser.
# H1: rain fraction with vs without the mixed / snowmelt split, per gage.
# The single sample is identical in both, so only the mixture differs.
H_W <- 6.2; H_H <- 5.0
split <- ffa_q %>% filter(return_period == 100, curve_type %in% c("mixture", "single_sample"),
                          method %in% c("frac_thresh_2class", "frac_thresh_3class")) %>%
  select(site_no, method, curve_type, discharge_cfs) %>%
  pivot_wider(names_from = c(method, curve_type), values_from = discharge_cfs) %>%
  transmute(site_no, r2 = frac_thresh_2class_mixture / frac_thresh_2class_single_sample,
            r3 = frac_thresh_3class_mixture / frac_thresh_3class_single_sample) %>% drop_na()
message(sprintf("    split: 3-class ratio higher at %.0f%% of %d gages; > 1.1 at %.0f%% (3-class) vs %.0f%% (2-class)",
                100 * mean(split$r3 > split$r2), nrow(split), 100 * mean(split$r3 > 1.1), 100 * mean(split$r2 > 1.1)))
cls_lab <- c(r2 = "2 classes: rainfall, snow-influenced", r3 = "3 classes: rainfall, mixed, snowmelt")
sl <- split %>% pivot_longer(c(r2, r3), names_to = "k", values_to = "ratio") %>%
  mutate(k = factor(cls_lab[k], levels = cls_lab))
share <- sl %>% group_by(k) %>% summarise(s = mean(ratio > 1.1), .groups = "drop")
p <- ggplot(sl, aes(ratio, fill = k)) +
  annotate("rect", xmin = 1.1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_histogram(binwidth = 0.025, boundary = 1, closed = "left", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30") +
  geom_text(data = share, aes(x = 2.25, y = Inf, label = sprintf("%.0f%% of gages\nabove 1.1", 100 * s)),
            hjust = 1, vjust = 1.3, size = pt_mm(16), lineheight = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ k, ncol = 1) +
  scale_fill_manual(values = c("grey55", "#9970ab"), guide = "none") +
  scale_x_continuous(limits = c(0.65, 2.3), breaks = c(0.75, 1, 1.25, 1.5, 1.75, 2, 2.25),
                     labels = c("0.75", "1", "1.25", "1.5", "1.75", "2", "2.25"),
                     name = "100-year mixture / single sample") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), name = "Gages") +
  labs(title = "Rain fraction with 2 vs 3 classes") +
  theme_poster + theme(strip.text = element_text(hjust = 0, face = "bold", size = 16),
                       panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                       panel.spacing = unit(0.4, "cm"))
save_fig("split_hist.png", p, H_W, H_H)

# H2: share of gages whose 100-year mixture estimate moves > 10% from baseline
# under each alternative (one setting changed at a time).
base_q <- sens_c %>% filter(param == "rate", value == 1) %>% select(method, site_no, mix0 = mixture)
moved <- function(d) mean(abs(log(d)) > log(1.1))
alt <- sens_c %>% inner_join(base_q, by = c("method", "site_no")) %>%
  group_by(param, method, value) %>% summarise(share = moved(mixture / mix0), .groups = "drop")
pick <- tribble(~param,   ~value, ~group,                     ~lab,
                "rate",    0.5,   "Fitting threshold",         "0.5 per yr",
                "rate",    2,     "Fitting threshold",         "2 per yr",
                "d_low",   3,     "Depth threshold",           "smaller total 3 mm",
                "d_low",   7,     "Depth threshold",           "smaller total 7 mm",
                "d_high",  8,     "Depth threshold",           "larger total 8 mm",
                "d_high",  15,    "Depth threshold",           "larger total 15 mm",
                "alpha_r", 0.90,  "Rain fraction",     "α[r] = 0.90",
                "alpha_r", 0.95,  "Rain fraction",     "α[r] = 0.95",
                "alpha_s", 0.20,  "Rain fraction",     "α[s] = 0.20",
                "alpha_s", 0.40,  "Rain fraction",     "α[s] = 0.40")
bars <- pick %>% inner_join(alt %>% mutate(value = round(value, 3)), by = c("param", "value"))
w100 <- ffa_q %>% filter(return_period == 100, curve_type == "mixture", is.finite(discharge_cfs)) %>%
  select(site_no, method, discharge_cfs) %>% pivot_wider(names_from = method, values_from = discharge_cfs)
struct <- tibble(
  group = "Classification", method = c("frac_thresh_3class", "frac_thresh_3class"),
  lab = c("2 classes instead of 3", "depth threshold vs rain fraction"),
  share = c(with(drop_na(w100[, c("frac_thresh_2class", "frac_thresh_3class")]), moved(frac_thresh_2class / frac_thresh_3class)),
            with(drop_na(w100[, c("depth_thresh", "frac_thresh_3class")]),       moved(depth_thresh / frac_thresh_3class))))
bars <- bind_rows(struct, bars) %>%
  mutate(method_label = factor(method_labels[method], levels = method_labels),
         group = factor(group, levels = c("Classification", "Fitting threshold", "Depth threshold", "Rain fraction")),
         row = paste(group, lab, method))
bars <- bars %>% arrange(group, desc(share)) %>% mutate(row = factor(row, levels = rev(unique(row))))
lab_map <- setNames(bars$lab, bars$row)
print(bars %>% select(group, lab, method, share))
p <- ggplot(bars, aes(share, row, fill = method_label)) +
  geom_col(width = 0.7, position = position_dodge(0.75)) +
  geom_text(aes(label = scales::percent(share, 1)), hjust = -0.15, size = pt_mm(14), colour = "grey20") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) parse(text = sprintf("'%s'", lab_map[x]) %>%
                     str_replace("'(α\\[[rs]\\]) = ([0-9.]+)'", "\\1 == '\\2'"))) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.88), breaks = c(0, 0.25, 0.5, 0.75),
                     expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = method_colors, name = NULL) +
  labs(x = "Share of gages whose 100-year mixture changes > 10%", y = NULL,
       title = "Gages affected by each alternative") +
  theme_poster + theme(legend.position = "top", legend.justification = "right",
                       legend.margin = margin(0, 0, -8, 0), panel.grid.major.y = element_blank(),
                       strip.text.y = element_text(angle = 0, hjust = 0, size = 14),
                       axis.text.y = element_text(size = 14))
save_fig("gage_sensitivity.png", p, 7.6, H_H)

# Heatmaps over both depth thresholds (poster_threshold_sweep.R): fill = type with the
# largest 100-year quantile, opacity = 100-year mixture (one gage) or median ratio (network).
dgrid <- readRDS("_data/sensitivity_depth_grid_q100.rds") %>%
  mutate(type = factor(type_labels[control], TYPE_LEVELS[1:3]))
heat <- function(d, title, subtitle, aname, alab, abreaks = waiver(), alim = NULL) {
  ggplot(d, aes(d_low, d_high, fill = type, alpha = z)) +
    geom_tile(width = 0.5, height = 0.5) +
    scale_fill_manual(values = type_colors[TYPE_LEVELS[1:3]], limits = TYPE_LEVELS[1:3], name = NULL,
                      guide = guide_legend(order = 1, override.aes = list(alpha = 1))) +
    scale_alpha_continuous(range = c(0.2, 1), name = aname, labels = alab, breaks = abreaks, limits = alim,
                           guide = guide_legend(order = 2, reverse = TRUE, override.aes = list(fill = "black"))) +
    scale_x_continuous(breaks = seq(2, 10, 2), expand = c(0, 0), name = "Lower threshold (mm)") +
    scale_y_continuous(breaks = seq(5, 20, 5), expand = c(0, 0), name = "Upper threshold (mm)") +
    labs(title = title, subtitle = subtitle) +
    theme_poster + theme(panel.grid = element_blank(), legend.position = "right", legend.text = element_text(size = 14),
                         plot.subtitle = element_text(size = TXT$axis_title + 1),
                         axis.title = element_text(size = 14), legend.key.size = unit(0.2, "in"),
                         legend.spacing.y = unit(0.02, "in"), legend.justification = c(0, 0.4), legend.margin = margin(0, 0, 0, 0),
                         legend.title = element_text(size = 14, margin = margin(b = 2)),
                         plot.margin = margin(4, 4, 4, 4))
}
# Example gages: all three types fitted at every (or nearly every) pair; see messages. Same 1 mm grid as the network
# grid, from a lower threshold of 1 mm.
# The two example heatmaps share one legend (on the rain-fraction plot), so their 100-year
# opacity scale is fixed to cover both (depth 2,041-2,831 cfs; rain fraction 1,866-3,452 cfs).
HEAT_ALIM <- c(1800, 3500); HEAT_ABREAKS <- c(2000, 2500, 3000)
HEAT_W_NOLEG <- 3.4   # depth-threshold heatmap without the legend: same panel size as the 5 in rain-fraction plot
example_heat <- function(site, subtitle, file) {
  ex <- dgrid %>% filter(site_no == site, d_low %in% 1:10, d_high %in% 5:15, d_high >= d_low + 1, is.finite(mixture)) %>% mutate(z = mixture)
  if (any(ex$n_types < 3)) message("    ", site, ": fewer than 3 fitted types at (lower, upper) ", paste(sprintf("(%g, %g)", ex$d_low, ex$d_high)[ex$n_types < 3], collapse = " "))
  message(sprintf("    %s: %d pairs, %.0f-%.0f cfs (%.2fx), single sample %.0f; at 5/10 %.0f (%s); %s", site, nrow(ex), min(ex$z), max(ex$z),
                  max(ex$z) / min(ex$z), ex$single_sample[1], ex$z[ex$d_low == 5 & ex$d_high == 10],
                  ex$type[ex$d_low == 5 & ex$d_high == 10], paste(names(table(ex$type)), table(ex$type), collapse = ", ")))
  pex <- heat(ex, "Depth threshold", subtitle, "100-yr (cfs)", scales::label_comma(), HEAT_ABREAKS, HEAT_ALIM)
  pex$layers[[1]] <- geom_tile(width = 1, height = 1, show.legend = TRUE)
  pex <- pex + scale_fill_manual(values = type_colors[TYPE_LEVELS[1:3]], limits = TYPE_LEVELS[1:3], name = NULL) +
    scale_x_continuous(breaks = seq(2, 10, 2), expand = c(0, 0), name = "Lower threshold (mm)") +
    scale_y_continuous(breaks = seq(5, 15, 5), expand = c(0, 0), name = "Upper threshold (mm)") +
    theme(legend.position = "none")   # shared legend lives on the rain-fraction heatmap
  save_fig(file, pex, HEAT_W_NOLEG, 3.1)
  invisible(pex)
}
pex <- example_heat(HEAT_SITE, sprintf("100-yr type and size, %s", HEAT_SITE), sprintf("heatmap_%s_depth_threshold.png", HEAT_SITE))

# Rain-fraction counterpart: snowmelt cutoff by rainfall cutoff, same gage.
fgrid <- readRDS("_data/sensitivity_frac_grid_q100.rds") %>% mutate(type = factor(type_labels[control], TYPE_LEVELS[1:3]))
fx <- fgrid %>% filter(site_no == HEAT_SITE, is.finite(mixture)) %>% mutate(z = mixture, d_low = a_s, d_high = a_r)
message(sprintf("    rain fraction: %d pairs, %.0f-%.0f cfs (%.2fx), single sample %.0f; %s; fewer than 3 types at (a_s, a_r) %s", nrow(fx), min(fx$z), max(fx$z),
                max(fx$z) / min(fx$z), fx$single_sample[1], paste(names(table(fx$type)), table(fx$type), collapse = ", "),
                paste(sprintf("(%g, %g)", fx$a_s, fx$a_r)[fx$n_types < 3], collapse = " ")))
pf <- heat(fx, "Rain fraction", sprintf("100-yr type and size, %s", HEAT_SITE), "100-yr (cfs)", scales::label_comma(), HEAT_ABREAKS, HEAT_ALIM)
pf$layers[[1]] <- geom_tile(width = 0.05, height = 0.02, show.legend = TRUE)
pf <- pf + scale_fill_manual(values = type_colors[TYPE_LEVELS[1:3]], limits = TYPE_LEVELS[1:3], drop = FALSE, name = NULL,
                             guide = guide_legend(order = 1, override.aes = list(alpha = 1))) +
  scale_x_continuous(breaks = seq(0.1, 0.6, 0.1), labels = c("0.1", "", "0.3", "", "0.5", ""), expand = c(0, 0),
                     name = expression("Snowmelt cutoff " * alpha[s])) +
  scale_y_continuous(breaks = c(0.75, 0.87, 0.99), expand = c(0, 0), name = "Rainfall cutoff")   # 0.99 in the baseline
save_fig(sprintf("heatmap_%s_rain_fraction.png", HEAT_SITE), pf, 5, 3.1)

# Both heatmaps in one figure: one title, method names as panel titles, one shared legend.
panel_title <- theme(plot.title = element_text(size = TXT$axis_title, face = "bold", hjust = 0.5),
                     plot.title.position = "panel")
pc <- (pex + labs(title = "Depth threshold", subtitle = NULL) + panel_title |
       pf + labs(title = "Rain fraction", subtitle = NULL) + panel_title) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Threshold sensitivity",
                  subtitle = sprintf("100-year flood type (color) and size (shading), gage %s", HEAT_SITE),
                  theme = theme(plot.title = element_text(face = "bold", size = TXT$title),
                                plot.subtitle = element_text(size = TXT$axis_title + 1)))
save_fig(sprintf("sensitivity_%s.png", HEAT_SITE), pc, 9.25, 4)

# ============================================================================
# Example water year: candidate peaks and antecedent rain and snowmelt
# ============================================================================
# Sub-daily flow for one water year, cached from USGS NWIS (the project's raw
# 15-minute files live on the lab server); daily basin rain and melt from the
# 60-day WLDAS lookbacks stored with each peak.
HYD_WY <- 1997
# Mar-Sep: the snowmelt and rainfall seasons
hyd_d0 <- as.Date(sprintf("%d-03-01", HYD_WY)); hyd_d1 <- as.Date(sprintf("%d-09-30", HYD_WY))
hyd_iv <- readRDS(file.path(data_dir, sprintf("unit_flow_%s_wy%d.rds", CURVES_SITE, HYD_WY)))
hyd_pk <- peaks$frac_thresh_3class %>% filter(site_no == CURVES_SITE, peak_date >= hyd_d0, peak_date <= hyd_d1) %>%
  mutate(type = factor(type_labels[flood_type_raw], levels = TYPE_LEVELS[1:3]),
         t = map(peak_date, function(d) { s <- hyd_iv %>% filter(as.Date(t, tz = "America/Denver") == d); s$t[which.max(s$q)] }) %>%
           do.call(c, .))
hyd_thr <- unique(hyd_pk$candidate_threshold_cfs); hyd_win <- unique(hyd_pk$search_radius)
hyd_wins <- hyd_pk %>% transmute(xmin = as.POSIXct(peak_date - hyd_win + 1), xmax = as.POSIXct(peak_date + 1))
hyd_forc <- readRDS("_data/accum_curves_60d.rds") %>%
  filter(site_no == CURVES_SITE, date >= hyd_d0, date <= hyd_d1) %>% distinct(date, rain_mm_day, melt_mm_day) %>%
  pivot_longer(c(rain_mm_day, melt_mm_day), names_to = "var", values_to = "mm") %>%
  mutate(var = factor(ifelse(var == "rain_mm_day", "Rain", "Snowmelt"), levels = c("Rain", "Snowmelt")),
         x = as.POSIXct(date) + 12 * 3600)
hyd_xlim <- as.POSIXct(c(hyd_d0, hyd_d1 + 1))
hyd_x <- scale_x_datetime(limits = hyd_xlim, expand = c(0, 0), date_breaks = "1 month", date_labels = "%b")
hyd_theme <- theme_bw(base_size = 18) + poster_text +
  theme(panel.grid = element_blank(), legend.title = element_blank(), plot.subtitle = element_text(size = 17),
        legend.position = "inside", legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA), legend.key = element_blank())
hyd_shade <- geom_rect(data = hyd_wins, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey88")
h1 <- ggplot() + hyd_shade +
  geom_hline(yintercept = hyd_thr, linetype = "dashed", linewidth = 0.6, colour = "grey30") +
  annotate("text", x = as.POSIXct(sprintf("%d-08-17", HYD_WY)), y = hyd_thr, label = "Median daily maximum",
           vjust = -0.5, hjust = 1, size = pt_mm(14), colour = "grey30") +
  geom_line(data = hyd_iv %>% filter(t >= hyd_xlim[1], t < hyd_xlim[2]), aes(t, q), linewidth = 0.5, colour = "grey15") +
  geom_point(data = hyd_pk, aes(t, peak_flow, fill = type), shape = 21, size = 4.5, stroke = 0.8, colour = "white") +
  scale_fill_manual(values = type_colors[TYPE_LEVELS[1:3]], drop = FALSE) +
  scale_y_continuous(labels = scales::comma, expand = expansion(c(0, 0.05)), limits = c(0, NA)) +
  hyd_x + labs(x = NULL, y = "Streamflow (cfs)", title = "Candidate peaks and antecedent rain and snowmelt",
               subtitle = sprintf("Gage %s, Mar-Sep %d, rain fraction classes; shading: %d days before each peak", CURVES_SITE, HYD_WY, hyd_win)) +
  hyd_theme + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position.inside = c(0.02, 1), legend.box.margin = margin(2, 0, 0, 0))
h2 <- ggplot() + hyd_shade +
  geom_col(data = hyd_forc, aes(x, mm, fill = var), width = 86400, position = "stack", na.rm = TRUE) +
  scale_fill_manual(values = c(Rain = "#b2182b", Snowmelt = "#2166ac")) +
  scale_y_continuous(expand = expansion(c(0, 0.05))) +
  hyd_x + labs(x = NULL, y = "Rain + melt (mm/day)") + hyd_theme + theme(legend.position = "none")
save_fig(sprintf("hydrograph_%s_wy%d.png", CURVES_SITE, HYD_WY), h1 / h2 + plot_layout(heights = c(3, 2)), 10, 6.3)

q100 <- ratios %>% filter(return_period == 100)
print(q100 %>% group_by(method) %>% summarise(above = mean(ratio > 1), q25 = quantile(ratio, .25), q75 = quantile(ratio, .75)))
message("Done.")

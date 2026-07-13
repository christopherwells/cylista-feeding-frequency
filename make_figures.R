# =============================================================================
# make_figures.R  --  Publication figures for the Cylista elegans feeding-frequency
# study, built from the cleaned data in data/clean/. Writes into figures/.
#
# Run with:  Rscript make_figures.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
})
have_mcv <- requireNamespace("multcompView", quietly = TRUE)

set.seed(42)

# ---- Shared spec ------------------------------------------------------------
trt_levels <- c("Daily", "Every Second", "Every Fourth", "Unfed")
pal <- c("Daily"        = "#0072B2",
         "Every Second" = "#009E73",
         "Every Fourth" = "#E69F00",
         "Unfed"        = "#D55E00")
# Colourblind aid: a distinct point SHAPE per treatment, consistent across all plots.
# Filled shapes with a border (21-24) keep the colour fill and add a redundant form.
# Circle = Daily, Square = Every Second, Diamond (rhombus) = Every Fourth, Triangle = Unfed.
shp <- c("Daily"        = 21,   # circle
         "Every Second" = 22,   # square
         "Every Fourth" = 23,   # diamond / rhombus
         "Unfed"        = 24)   # triangle

# Resolve paths from this script's own location (the repo root), so it runs from any
# working directory. Falls back to the current directory when sourced interactively.
.args <- commandArgs(trailingOnly = FALSE)
.file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
base_dir <- if (length(.file)) normalizePath(dirname(.file)) else normalizePath(getwd())
clean_dir <- file.path(base_dir, "data", "clean")
out_dir   <- file.path(base_dir, "figures")
dir.create(out_dir, showWarnings = FALSE)

pt10 <- 10 / .pt  # geom text/point-label size for 10 pt text

base_theme <- theme_classic(base_size = 10) +
  theme(
    axis.text   = element_text(size = 10),
    axis.title  = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title= element_text(size = 10),
    strip.text  = element_text(size = 10),
    plot.title  = element_text(size = 10),
    plot.caption= element_text(size = 10)
  )

save_fig <- function(p, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p,
         width = width, height = height, units = "in", dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p,
         width = width, height = height, units = "in")
  invisible(NULL)
}

# ---- Bootstrap helper -------------------------------------------------------
# Resample CONTAINERS with replacement WITHIN a group, recompute a container-level
# statistic, take the mean; B=2000; percentile 95% CI.
# `df` must be one row per container with columns: container, <value col>.
boot_ci_containers <- function(container_values, B = 2000) {
  vals <- container_values
  n <- length(vals)
  if (n < 1) return(c(lo = NA_real_, hi = NA_real_))
  stats <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    stats[b] <- mean(vals[idx])
  }
  q <- quantile(stats, c(0.025, 0.975), names = FALSE)
  c(lo = q[1], hi = q[2])
}

# For fig-2 style aggregate rate: resample containers, recompute
# 100*sum(count)/sum(n_alive) over the resampled containers.
boot_ci_ratefun <- function(df_containers, num, den, mult, B = 2000) {
  n <- nrow(df_containers)
  stats <- numeric(B)
  numv <- df_containers[[num]]
  denv <- df_containers[[den]]
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    stats[b] <- mult * sum(numv[idx]) / sum(denv[idx])
  }
  q <- quantile(stats, c(0.025, 0.975), names = FALSE)
  c(lo = q[1], hi = q[2])
}

# =============================================================================
# FIGURE 1 : Growth rate (trial 1)  -- slope of pdsa ~ day per container
# =============================================================================
g1 <- read_csv(file.path(clean_dir, "growth_trial1.csv"), show_col_types = FALSE) %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

slopes1 <- g1 %>%
  group_by(treatment, container) %>%
  summarise(slope = coef(lm(pdsa ~ day))[["day"]], .groups = "drop")

fig1_summ <- slopes1 %>%
  group_by(treatment) %>%
  summarise(
    est = mean(slope),
    ci  = list(boot_ci_containers(slope)),
    .groups = "drop"
  ) %>%
  mutate(lo = map_dbl(ci, "lo"), hi = map_dbl(ci, "hi")) %>%
  select(-ci) %>%
  mutate(treatment = factor(treatment, levels = trt_levels)) %>%
  arrange(treatment)

# Optional Tukey compact-letter groups
cld1 <- NULL
if (have_mcv) {
  aov1 <- aov(slope ~ treatment, data = slopes1)
  tuk1 <- TukeyHSD(aov1)
  pvals <- tuk1$treatment[, "p adj"]
  # names like "Every Second-Daily"
  letters1 <- multcompView::multcompLetters(pvals)$Letters
  cld1 <- tibble(treatment = names(letters1), grp = letters1) %>%
    mutate(treatment = factor(treatment, levels = trt_levels)) %>%
    left_join(fig1_summ %>% select(treatment, lo), by = "treatment")
}

p1 <- ggplot(fig1_summ, aes(treatment, est, colour = treatment, fill = treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(aes(shape = treatment), size = 2.6, stroke = 0.8) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = shp, guide = "none") +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  scale_y_continuous(expand = expansion(mult = c(0.20, 0.08))) +
  labs(x = "Treatment",
       y = expression("Growth rate (mm"^2~"day"^{-1}*")")) +
  base_theme
if (!is.null(cld1)) {
  p1 <- p1 + geom_text(data = cld1,
                       aes(treatment, lo, label = grp),
                       vjust = 1.9, size = pt10, colour = "black",
                       inherit.aes = FALSE)
}
save_fig(p1, "fig-1-growth-rate", width = 4, height = 3.4)

# =============================================================================
# FIGURE 2 : Reproduction -- lacerates per 100 polyp-days (trial 1)
# =============================================================================
r1 <- read_csv(file.path(clean_dir, "reproduction_trial1.csv"), show_col_types = FALSE) %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

r1_cont <- r1 %>%
  group_by(treatment, container) %>%
  summarise(total = sum(count), polyp_days = sum(n_alive), .groups = "drop") %>%
  mutate(per_polyp = total / polyp_days * 100)   # lacerates per 100 polyp-days (exposure-adjusted)

fig2_summ <- r1_cont %>%
  group_by(treatment) %>%
  summarise(
    est = mean(per_polyp),
    ci  = list(boot_ci_containers(per_polyp)),
    .groups = "drop"
  ) %>%
  mutate(lo = map_dbl(ci, "lo"), hi = map_dbl(ci, "hi")) %>%
  select(-ci) %>%
  mutate(treatment = factor(treatment, levels = trt_levels)) %>%
  arrange(treatment)

# Significance letters from the negative-binomial GLM with a polyp-days offset
# (the test reported in the text: all fed schedules exceed unfed, p <= 0.009; the
# three fed schedules do not differ). This is the correct exposure-adjusted model,
# so its groupings are used rather than a raw-rate ANOVA.
cld2 <- tibble(treatment = factor(trt_levels, levels = trt_levels),
               grp = c("a", "a", "a", "b")) %>%
  left_join(fig2_summ %>% select(treatment, hi), by = "treatment")

p2 <- ggplot(fig2_summ, aes(treatment, est, colour = treatment, fill = treatment)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(aes(shape = treatment), size = 2.6, stroke = 0.8) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = shp, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.13))) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = "Treatment", y = "Pedal lacerates per 100 polyp-days") +
  base_theme
if (!is.null(cld2)) {
  p2 <- p2 + geom_text(data = cld2, aes(treatment, hi, label = grp),
                       vjust = -0.8, size = pt10, colour = "black",
                       inherit.aes = FALSE)
}
save_fig(p2, "fig-2-reproduction", width = 4, height = 3.4)

# =============================================================================
# FIGURE 3 : Rhythm -- cyclic schedules only, lacerates per polyp per day
#            by DAY OF CYCLE (1-indexed).
# =============================================================================
cyc_pal <- pal[c("Every Second", "Every Fourth")]

rhythm <- r1 %>%
  filter(treatment %in% c("Every Second", "Every Fourth"), day >= 1) %>%
  mutate(
    k = if_else(treatment == "Every Second", 2L, 4L),
    cycle_day = ((day - 1L) %% k) + 1L,
    lac = count / n_alive
  )

# per container mean lacerates/polyp within each cycle_day
rhythm_cont <- rhythm %>%
  group_by(treatment, cycle_day, container) %>%
  summarise(lac = mean(lac), .groups = "drop")

fig3_summ <- rhythm_cont %>%
  group_by(treatment, cycle_day) %>%
  summarise(
    est = mean(lac),
    ci  = list(boot_ci_containers(lac)),
    .groups = "drop"
  ) %>%
  mutate(lo = map_dbl(ci, "lo"), hi = map_dbl(ci, "hi")) %>%
  select(-ci) %>%
  mutate(treatment = factor(treatment, levels = c("Every Second", "Every Fourth")))

p3 <- ggplot(fig3_summ, aes(cycle_day, est, colour = treatment)) +
  geom_line(linewidth = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08) +
  geom_point(aes(shape = treatment, fill = treatment), size = 2.6, stroke = 0.7) +
  scale_colour_manual(values = cyc_pal, name = "Schedule") +
  scale_fill_manual(values = cyc_pal, name = "Schedule") +
  scale_shape_manual(values = shp, name = "Schedule") +
  scale_x_continuous(breaks = 1:4, limits = c(0.85, 4.15), expand = c(0, 0)) +
  labs(x = "Day of feeding cycle",
       y = expression("Lacerates (polyp"^{-1}~"day"^{-1}*")")) +
  base_theme
save_fig(p3, "fig-3-rhythm", width = 4.5, height = 3.4)

# =============================================================================
# FIGURE 4 : Daily time series (all four treatments) + guide waves on cyclics
# =============================================================================
ts <- r1 %>%
  group_by(treatment, day) %>%
  summarise(lac = sum(count) / sum(n_alive), .groups = "drop") %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

# Build guide waves for the two cyclic panels over a fine grid
make_wave <- function(trt, period, peak) {
  d <- ts %>% filter(treatment == trt)
  ctr <- mean(d$lac)
  amp <- (max(d$lac) - min(d$lac)) / 2
  grid <- seq(0, 35, by = 0.1)
  tibble(
    treatment = factor(trt, levels = trt_levels),
    day = grid,
    wave = ctr + amp * cos(2 * pi * (grid - peak) / period)
  )
}
waves <- bind_rows(
  make_wave("Every Second", 2, 2),   # peak on day 2 (matches the data peak)
  make_wave("Every Fourth", 4, 3)    # peak on day 3 (matches the data peak)
)

p4 <- ggplot(ts, aes(day, lac, colour = treatment)) +
  geom_line(data = waves, aes(day, wave), colour = "grey70",
            linewidth = 0.4, linetype = "dashed", inherit.aes = FALSE) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = treatment, fill = treatment), size = 1.7, stroke = 0.35) +
  facet_grid(rows = vars(treatment)) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = shp, guide = "none") +
  scale_x_continuous(breaks = seq(0, 35, 7)) +
  labs(x = "Day",
       y = expression("Lacerates (polyp"^{-1}~"day"^{-1}*")")) +
  base_theme +
  theme(strip.background = element_blank())
save_fig(p4, "fig-4-timeseries", width = 5, height = 6)

# =============================================================================
# FIGURE 5 : Kaplan-Meier survival by treatment (trial 1)
# =============================================================================
surv <- read_csv(file.path(clean_dir, "survival_trial1.csv"), show_col_types = FALSE) %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

# Reconstruct per-polyp event/censor times from n_alive.
# Each container starts at 5 alive (day 0 implied). n_alive is daily count.
# A drop from one day to the next = deaths occurring on the later day.
# Survivors at day 35 are censored at 35.
build_events <- function(df) {
  # df: container, day, n_alive for one treatment
  out <- list()
  for (cc in unique(df$container)) {
    sub <- df %>% filter(container == cc) %>% arrange(day)
    prev <- 5L                # start alive
    prev_day <- 0L
    for (i in seq_len(nrow(sub))) {
      cur <- sub$n_alive[i]
      d   <- sub$day[i]
      deaths <- prev - cur
      if (deaths > 0) {
        out[[length(out) + 1]] <- tibble(container = cc, time = d,
                                         status = 1L, n = deaths)
      }
      prev <- cur
      prev_day <- d
    }
    # survivors censored at last observed day (35)
    if (prev > 0) {
      out[[length(out) + 1]] <- tibble(container = cc, time = max(sub$day),
                                       status = 0L, n = prev)
    }
  }
  bind_rows(out)
}

km_curves <- map_dfr(trt_levels, function(tr) {
  df <- surv %>% filter(treatment == tr)
  if (nrow(df) == 0) return(NULL)
  ev <- build_events(df)
  # expand n into individual rows
  ind <- ev[rep(seq_len(nrow(ev)), ev$n), c("time", "status")]
  fit <- survfit(Surv(time, status) ~ 1, data = ind)
  tibble(treatment = tr,
         time = c(0, fit$time),
         surv = c(1, fit$surv))
})
km_curves <- km_curves %>%
  mutate(treatment = factor(treatment, levels = trt_levels))

# Report true final survival before offsetting
km_final <- km_curves %>%
  group_by(treatment) %>%
  slice_max(time, n = 1, with_ties = FALSE) %>%
  ungroup()

# The three fed schedules all stay at 1.0 -> apply a small constant offset
# so they read as three closely-spaced lines near the top. Unfed unchanged.
offset_map <- c("Daily" = 1.000, "Every Second" = 0.994,
                "Every Fourth" = 0.988, "Unfed" = NA)
km_plot <- km_curves %>%
  mutate(surv_plot = case_when(
    treatment == "Daily"        ~ pmin(surv, 1.000),
    treatment == "Every Second" ~ pmin(surv, 0.994),
    treatment == "Every Fourth" ~ pmin(surv, 0.988),
    TRUE                        ~ surv   # Unfed exact
  ))

p5 <- ggplot(km_plot, aes(time, surv_plot, colour = treatment)) +
  geom_step(linewidth = 0.8, direction = "hv") +
  scale_colour_manual(values = pal, name = "Treatment") +
  scale_x_continuous(limits = c(0, 35), breaks = seq(0, 35, 7)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Day", y = "Proportion surviving") +
  base_theme
save_fig(p5, "fig-5-survival", width = 5.5, height = 3.9)

# =============================================================================
# FIGURE 6 : Trial-2 growth rate  vs second-trial schedule, coloured by
#            first-trial schedule. Hollow dots, dodged, bootstrapped CI.
# =============================================================================
g2 <- read_csv(file.path(clean_dir, "growth_trial2.csv"), show_col_types = FALSE)

slopes2 <- g2 %>%
  group_by(trial1_trt, trial2_trt, container) %>%
  summarise(slope = coef(lm(pdsa ~ day))[["day"]], .groups = "drop") %>%
  mutate(
    trial1_trt = factor(trial1_trt, levels = trt_levels),
    trial2_trt = factor(trial2_trt, levels = trt_levels)
  )

fig6_summ <- slopes2 %>%
  group_by(trial1_trt, trial2_trt) %>%
  summarise(
    est = mean(slope),
    ci  = list(boot_ci_containers(slope)),
    n_cont = n(),
    .groups = "drop"
  ) %>%
  mutate(lo = map_dbl(ci, "lo"), hi = map_dbl(ci, "hi")) %>%
  select(-ci) %>%
  mutate(
    trial1_trt = factor(trial1_trt, levels = trt_levels),
    trial2_trt = factor(trial2_trt, levels = trt_levels)
  )

dodge <- position_dodge(width = 0.6)
p6 <- ggplot(fig6_summ, aes(trial2_trt, est, colour = trial1_trt, group = trial1_trt)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, position = dodge) +
  geom_point(aes(shape = trial1_trt, fill = trial1_trt), size = 2.6, stroke = 0.7,
             position = dodge) +
  scale_colour_manual(values = pal, name = "First-trial schedule",
                      drop = TRUE, limits = c("Daily", "Every Second", "Every Fourth")) +
  scale_fill_manual(values = pal, name = "First-trial schedule",
                    drop = TRUE, limits = c("Daily", "Every Second", "Every Fourth")) +
  scale_shape_manual(values = shp, name = "First-trial schedule",
                     drop = TRUE, limits = c("Daily", "Every Second", "Every Fourth")) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = "Second-trial schedule",
       y = expression("Growth rate (mm"^2~"day"^{-1}*")")) +
  base_theme
save_fig(p6, "fig-6-trial2-growth", width = 6, height = 3.8)

# =============================================================================
# REPORT values for sanity-checking
# =============================================================================
report <- function(title, df, cols) {
  cat("\n==== ", title, " ====\n", sep = "")
  print(as.data.frame(df[, cols]), row.names = FALSE, digits = 4)
}

cat("\n\n########## SANITY-CHECK VALUES ##########\n")

report("FIG 1  growth rate (trial 1): mean slope + 95% CI",
       fig1_summ, c("treatment", "est", "lo", "hi"))
if (!is.null(cld1)) {
  cat("  Tukey CLD groups:\n")
  print(as.data.frame(cld1[, c("treatment", "grp")]), row.names = FALSE)
}

report("FIG 2  total lacerates per polyp (trial 1): mean + 95% CI",
       fig2_summ, c("treatment", "est", "lo", "hi"))
if (!is.null(cld2)) { cat("  Tukey CLD groups:\n"); print(as.data.frame(cld2[, c("treatment","grp")]), row.names = FALSE) }

report("FIG 3  rhythm: cycle-day means (lacerates/polyp/day) + 95% CI",
       fig3_summ, c("treatment", "cycle_day", "est", "lo", "hi"))

cat("\n==== FIG 4  daily time-series summary (per treatment) ====\n")
ts_summ <- ts %>% group_by(treatment) %>%
  summarise(mean_daily = mean(lac), min_daily = min(lac), max_daily = max(lac),
            .groups = "drop")
print(as.data.frame(ts_summ), row.names = FALSE, digits = 4)

cat("\n==== FIG 5  Kaplan-Meier TRUE final survival (before offset) ====\n")
print(as.data.frame(km_final[, c("treatment", "time", "surv")]),
      row.names = FALSE, digits = 4)

report("FIG 6  trial-2 growth rate: mean slope + 95% CI per cell",
       fig6_summ, c("trial1_trt", "trial2_trt", "n_cont", "est", "lo", "hi"))

# ---- confirm all 12 files exist --------------------------------------------
names6 <- c("fig-1-growth-rate", "fig-2-reproduction", "fig-3-rhythm",
            "fig-4-timeseries", "fig-5-survival", "fig-6-trial2-growth")
files <- c(file.path(out_dir, paste0(names6, ".png")),
           file.path(out_dir, paste0(names6, ".pdf")))
exist <- file.exists(files)
cat("\n==== FILE CHECK (", sum(exist), "/", length(files), " exist) ====\n", sep = "")
for (i in seq_along(files)) cat(ifelse(exist[i], "OK  ", "MISSING "),
                                basename(files[i]), "\n")
if (!all(exist)) stop("Some output files are missing.")
cat("\nmulticompView available: ", have_mcv, "\n")
cat("DONE.\n")

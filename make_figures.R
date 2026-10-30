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
# Colorblind aid: a distinct point SHAPE per treatment, consistent across all plots.
# Filled shapes with a border (21-24) keep the color fill and add a redundant form.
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
  summarize(slope = coef(lm(pdsa ~ day))[["day"]], .groups = "drop")

fig1_summ <- slopes1 %>%
  group_by(treatment) %>%
  summarize(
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

p1 <- ggplot(fig1_summ, aes(treatment, est, color = treatment, fill = treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(aes(shape = treatment), size = 2.6, stroke = 0.8) +
  scale_color_manual(values = pal, guide = "none") +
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
                       vjust = 1.9, size = pt10, color = "black",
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
  summarize(total = sum(count), polyp_days = sum(n_alive), .groups = "drop") %>%
  mutate(per_polyp = total / polyp_days * 100)   # lacerates per 100 polyp-days (exposure-adjusted)

fig2_summ <- r1_cont %>%
  group_by(treatment) %>%
  summarize(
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

# ---- Panel B: second trial, current schedule, adjusted for starting size ------
# NB GLM total ~ 0 + current schedule + centered starting PDSA (previously fed containers;
# 5 polyps x 35 d = 175 polyp-days each, no second-trial deaths). Rates at mean starting
# size; percentile CIs from 2,000 resamples of containers within schedule. When a resample
# is no more variable than Poisson the NB dispersion runs to its boundary (false
# convergence); the NB MLE there equals the Poisson MLE, so the Poisson estimate is used.
suppressPackageStartupMessages(library(glmmTMB))
g2  <- read_csv(file.path(clean_dir, "growth_trial2.csv"), show_col_types = FALSE)
r2  <- read_csv(file.path(clean_dir, "reproduction_trial2.csv"), show_col_types = FALSE)
init2 <- g2 %>% filter(day == 0) %>%
  transmute(rcont = container + 10, t1g = trial1_trt, t2g = trial2_trt, init = pdsa)  # growth ids 1-30 = reproduction ids 11-40
tot2 <- r2 %>% filter(trial1_trt != "Unfed") %>%
  group_by(container, trial1_trt, trial2_trt) %>%
  summarize(total = sum(count), .groups = "drop") %>%
  left_join(init2, by = c("container" = "rcont"))
stopifnot(nrow(tot2) == 30, !anyNA(tot2$init),
          all(tot2$trial1_trt == tot2$t1g), all(tot2$trial2_trt == tot2$t2g))
tot2 <- tot2 %>% mutate(trial2_trt = factor(trial2_trt, levels = trt_levels),
                        cinit = init - mean(init))
rates_t2 <- function(d) {
  m <- suppressWarnings(glmmTMB(total ~ 0 + trial2_trt + cinit, family = nbinom2, data = d))
  b <- if (m$fit$convergence == 0) fixef(m)$cond else
    coef(glm(total ~ 0 + trial2_trt + cinit, family = poisson, data = d))
  exp(b[1:4]) / 175 * 100
}
est_t2 <- rates_t2(tot2)
# Own seed, then restore the shared stream so Figs 3-6 reproduce the submitted versions.
.rng_saved <- .Random.seed
set.seed(42)
boot_t2 <- replicate(2000, rates_t2(tot2 %>% group_by(trial2_trt) %>%
                                      slice_sample(prop = 1, replace = TRUE) %>% ungroup()))
assign(".Random.seed", .rng_saved, envir = .GlobalEnv)
fig2b_summ <- tibble(treatment = factor(trt_levels, levels = trt_levels),
                     est = unname(est_t2),
                     lo = apply(boot_t2, 1, quantile, 0.025),
                     hi = apply(boot_t2, 1, quantile, 0.975))
# Tukey on the size-adjusted model: daily differs from every other schedule (p <= 0.007);
# the three leaner schedules do not differ (p >= 0.231).
cld2b <- tibble(treatment = factor(trt_levels, levels = trt_levels),
                grp = c("a", "b", "b", "b")) %>%
  left_join(fig2b_summ %>% select(treatment, hi), by = "treatment")

panel_lab <- c(A = "A. First trial", B = "B. Second trial")
fig2_both <- bind_rows(fig2_summ %>% mutate(panel = panel_lab[["A"]]),
                       fig2b_summ %>% mutate(panel = panel_lab[["B"]])) %>%
  mutate(panel = factor(panel, levels = panel_lab))
cld2_both <- bind_rows(cld2 %>% mutate(panel = panel_lab[["A"]]),
                       cld2b %>% mutate(panel = panel_lab[["B"]])) %>%
  mutate(panel = factor(panel, levels = panel_lab))

p2 <- ggplot(fig2_both, aes(treatment, est, color = treatment, fill = treatment)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(aes(shape = treatment), size = 2.6, stroke = 0.8) +
  geom_text(data = cld2_both, aes(treatment, hi, label = grp),
            vjust = -0.8, size = pt10, color = "black", inherit.aes = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  scale_color_manual(values = pal, guide = "none") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_shape_manual(values = shp, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.13))) +
  scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
  labs(x = "Treatment", y = "Pedal lacerates per 100 polyp-days") +
  base_theme +
  theme(strip.background = element_blank(), strip.text = element_text(size = 10, hjust = 0))
save_fig(p2, "fig-2-reproduction", width = 7, height = 3.4)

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
  summarize(lac = mean(lac), .groups = "drop")

fig3_summ <- rhythm_cont %>%
  group_by(treatment, cycle_day) %>%
  summarize(
    est = mean(lac),
    ci  = list(boot_ci_containers(lac)),
    .groups = "drop"
  ) %>%
  mutate(lo = map_dbl(ci, "lo"), hi = map_dbl(ci, "hi")) %>%
  select(-ci) %>%
  mutate(treatment = factor(treatment, levels = c("Every Second", "Every Fourth")))

# Draw the two-day cycle twice so it spans the same four days as the four-day cycle
# (Reviewer 1); days 3 and 4 repeat days 1 and 2.
fig3_plot <- bind_rows(fig3_summ,
                       fig3_summ %>% filter(treatment == "Every Second") %>% mutate(cycle_day = cycle_day + 2L))

p3 <- ggplot(fig3_plot, aes(cycle_day, est, color = treatment)) +
  geom_line(linewidth = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08) +
  geom_point(aes(shape = treatment, fill = treatment), size = 2.6, stroke = 0.7) +
  scale_color_manual(values = cyc_pal, name = "Schedule") +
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
  summarize(lac = sum(count) / sum(n_alive), .groups = "drop") %>%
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

p4 <- ggplot(ts, aes(day, lac, color = treatment)) +
  geom_line(data = waves, aes(day, wave), color = "grey70",
            linewidth = 0.4, linetype = "dashed", inherit.aes = FALSE) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(shape = treatment, fill = treatment), size = 1.7, stroke = 0.35) +
  facet_grid(rows = vars(treatment)) +
  scale_color_manual(values = pal, guide = "none") +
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

p5 <- ggplot(km_plot, aes(time, surv_plot, color = treatment)) +
  geom_step(linewidth = 0.8, direction = "hv") +
  scale_color_manual(values = pal, name = "Treatment") +
  scale_x_continuous(limits = c(0, 35), breaks = seq(0, 35, 7)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Day", y = "Proportion surviving") +
  base_theme
save_fig(p5, "fig-5-survival", width = 5.5, height = 3.9)

# =============================================================================
# FIGURE 6 : Trial-2 growth rate  vs second-trial schedule, colored by
#            first-trial schedule. Hollow dots, dodged, bootstrapped CI.
# =============================================================================
g2 <- read_csv(file.path(clean_dir, "growth_trial2.csv"), show_col_types = FALSE)

slopes2 <- g2 %>%
  group_by(trial1_trt, trial2_trt, container) %>%
  summarize(slope = coef(lm(pdsa ~ day))[["day"]], .groups = "drop") %>%
  mutate(
    trial1_trt = factor(trial1_trt, levels = trt_levels),
    trial2_trt = factor(trial2_trt, levels = trt_levels)
  )

fig6_summ <- slopes2 %>%
  group_by(trial1_trt, trial2_trt) %>%
  summarize(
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
p6 <- ggplot(fig6_summ, aes(trial2_trt, est, color = trial1_trt, group = trial1_trt)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, position = dodge) +
  geom_point(aes(shape = trial1_trt, fill = trial1_trt), size = 2.6, stroke = 0.7,
             position = dodge) +
  scale_color_manual(values = pal, name = "First-trial schedule",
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
  summarize(mean_daily = mean(lac), min_daily = min(lac), max_daily = max(lac),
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

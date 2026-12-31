# =============================================================================
# WCB2026_Stats.R
#
# Statistical analysis and figures for the high-heel intervention study
# (WCB 2026). Participants were classified as high-heel Users or Nonusers and
# tested before (Pre) and after (Post) the intervention period. At each visit
# Achilles tendon (AT) mechanics were measured while walking in flat shoes
# (Flats) and in high heels (Heels).
#
# Research questions
#   Q1. Did AT stiffness change from Pre to Post within each group, and did the
#       change differ between Users and Nonusers?
#   Q2. Did walking in heels change the impact and push-off peaks of the
#       ground reaction force (GRF), effective
#       mechanical advantage (EMA), peak AT force, peak AT strain, mean AT
#       strain, AT strain impulse, and the same three measures as AT
#       displacement (mm) relative to flats?
#   Q3. Did the change in AT stiffness scale with daily steps in heels
#       (dose-response)?
#   Q4. Did preferred walking speed differ between heels and flats, did it
#       change in heels from Pre to Post, and did it differ from the 1.3 m/s
#       speed of the walking trials?
#
# Statistical approach
#   * Baseline characteristics are reported for every participant and by
#     group, with Users - Nonusers permutation tests (Fisher's exact for sex).
#   * Q1 primary inference: two-sided permutation test on the difference in
#     mean Pre to Post change between Users and Nonusers (group labels
#     reassigned without replacement).
#   * Q1 within-group changes are reported descriptively (mean, 95% t-based
#     CI, number of participants who increased). With 4 participants per group
#     a sign-flip test has only 2^4 = 16 sign combinations, so the smallest
#     attainable two-sided P is 2/16 = 0.125 and the test cannot reach
#     significance. Its P value is still computed and shown alongside min_p.
#   * Q2 (paired heels vs flats): two-sided sign-flip permutation test on the
#     mean of the per-participant differences (H0: mean difference = 0).
#   * Permutation null distributions are enumerated exactly (every sign
#     combination or group assignment) when that is feasible, which is the case
#     for every test here; otherwise 10,000 random resamples are used.
#   * Q3: simple linear regression of the % change in stiffness on daily steps
#     in heels (primary), reported as the change per 1,000 steps/day with a
#     95% CI and tested with an exact permutation test of the slope (all 8!
#     pairings of outcomes with step counts). Supplementary: the heels - flats
#     difference in push-off peak GRF averaged across visits, reported as r
#     with a 95% CI.
#
# Inputs
#   data/analysis/participant_data_sheet_R.csv  one row per participant x timepoint
#   data/analysis/heels_flats_comp.csv          long format footwear comparison
#   data/raw/PWS (1).xlsx                       10 m walk times and preferred walking speed
#   data/processed/stance_curves.csv            mean AT strain, resultant GRF and EMA moment
#                                               arms over stance for each participant,
#                                               visit and condition (run_batch_stance_curves.m)
#
# Outputs
#   output/statistics_summary.md  every statistic below in one readable sheet
#   output/tables/ (CSV): baseline_characteristics, step_counts_by_group,
#   step_counts_group_tests,
#   permutation_tests, footwear_tests, footwear_tests_by_visit, regressions
#   output/figures/ (PDF):
#   users_vs_nonusers_stiffness_fig.pdf, flats_vs_heels_kinetics_fig.pdf,
#   users_vs_nonusers_steps_fig.pdf, flats_vs_heels_grf_ema_combined_fig.pdf,
#   flats_vs_heels_strain_stance_fig.pdf, flats_vs_heels_stance_summary_fig.pdf,
#   htd_steps_reg_fig.pdf,
#   supp_pushoff_grf_reg_fig.pdf
# =============================================================================


# 1. Setup --------------------------------------------------------------------

library(tidyverse) # data wrangling (dplyr, purrr, readr) and ggplot2
library(mosaic)    # histogram() for permutation null distributions
library(cowplot)   # plot_grid() and ggsave2() for multi-panel figures

set.seed(2026) # makes any Monte Carlo (non-exact) permutation P value reproducible

n_perm    <- 10000 # random resamples per test when exact enumeration is too large
max_exact <- 1e5   # largest null distribution that is enumerated exactly
tol       <- sqrt(.Machine$double.eps) # tolerance when comparing permuted and observed means

# Repository root, found from this script's own location (the folder above R/),
# so the script works from any working directory: RStudio (Source button or
# running lines), source(), or Rscript. If the script's location cannot be
# determined, here::here() finds the root from the working directory instead
# (it looks for GA_Tech_Heels.Rproj or .git).
find_repo_dir <- function() {
  script <- NULL
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 1) {
    script <- sub("^--file=", "", file_arg)                         # Rscript
  }
  if (is.null(script)) {
    script <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL) # source() / Source button
  }
  if (is.null(script) && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    script <- rstudioapi::getSourceEditorContext()$path              # running lines in RStudio
  }
  if (!is.null(script) && nzchar(script)) {
    return(normalizePath(file.path(dirname(script), "..")))
  }
  here::here()
}
repo_dir <- find_repo_dir()
if (!dir.exists(file.path(repo_dir, "data", "analysis"))) {
  stop("Could not find the repository folder (looked in ", repo_dir, "). ",
       "Open GA_Tech_Heels.Rproj in RStudio and run the script from there.")
}
analysis_dir  <- file.path(repo_dir, "data", "analysis")
processed_dir <- file.path(repo_dir, "data", "processed")
fig_dir       <- file.path(repo_dir, "output", "figures")
table_dir     <- file.path(repo_dir, "output", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

g <- 9.81 # gravitational acceleration (m/s^2), converts mass to body weight


# 2. Load data ----------------------------------------------------------------

# One row per participant x timepoint (Pre/Post), with flats and heels outcomes
# in separate columns
d <- read_csv(file.path(analysis_dir, "participant_data_sheet_R.csv"), show_col_types = FALSE)

# Long format footwear comparison (participant x timepoint x condition), used
# for the heels vs flats figures
heels_flats_comp <- read_csv(file.path(analysis_dir, "heels_flats_comp.csv"), show_col_types = FALSE)

# Mean stance-phase time series (0 = heel strike, 100 = toe-off, 101 points)
# for each participant x visit x condition, averaged over every stance in the
# trial: AT strain (%), resultant GRF (BW), and internal (r) and external (R)
# moment arms for EMA
stance_curves <- read_csv(file.path(processed_dir, "stance_curves.csv"), show_col_types = FALSE)


# 3. Statistical helper functions ---------------------------------------------

# Two-sided P value from a permutation null distribution. min_p is the smallest
# P value the design can produce (the share of permutations at least as extreme
# as the most extreme one), which shows when a test cannot reach significance.
perm_p <- function(perm_diff, obs_diff) {
  list(p_val = mean(abs(perm_diff) >= abs(obs_diff) - tol),
       min_p = mean(abs(perm_diff) >= max(abs(perm_diff)) - tol))
}

# Two-sided sign-flip permutation test for paired data, plus descriptive
# statistics. x holds one difference per participant (e.g. Post - Pre, or
# heels - flats). Under H0 each difference is equally likely to be positive or
# negative, so the null distribution comes from flipping the sign of each
# difference: all 2^n combinations when feasible, otherwise nperm random draws.
sign_flip_test <- function(x, mu = 0, nperm = n_perm) {
  x <- x[!is.na(x)] # drops participants missing either measurement
  n <- length(x)
  obs_diff <- mean(x) - mu
  exact <- 2^n <= max_exact
  if (exact) {
    signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), n))) # one row per sign combination
    perm_diff <- as.vector(signs %*% abs(x - mu)) / n
  } else {
    perm_diff <- replicate(nperm, mean(sample(c(-1, 1), n, replace = TRUE) * abs(x - mu)))
  }
  print(histogram(perm_diff, v = obs_diff))
  ci <- stats::t.test(x, mu = mu)$conf.int - mu # 95% CI for obs_diff (mean - mu)
  c(list(n = n, obs_diff = obs_diff, sd = sd(x), se = sd(x) / sqrt(n),
         ci_low = ci[1], ci_high = ci[2], n_positive = sum(x > mu)),
    perm_p(perm_diff, obs_diff),
    list(method = if (exact) "exact" else "Monte Carlo"))
}

# Two-sided permutation test for a difference in group means (User - Nonuser),
# plus descriptive statistics. The null distribution comes from reassigning the
# group labels without replacement (keeping group sizes): every possible
# assignment when feasible, otherwise nperm random shuffles.
group_perm_test <- function(x, group, nperm = n_perm) {
  keep <- !is.na(x)
  x <- x[keep]
  group <- group[keep]
  n <- length(x)
  n_user <- sum(group == "User")
  mean_diff <- function(user_idx) mean(x[user_idx]) - mean(x[-user_idx])
  obs_diff <- mean_diff(which(group == "User"))
  exact <- choose(n, n_user) <= max_exact
  if (exact) {
    perm_diff <- apply(combn(n, n_user), 2, mean_diff) # one column per possible User set
  } else {
    perm_diff <- replicate(nperm, mean_diff(sample(n, n_user)))
  }
  print(histogram(perm_diff, nint = 25, v = obs_diff))
  ci <- stats::t.test(x[group == "User"], x[group == "Nonuser"])$conf.int # Welch 95% CI
  pooled_sd <- sqrt((var(x[group == "User"]) + var(x[group == "Nonuser"])) / 2)
  x_user <- x[group == "User"]
  x_nonuser <- x[group == "Nonuser"]
  welch_se <- sqrt(var(x_user) / length(x_user) + var(x_nonuser) / length(x_nonuser))
  c(list(n = n, obs_diff = obs_diff, se = welch_se, pooled_sd = pooled_sd,
         ci_low = ci[1], ci_high = ci[2], cohens_d = obs_diff / pooled_sd),
    perm_p(perm_diff, obs_diff),
    list(method = if (exact) "exact" else "Monte Carlo"))
}

# Every ordering of 1..n, one per row (n! rows). Used for exact permutation
# tests of a regression slope.
all_orderings <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  smaller <- all_orderings(n - 1)
  do.call(rbind, lapply(seq_len(n), function(first) {
    cbind(first, matrix(setdiff(seq_len(n), first)[smaller], ncol = n - 1))
  }))
}

# Two-sided permutation test for a simple linear regression slope (y ~ x).
# Under H0 (no association) every pairing of the outcomes with the predictor
# values is equally likely, so the null distribution comes from reassigning the
# outcomes to participants: all n! orderings when feasible, otherwise nperm
# random shuffles. Unlike the lm() P value, it does not assume normally
# distributed residuals, which cannot be checked with this few participants.
slope_perm_test <- function(x, y, nperm = n_perm) {
  keep <- !is.na(x) & !is.na(y)
  x <- x[keep]
  y <- y[keep]
  n <- length(x)
  xc <- x - mean(x)
  slope <- function(y_perm) as.vector(y_perm %*% xc) / sum(xc^2)
  obs_slope <- slope(matrix(y, nrow = 1))
  exact <- factorial(n) <= max_exact
  if (exact) {
    perm_slope <- slope(matrix(y[all_orderings(n)], ncol = n)) # one row per ordering
  } else {
    perm_slope <- slope(t(replicate(nperm, sample(y))))
  }
  print(histogram(perm_slope, nint = 25, v = obs_slope))
  c(list(n = n, obs_slope = obs_slope),
    perm_p(perm_slope, obs_slope),
    list(method = if (exact) "exact" else "Monte Carlo"))
}

# P value label for figures (journal style, 3 decimal places)
format_p <- function(p) {
  if (p < 0.001) "P < 0.001" else paste("P =", formatC(p, digits = 3, format = "f"))
}

# Descriptive label for a within-group change: mean and 95% CI
format_change <- function(test, unit = "%") {
  f <- function(v) formatC(v, digits = 1, format = "f", flag = "+")
  paste0("Mean change ", f(test$obs_diff), unit,
         " (95% CI ", f(test$ci_low), " to ", f(test$ci_high), ")")
}


# 4. Participant baseline characteristics --------------------------------------

# One row per participant at the Pre visit. Intervention length and step counts
# describe exposure during the intervention (one value per participant).
baseline <- d |>
  filter(Time == "Pre") |>
  transmute(
    Participant              = ParticipantID,
    Group                    = Compliance,
    Sex,
    `Age (y)`                = Age,
    `Height (cm)`            = Height,
    `Mass (kg)`              = Mass,
    `BMI (kg/m^2)`           = Mass / (Height / 100)^2,
    `AT moment arm (mm)`     = ATMomentArm * 1000,
    `AT stiffness (N/mm)`    = k_lin,
    `Intervention (days)`    = InterventionDays,
    `Steps in heels per day` = HTDSteps,
    `Total steps per day`    = TotalSteps
  ) |>
  arrange(Group, Participant)

# Decimal places shown for each numeric column
baseline_digits <- c(`Age (y)` = 1, `Height (cm)` = 1, `Mass (kg)` = 1, `BMI (kg/m^2)` = 1,
                     `AT moment arm (mm)` = 0, `AT stiffness (N/mm)` = 0,
                     `Intervention (days)` = 0, `Steps in heels per day` = 0,
                     `Total steps per day` = 0)

fmt_num <- function(x, digits) {
  if_else(is.na(x), "n/a", formatC(x, digits = digits, format = "f", big.mark = ","))
}

# Standard error of the mean
se <- function(x) sd(x) / sqrt(length(x))

# Avg (SD) for a group, noting n when some participants have missing data
fmt_avg_sd <- function(x, digits) {
  n_total <- length(x)
  x <- x[!is.na(x)]
  out <- paste0(fmt_num(mean(x), digits), " (", fmt_num(sd(x), digits), ")")
  if (length(x) < n_total) paste0(out, " [n = ", length(x), "]") else out
}

summarize_baseline <- function(df, label) {
  tibble(Participant = label, Group = "",
         Sex = paste0(sum(df$Sex == "F"), " F / ", sum(df$Sex == "M"), " M"),
         !!!imap(baseline_digits, ~ fmt_avg_sd(df[[.y]], .x)))
}

# Table: individual participants, then Avg (SD) by group and overall.
baseline_table <- bind_rows(
  baseline |> mutate(across(all_of(names(baseline_digits)), ~ fmt_num(.x, baseline_digits[[cur_column()]]))) |>
    filter(Group == "Nonuser"),
  summarize_baseline(filter(baseline, Group == "Nonuser"), "Nonusers, Avg (SD)"),
  baseline |> mutate(across(all_of(names(baseline_digits)), ~ fmt_num(.x, baseline_digits[[cur_column()]]))) |>
    filter(Group == "User"),
  summarize_baseline(filter(baseline, Group == "User"), "Users, Avg (SD)"),
  summarize_baseline(baseline, "All, Avg (SD)")
)
print(baseline_table, n = Inf, width = Inf)
write_csv(baseline_table, file.path(table_dir, "baseline_characteristics.csv"))

# Users - Nonusers comparison of each baseline characteristic: exact group
# permutation test (Welch 95% CI, Cohen's d) for the numeric columns, and
# Fisher's exact test for sex. With 4 per group these tests have little power,
# so a non-significant P does not show that the groups were comparable.
baseline_group_tests <- names(baseline_digits) |>
  set_names() |>
  map(~ as_tibble(group_perm_test(baseline[[.x]], baseline$Group))) |>
  bind_rows(.id = "characteristic")
sex_counts <- table(baseline$Group, baseline$Sex)
# Smallest Fisher P possible with these margins: test every attainable table
sex_min_p <- min(map_dbl(
  max(0, sum(sex_counts[, 1]) - sum(sex_counts[2, ])):min(sum(sex_counts[1, ]), sum(sex_counts[, 1])),
  function(a) {
    r1 <- sum(sex_counts[1, ]); c1 <- sum(sex_counts[, 1]); n <- sum(sex_counts)
    fisher.test(matrix(c(a, c1 - a, r1 - a, n - r1 - c1 + a), 2))$p.value
  }
))
baseline_group_tests <- bind_rows(
  tibble(characteristic = "Sex", n = nrow(baseline),
         p_val = fisher.test(sex_counts)$p.value, min_p = sex_min_p,
         method = "Fisher's exact"),
  baseline_group_tests
)
print(baseline_group_tests, width = Inf)
write_csv(baseline_group_tests, file.path(table_dir, "baseline_group_tests.csv"))


# 5. Q1: Pre to Post change in AT stiffness ------------------------------------

# One row per participant: group, plus % change from Pre to Post in linear AT
# stiffness (k_lin)
diff_data <- d |>
  group_by(ParticipantID) |>
  summarize(
    compliance = Compliance[Time == "Pre"],
    k_lin      = (k_lin[Time == "Post"] - k_lin[Time == "Pre"]) / k_lin[Time == "Pre"] * 100
  )

users    <- filter(diff_data, compliance == "User")
nonusers <- filter(diff_data, compliance == "Nonuser")

# Baseline imbalance: Users started with lower stiffness than Nonusers (mean
# 239 vs 286 N/mm in the current data; see baseline_table). Because the change
# is expressed as % of the Pre value, a lower starting stiffness gives a larger
# % change for the same absolute change, and participants who start low tend
# to measure higher on retest (regression to the mean). Either could
# contribute to the larger increase in Users. The overlap is wide (SE15, a
# Nonuser, had the lowest baseline at 160 N/mm), and with 4 per group the
# design cannot adjust for baseline (e.g. ANCOVA), so this is a limitation to
# report rather than something the analysis corrects.

# Primary test for Q1: did the Pre to Post change differ between Users and
# Nonusers? Nonusers act as the control group.
stiffness_group_test <- group_perm_test(diff_data$k_lin, diff_data$compliance)

# Within-group changes, reported descriptively (mean, 95% CI, n increased).
# With n = 4 per group the sign-flip P cannot fall below 0.125 (see min_p), so
# these P values are not used for inference.
stiffness_user_test    <- sign_flip_test(users$k_lin)
stiffness_nonuser_test <- sign_flip_test(nonusers$k_lin)

# Secondary: Pre to Post change in AT slack length (ATLength, mm), tested the
# same way as stiffness: Users vs Nonusers by group permutation, and within
# each group by sign flip (descriptive, min. attainable P = 0.125). The change
# is analyzed in mm rather than %, since baselines are similar in both groups.
# Slack length does not enter the stiffness calculation (k_lin is force over
# elongation), but it is the reference length for strain, so a change in it
# affects comparisons of strain between visits.
slack_data <- d |>
  group_by(ParticipantID) |>
  summarize(
    compliance = Compliance[Time == "Pre"],
    slack_pre  = ATLength[Time == "Pre"],
    slack_post = ATLength[Time == "Post"],
    slack_change = slack_post - slack_pre # mm
  )
slack_group_test   <- group_perm_test(slack_data$slack_change, slack_data$compliance)
slack_user_test    <- sign_flip_test(filter(slack_data, compliance == "User")$slack_change)
slack_nonuser_test <- sign_flip_test(filter(slack_data, compliance == "Nonuser")$slack_change)


# 6. Q2: Heels vs flats loading and strain -------------------------------------

# Heels - flats difference for each participant at each timepoint
footwear_diff_by_time <- d |>
  transmute(
    ParticipantID, Time,
    impact_Fr_diff      = (heels_impact_Fr - flats_impact_Fr) / (Mass * g),   # body weights (BW), first-half GRF peak
    pushoff_Fr_diff     = (heels_pushoff_Fr - flats_pushoff_Fr) / (Mass * g), # BW, second-half GRF peak
    EMA_pushoff_diff    = heels_EMA_pushoff - flats_EMA_pushoff,         # EMA at push-off GRF peak
    peak_Fmtu_diff      = (heels_peak_Fmtu - flats_peak_Fmtu) / (Mass * g), # BW
    peak_strain_diff    = heels_peak_strain - flats_peak_strain,         # % strain
    mean_strain_diff    = heels_mean_strain - flats_mean_strain,         # % strain
    strain_impulse_diff = heels_strain_impulse - flats_strain_impulse,   # % strain * s
    # AT displacement (elongation, mm) = strain * slack length (ATLength) / 100,
    # i.e. force / stiffness, so it does not depend on the slack length
    peak_disp_diff      = (heels_peak_strain - flats_peak_strain) * ATLength / 100,       # mm
    mean_disp_diff      = (heels_mean_strain - flats_mean_strain) * ATLength / 100,       # mm
    disp_impulse_diff   = (heels_strain_impulse - flats_strain_impulse) * ATLength / 100  # mm * s
  )

# Primary analysis: one heels - flats difference per participant (one value per
# person, as in Q1), averaged across the timepoints that have both conditions
footwear_diff <- footwear_diff_by_time |>
  group_by(ParticipantID) |>
  summarize(across(ends_with("_diff"), ~ mean(.x, na.rm = TRUE)))

impact_GRF_test     <- sign_flip_test(footwear_diff$impact_Fr_diff)
pushoff_GRF_test    <- sign_flip_test(footwear_diff$pushoff_Fr_diff)
EMA_test            <- sign_flip_test(footwear_diff$EMA_pushoff_diff)
peak_Fmtu_test      <- sign_flip_test(footwear_diff$peak_Fmtu_diff)
strain_impulse_test <- sign_flip_test(footwear_diff$strain_impulse_diff)
peak_strain_test    <- sign_flip_test(footwear_diff$peak_strain_diff)
mean_strain_test    <- sign_flip_test(footwear_diff$mean_strain_diff)
peak_disp_test      <- sign_flip_test(footwear_diff$peak_disp_diff)
mean_disp_test      <- sign_flip_test(footwear_diff$mean_disp_diff)
disp_impulse_test   <- sign_flip_test(footwear_diff$disp_impulse_diff)

# Robustness: repeat each test within the Pre and Post visits separately, to
# check that the footwear effect appears at both visits and is not driven by
# one of them. Fewer participants have Pre data (n = 5), so min_p is larger.
footwear_by_time <- footwear_diff_by_time |>
  pivot_longer(ends_with("_diff"), names_to = "measure", values_to = "diff") |>
  group_by(measure, Time) |>
  summarize(as_tibble(sign_flip_test(diff)), .groups = "drop") |>
  arrange(measure, desc(Time))
print(footwear_by_time, width = Inf)


# 7. Summary of permutation tests ----------------------------------------------

# obs_diff units: % change for stiffness (Pre to Post); mm for slack length
# (Pre to Post); BW (GRF, AT force),
# unitless (EMA), % strain, and % strain * s for the heels - flats comparisons. ci_low / ci_high give the
# 95% CI for obs_diff. role marks which P values are used for inference.
perm_results <- list(
  "Stiffness change, Users - Nonusers" = stiffness_group_test,
  "Stiffness change, Users"            = stiffness_user_test,
  "Stiffness change, Nonusers"         = stiffness_nonuser_test,
  "Slack length change, Users - Nonusers" = slack_group_test,
  "Slack length change, Users"         = slack_user_test,
  "Slack length change, Nonusers"      = slack_nonuser_test,
  "Impact peak GRF, heels - flats"     = impact_GRF_test,
  "Push-off peak GRF, heels - flats"   = pushoff_GRF_test,
  "EMA at push-off GRF peak, heels - flats" = EMA_test,
  "Peak AT force, heels - flats"       = peak_Fmtu_test,
  "Strain impulse, heels - flats"      = strain_impulse_test,
  "Peak strain, heels - flats"         = peak_strain_test,
  "Mean strain, heels - flats"         = mean_strain_test,
  "Peak displacement, heels - flats"   = peak_disp_test,
  "Mean displacement, heels - flats"   = mean_disp_test,
  "Displacement impulse, heels - flats" = disp_impulse_test
) |>
  map(as_tibble) |>
  bind_rows(.id = "test") |>
  mutate(role = case_when(str_detect(test, ", (Users|Nonusers)$") ~ "descriptive",
                          str_detect(test, "^Slack length") ~ "secondary",
                          TRUE ~ "inferential")) |>
  select(test, role, n, obs_diff, sd, se, pooled_sd, ci_low, ci_high, n_positive, cohens_d, p_val, min_p, method)
print(perm_results, width = Inf)


# 8. Q3: Predictors of the change in AT stiffness -----------------------------

# Primary predictor: daily steps in high heels, the dose of the intervention.
# Combined with Q2 (strain was lower in heels than flats in every participant),
# this tests whether heel use was associated with stiffening even though it
# lowered AT strain per step.
# Supplementary predictor: heels - flats difference in push-off peak GRF (BW),
# the GRF peak at which AT force is highest, averaged across the Pre and Post
# visits (the same per-participant values as the Q2 test, footwear_diff).
# Reported as r with a 95% CI only. See the limitations listed with
# pushoff_grf_reg_fig in section 10 before interpreting it.
# Not analyzed: heels - flats differences in AT strain. Nonusers did not wear
# heels consistently, so a regression of stiffening on strain across all
# participants mixes exposed and unexposed tendons and is not interpretable;
# the strain finding is the Q2 heels vs flats comparison instead.
#
# Steps in heels are expressed in thousands of steps per day, so the slope is
# the % change in stiffness per additional 1,000 steps/day in heels, sustained
# over the intervention (89-111 days). It is not the change per 1,000 steps in
# total. Rescaling changes only the slope's units: r and P are unaffected.
predictor_data <- d |>
  filter(Time == "Post") |> # step counts are identical on Pre and Post rows
  select(ParticipantID, htd_steps = HTDSteps) |>
  mutate(htd_steps = htd_steps / 1000) |> # thousands of steps/day
  left_join(select(footwear_diff, ParticipantID, pushoff_Fr_diff), by = "ParticipantID")

reg_data <- left_join(diff_data, predictor_data, by = "ParticipantID")

# One simple linear regression per predictor: % change in stiffness ~ predictor
primary_predictor        <- "htd_steps"
supplementary_predictors <- "pushoff_Fr_diff"

reg_models <- c(primary_predictor, supplementary_predictors) |>
  set_names() |>
  map(~ lm(reformulate(.x, response = "k_lin"), data = reg_data))

# For every predictor: slope with its SE and 95% CI (t-based, from confint()),
# and r with its SE (sqrt((1 - r^2) / (n - 2))) and 95% CI (Fisher z). p_val is
# the lm() P value.
reg_results <- reg_models |>
  map(function(m) {
    s <- summary(m)
    slope_ci <- confint(m)[2, ]
    r_ci <- stats::cor.test(m$model[[2]], m$model[[1]])$conf.int
    r <- sign(coef(m)[[2]]) * sqrt(s$r.squared)
    tibble(n = nobs(m), slope = coef(m)[[2]], slope_se = coef(s)[2, 2],
           slope_ci_low = slope_ci[[1]], slope_ci_high = slope_ci[[2]],
           r = r, r_se = sqrt((1 - r^2) / (nobs(m) - 2)),
           r_ci_low = r_ci[1], r_ci_high = r_ci[2],
           r_squared = s$r.squared, p_val = coef(s)[2, 4])
  }) |>
  bind_rows(.id = "predictor") |>
  mutate(role = if_else(predictor == primary_predictor, "primary", "supplementary"), .after = predictor)

# Primary inference for Q3: exact permutation test of the steps-in-heels slope
# (8! = 40,320 orderings), consistent with the permutation tests in Q1 and Q2.
# This is the P value reported in the figure. The supplementary predictor is
# descriptive (r with a 95% CI), so it is not tested.
htd_slope_test <- slope_perm_test(reg_data$htd_steps, reg_data$k_lin)
reg_results <- reg_results |>
  mutate(perm_p_val = if_else(role == "primary", htd_slope_test$p_val, NA_real_),
         perm_min_p = if_else(role == "primary", htd_slope_test$min_p, NA_real_))
print(reg_results, width = Inf)


# 8b. Q4: Preferred walking speed (PWS) ----------------------------------------

# data/raw/PWS (1).xlsx: time (s) to walk 10 m, three trials per footwear
# condition (Flats, Experimental = heels) at the first (Pre), middle (Mid) and
# final (Post) lab sessions. Rows 4-18 hold the trial times; rows 21-35 hold the
# speed (m/s) from the average of the three trials. A 0 time means the session
# was not done. Only the 8 participants in this analysis are used.
pws_file <- file.path(repo_dir, "data", "raw", "PWS (1).xlsx")
pws_sheet <- readxl::read_excel(pws_file, col_names = FALSE, .name_repair = "minimal") |>
  as.data.frame()
pws_cols <- tibble(Condition = rep(c("Flats", "Heels"), each = 3),
                   Session = rep(c("Pre", "Mid", "Post"), 2),
                   col = c(2, 5, 8, 12, 15, 18)) # first column of each block
pws <- pmap(pws_cols, function(Condition, Session, col) {
  times <- as.matrix(pws_sheet[4:18, col:(col + 2)]) |> apply(2, as.numeric)
  times[times == 0] <- NA
  tibble(ParticipantID = as.character(pws_sheet[21:35, 1]),
         id_check = as.character(pws_sheet[4:18, 1]),
         Condition, Session,
         speed = as.numeric(pws_sheet[21:35, col]),
         speed_from_times = 10 / rowMeans(times))
}) |>
  bind_rows()
# The averaged rows must match the trial rows (same participant order and
# speed = 10 m / mean trial time)
stopifnot(all(pws$ParticipantID == pws$id_check),
          all(is.na(pws$speed) == is.na(pws$speed_from_times)),
          all(abs(pws$speed - pws$speed_from_times) < 1e-9, na.rm = TRUE))
pws <- pws |>
  select(ParticipantID, Condition, Session, speed) |>
  inner_join(distinct(d, ParticipantID, Compliance), by = "ParticipantID") |>
  mutate(Session = factor(Session, levels = c("Pre", "Mid", "Post")))
stopifnot(n_distinct(pws$ParticipantID) == n_distinct(d$ParticipantID))
write_csv(pws, file.path(table_dir, "preferred_walking_speed.csv"))

pws_wide <- pws |>
  pivot_wider(names_from = Condition, values_from = speed)

# (a) Heels vs flats: sign-flip test on each participant's heels - flats
# difference, averaged across the sessions with both conditions, and within
# each session separately
pws_footwear_rows <- c(list(`All sessions` = pws_wide |>
                              filter(!is.na(Heels), !is.na(Flats)) |>
                              group_by(ParticipantID) |>
                              summarize(Flats = mean(Flats), Heels = mean(Heels))),
                       split(filter(pws_wide, !is.na(Heels), !is.na(Flats)),
                             pws_wide$Session[!is.na(pws_wide$Heels) & !is.na(pws_wide$Flats)]))
pws_footwear_tests <- imap(pws_footwear_rows, function(df, name) {
  t <- sign_flip_test(df$Heels - df$Flats)
  tibble(Sessions = name, n = t$n, flats_mean = mean(df$Flats), flats_sd = sd(df$Flats),
         heels_mean = mean(df$Heels), heels_sd = sd(df$Heels),
         diff = t$obs_diff, diff_sd = t$sd, ci_low = t$ci_low, ci_high = t$ci_high,
         n_positive = t$n_positive, p_val = t$p_val, min_p = t$min_p)
}) |>
  bind_rows()

# (b) Heels PWS, Pre vs Post: sign-flip test on Post - Pre, all participants
# (inferential) and within each group (descriptive, min. attainable P = 0.125)
pws_heels_prepost <- pws |>
  filter(Condition == "Heels", Session %in% c("Pre", "Post")) |>
  pivot_wider(id_cols = c(ParticipantID, Compliance), names_from = Session, values_from = speed) |>
  filter(!is.na(Pre), !is.na(Post))
pws_prepost_tests <- list(
  `All participants` = pws_heels_prepost,
  Users = filter(pws_heels_prepost, Compliance == "User"),
  Nonusers = filter(pws_heels_prepost, Compliance == "Nonuser")
) |>
  imap(function(df, name) {
    t <- sign_flip_test(df$Post - df$Pre)
    tibble(Comparison = name, n = t$n, pre_mean = mean(df$Pre), pre_sd = sd(df$Pre),
           post_mean = mean(df$Post), post_sd = sd(df$Post),
           diff = t$obs_diff, diff_sd = t$sd, ci_low = t$ci_low, ci_high = t$ci_high,
           n_positive = t$n_positive, p_val = t$p_val, min_p = t$min_p)
  }) |>
  bind_rows()

# (c) PWS vs the 1.3 m/s speed of the walking trials: sign-flip test of each
# participant's PWS - 1.3, using the average across sessions and each session
pws_vs_trial <- pws |>
  filter(!is.na(speed)) |>
  group_by(Condition, ParticipantID) |>
  summarize(speed = mean(speed), .groups = "drop") |>
  mutate(Session = "All sessions") |>
  bind_rows(filter(pws, !is.na(speed)) |> mutate(Session = as.character(Session))) |>
  mutate(Session = factor(Session, levels = c("All sessions", "Pre", "Mid", "Post"))) |>
  group_by(Condition, Session) |>
  summarize({
    t <- sign_flip_test(speed, mu = 1.3)
    tibble(n = t$n, mean = mean(speed), sd = t$sd, diff = t$obs_diff,
           ci_low = t$ci_low, ci_high = t$ci_high,
           n_above = t$n_positive, p_val = t$p_val, min_p = t$min_p)
  }, .groups = "drop")

print(pws_footwear_tests, width = Inf)
print(pws_prepost_tests, width = Inf)
print(pws_vs_trial, width = Inf)
write_csv(bind_rows(
  mutate(pws_footwear_tests, test = "Heels - flats", .before = 1),
  mutate(pws_prepost_tests, test = "Heels Post - Pre", .before = 1),
  mutate(pws_vs_trial, test = "PWS - 1.3 m/s", .before = 1)
), file.path(table_dir, "preferred_walking_speed_tests.csv"))


# 9. Figure styling -----------------------------------------------------------

col_light <- "#FFCC99" # Pre / Flats / Nonusers; time series lines in this color are dashed
col_dark  <- "#CC6600" # Post / Heels / Users

# Okabe-Ito colorblind-safe palette, one fixed color per participant so each
# participant has the same color in every figure
all_ids <- sort(unique(c(d$ParticipantID, heels_flats_comp$ParticipantID)))
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2",
               "#F0E442", "#D55E00", "#CC79A7", "#000000")
stopifnot(length(all_ids) <= length(okabe_ito))
participant_colors <- setNames(okabe_ito[seq_along(all_ids)], all_ids)
participant_color_scale <- scale_color_manual(values = participant_colors, name = "Participant")

# Shared base theme: white background, no grid, black axes, inward ticks
theme_wcb <- function() {
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line        = element_line(color = "black", linewidth = 0.5),
    axis.ticks.length = unit(-4, "pt"),
    plot.title       = element_text(hjust = 0.5),
    plot.subtitle    = element_text(hjust = 0.5),
    legend.position  = "none"
  )
}

# Box plot of two paired conditions with each participant's values joined by a
# line. data needs box_x (1.5 / 2.5, box centers) and x_num (1.7 / 2.3, points)
# point_size and line_width default to the poster sizes; journal figures pass
# jap_point_size and jap_line_width. outlier_size is the size of the box plot
# outlier points (ggplot's default, 1.5, unless given).
paired_box_fig <- function(data, y, line_group, x_labels, title, subtitle, y_label, y_limits,
                           point_size = 3, line_width = 0.5, outlier_size = 1.5) {
  # ylim() silently drops values outside the limits (and changes the box
  # statistics), so stop if any data point would be hidden
  y_values <- pull(data, {{ y }})
  if (any(y_values < y_limits[1] | y_values > y_limits[2], na.rm = TRUE)) {
    stop(sprintf("%s: data range %.2f to %.2f is outside y_limits %.2f to %.2f",
                 title, min(y_values, na.rm = TRUE), max(y_values, na.rm = TRUE),
                 y_limits[1], y_limits[2]))
  }
  ggplot(data, aes(x = box_x, y = {{ y }})) +
    geom_boxplot(aes(group = box_x, fill = factor(box_x)), width = 0.18, color = "black",
                 linewidth = line_width, whisker.linewidth = line_width, staplewidth = 0.5,
                 outlier.size = outlier_size) +
    geom_point(aes(x = x_num, color = ParticipantID), size = point_size) +
    geom_line(aes(x = x_num, group = {{ line_group }}, color = ParticipantID),
              linewidth = line_width) +
    scale_x_continuous(breaks = c(1.5, 2.5), labels = x_labels, limits = c(1.3, 2.7)) +
    scale_fill_manual(values = c("1.5" = col_light, "2.5" = col_dark)) +
    participant_color_scale +
    ylim(y_limits) +
    labs(title = title, subtitle = subtitle, y = y_label) +
    theme_wcb()
}

# Scatter plot of % change in stiffness against one predictor, with the least
# squares line. The subtitle gives the slope per 1,000 steps/day with its 95% CI,
# r and the permutation P for the primary predictor, and r with its 95% CI for
# supplementary predictors (see section 8)
reg_fig <- function(predictor, x_label, x_scale, title = NULL, axis_title_size = 26,
                    point_size = 6, point_alpha = 0.7, line_width = 1,
                    line_color = col_dark) {
  res <- filter(reg_results, .data$predictor == !!predictor)
  f <- function(v) formatC(v, digits = 2, format = "f")
  f1 <- function(v) formatC(v, digits = 1, format = "f", flag = "+")
  subtitle <- if (res$role == "primary") {
    paste0(f1(res$slope), "% per 1,000 steps/day (95% CI ", f1(res$slope_ci_low),
           " to ", f1(res$slope_ci_high), ")\n",
           "r = ", f(res$r), ", ", format_p(res$perm_p_val))
  } else {
    paste0("r = ", f(res$r), " (95% CI ", f(res$r_ci_low), " to ", f(res$r_ci_high), ")")
  }
  ggplot(reg_data, aes(x = .data[[predictor]], y = k_lin, color = ParticipantID)) +
    geom_point(size = point_size, alpha = point_alpha) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = line_color,
                linewidth = line_width, fullrange = TRUE) +
    x_scale +
    scale_y_continuous(breaks = seq(-40, 40, by = 10)) +
    coord_cartesian(ylim = c(-25, 35)) +
    participant_color_scale +
    labs(
      title = title,
      subtitle = subtitle,
      x = x_label,
      y = expression(paste(Delta, "Tendon Stiffness (%)"))
    ) +
    theme_wcb() +
    theme(
      plot.title    = element_text(size = 30),
      plot.subtitle = element_text(size = 20),
      axis.title.y  = element_text(color = "black", size = axis_title_size),
      axis.title.x  = element_text(color = "black", size = axis_title_size, margin = margin(t = 10)),
      axis.ticks    = element_line(color = "black", linewidth = 0.4),
      axis.text.x   = element_text(color = "black", size = 18, margin = margin(t = 10)),
      axis.text.y   = element_text(color = "black", size = 18, margin = margin(r = 10))
    )
}

# Journal of Applied Physiology figures, at final print size. APS limits:
# <= 3.5 in wide for one column, 4-5 in for 1.5 columns, 6-7.15 in full width,
# and 9 in maximum depth; recommended fonts include Helvetica (R's default PDF
# font). APS gives no minimum lettering size, so text follows the common 8 pt
# minimum at final size: 8 pt axis titles and tick labels and 10 pt bold panel
# letters, with no panel titles (each panel is named by its letter and axis
# titles; statistics go in the legend). Line widths and point sizes are scaled
# down to match.
jap_width      <- 3.5 # in, single column
jap_width_mid  <- 5   # in, 1.5 columns: same 8 pt text, so the plots are larger relative to it
jap_point_size <- 1.2
jap_line_width <- 0.3
# Asterisk marking a significant comparison, centered over a bar with its
# bottom at y (just above the error bar)
star_layer <- function(x, y) {
  annotate("text", x = x, y = y, label = "*", size = 12 / .pt, vjust = 0.2, fontface = "bold")
}
theme_jap <- theme(
  text         = element_text(family = "Helvetica", color = "black"),
  axis.title.x = element_text(size = 8, margin = margin(t = 3)),
  axis.title.y = element_text(size = 8, margin = margin(r = 3)),
  axis.text    = element_text(size = 8, color = "black"),
  axis.text.x  = element_text(size = 8, color = "black", margin = margin(t = 4)),
  axis.text.y  = element_text(size = 8, color = "black", margin = margin(r = 2)),
  axis.line    = element_line(color = "black", linewidth = jap_line_width),
  axis.ticks   = element_line(color = "black", linewidth = jap_line_width),
  axis.ticks.length = unit(-2, "pt"),
  # transparent so the panels sit on the combined figure's single white
  # background: separate white panel backgrounds can leave thin gray seams
  # between panels in some PDF viewers
  plot.background = element_blank(),
  plot.margin  = margin(14, 6, 4, 4), # top margin leaves room for the panel letters
  aspect.ratio = 1                    # square plotting areas, for compact figures
)

# Combine journal panels on one white background, labeled A, B, ...
# (further arguments, e.g. rel_heights, go to plot_grid)
jap_combine <- function(plots, ncol, ...) {
  ggdraw() +
    draw_plot(plot_grid(plotlist = plots, ncol = ncol,
                        labels = LETTERS[seq_along(plots)], label_size = 10,
                        label_fontfamily = "Helvetica", align = "hv", axis = "tblr", ...)) +
    theme(plot.background = element_rect(fill = "white", color = NA))
}

# Save a figure to fig_dir at a fixed size so output does not depend on the
# size of the RStudio plot panel
save_fig <- function(plot, filename, width, height) {
  ggsave2(filename, plot = plot, path = fig_dir, width = width, height = height, units = "in")
}


# 10. Figure: Q3 regressions --------------------------------------------------
# Built first because the HTD steps panel is reused in the stiffness figure

# Primary predictor: daily steps in heels (dose-response)
htd_steps_reg_fig <- reg_fig(
  "htd_steps", "Steps in High Heels per Day",
  # predictor is in thousands of steps/day; axis labels show steps/day
  scale_x_continuous(breaks = 0:4, limits = c(0, 4),
                     labels = scales::label_comma(scale = 1000)),
  title = "Steps in Heels"
)
htd_steps_reg_fig
save_fig(htd_steps_reg_fig, "htd_steps_reg_fig.pdf", width = 11.24, height = 7.86)

# Supplementary: heels - flats difference in push-off peak GRF, averaged across
# the Pre and Post visits.
#
# Limitations for interpretation (state these in the figure legend):
#   1. Nonusers did not wear heels consistently, so their heels - flats GRF
#      difference was measured in the lab but was not a load their tendons
#      received during the intervention. Nonusers are 4 of the 7 points, and
#      two of them (GP04, RL10) combine the largest decreases in push-off GRF
#      in heels with the largest stiffness losses (about -15%). GP04 in
#      particular (about -0.15 BW, three times any other participant) pulls the
#      slope positive. The correlation may therefore reflect the group
#      difference and one participant rather than an effect of GRF.
#   2. Only 3 Users have GRF data (DF07 has none), too few to assess the
#      relationship within the participants who actually wore heels.
#   3. Values are not equally precise: 5 participants are averaged over two
#      visits, while BO11 and GJ03 have only Post data.
#   4. GRF is the external load, not the tendon load. The push-off peak is
#      closer to the time of peak AT force than the impact peak, but AT force
#      also depends on the GRF moment arm, which heels shortened (EMA was
#      higher in heels, Q2).
#   5. Lab walking trials do not capture daily loading (number of steps in
#      heels), and with n = 7 the 95% CI for r is wide and includes zero. The
#      figure is descriptive: it is not a test, and it does not show causation.
pushoff_grf_reg_fig <- reg_fig(
  "pushoff_Fr_diff",
  expression(paste(Delta, "Push-off Peak GRF (Heels - Flats) (BW)")),
  scale_x_continuous(breaks = seq(-0.20, 0.05, by = 0.05), limits = c(-0.20, 0.05)),
  title = "Push-off Peak GRF"
)
pushoff_grf_reg_fig
save_fig(pushoff_grf_reg_fig, "supp_pushoff_grf_reg_fig.pdf", width = 11.24, height = 7.86)


# 11. Figure: Q1 AT stiffness, Users vs Nonusers -------------------------------

# Point (x_num) and bar (box_x) x positions for the Pre / Post figures; points
# sit just inside the bars so they do not overlap them
pre_post_positions <- function(data) {
  mutate(data,
         x_num = if_else(Time == "Pre", 1.75, 2.25),
         box_x = if_else(Time == "Pre", 1.5, 2.5))
}

# Journal of Applied Physiology format (see theme_jap): one column wide, with
# short panel titles but no statistics on the panels. Panels: A, Users Pre vs
# Post; B, Nonusers Pre vs Post; C, % change by group; D, % change vs steps in
# heels. Bars are group means and error bars are SE (mean_se); points are
# individual participants. The statistics (within-group mean change and 95% CI,
# between-group P, slope, r and P) go in the legend; they are in
# output/statistics_summary.md (Tables 3 and 7).

# Panel titles at 9 pt, with a smaller top margin than theme_jap because the
# panel letters sit beside the title
theme_jap_titled <- theme(
  plot.title  = element_text(size = 9, hjust = 0.5, margin = margin(b = 3)),
  plot.margin = margin(2, 2, 0, 4) # small margins (left margin keeps the y-axis titles clear of the panel letters) keep the panels close together
)

# Bar = mean, error bar = SE, at bar_x; points (and lines, if line_group is
# given) at point_x. bar_width is in x-axis units, so panels whose x-axis
# spans a different range pass a matching width.
mean_se_layers <- function(bar_x, point_x, line_group = NULL, bar_width = 0.32) {
  list(
    stat_summary(aes(x = {{ bar_x }}, group = {{ bar_x }}, fill = factor({{ bar_x }})),
                 fun = mean, geom = "bar", width = bar_width, color = "black",
                 linewidth = jap_line_width),
    stat_summary(aes(x = {{ bar_x }}, group = {{ bar_x }}), fun.data = mean_se,
                 geom = "errorbar", width = bar_width / 2, color = "black", linewidth = jap_line_width),
    if (!is.null(line_group)) {
      geom_line(aes(x = {{ point_x }}, group = .data[[line_group]], color = ParticipantID),
                linewidth = jap_line_width)
    },
    geom_point(aes(x = {{ point_x }}, color = ParticipantID), size = jap_point_size)
  )
}

# Pre vs Post stiffness for one group: mean +/- SE bars, with each
# participant's Pre and Post values joined by a line
stiffness_bar_panel <- function(group, title) {
  d |>
    filter(Compliance == group) |>
    pre_post_positions() |>
    ggplot(aes(y = k_lin)) +
    mean_se_layers(box_x, x_num, line_group = "ParticipantID") +
    scale_x_continuous(breaks = c(1.5, 2.5), labels = c("Pre", "Post"), limits = c(1.2, 2.8)) +
    scale_y_continuous(limits = c(0, 420), breaks = seq(0, 400, by = 100),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_fill_manual(values = c("1.5" = col_light, "2.5" = col_dark)) +
    participant_color_scale +
    labs(title = title, x = NULL, y = "Tendon Stiffness (N/mm)") + # tick labels name the timepoints
    theme_wcb() +
    theme_jap +
    theme_jap_titled
}
stiffness_users_fig    <- stiffness_bar_panel("User", "Users")
stiffness_nonusers_fig <- stiffness_bar_panel("Nonuser", "Nonusers")

# % change in stiffness by group: mean +/- SE bars and individual participants;
# dashed line = no change
stiffness_diff_fig <- diff_data |>
  mutate(x_num = if_else(compliance == "Nonuser", 1.15, 1.35),
         box_x = if_else(compliance == "Nonuser", 1, 1.5)) |>
  ggplot(aes(y = k_lin)) +
  geom_hline(yintercept = 0, color = "black", linewidth = jap_line_width, linetype = "dashed") +
  mean_se_layers(box_x, x_num, bar_width = 0.18) + # narrower x range than panels A-B
  scale_x_continuous(breaks = c(1, 1.5), labels = c("Nonusers", "Users"), limits = c(0.8, 1.7)) +
  scale_fill_manual(values = c("1" = col_light, "1.5" = col_dark)) +
  participant_color_scale +
  scale_y_continuous(limits = c(-20, 35), breaks = seq(-20, 30, by = 10)) +
  labs(title = "Between Groups", x = NULL, # tick labels name the groups
       y = expression(paste(Delta, "Tendon Stiffness (%)"))) +
  theme_wcb() +
  theme_jap +
  theme_jap_titled

# % change vs steps in heels; the standalone htd_steps_reg_fig (section 10)
# keeps its poster sizes and statistics
# (shorter x-axis title and fewer x breaks so they fit the half-column panel)
stiffness_steps_fig <- reg_fig(
  "htd_steps", "Steps in Heels per Day",
  scale_x_continuous(breaks = c(0, 2, 4), limits = c(0, 4), labels = scales::label_comma(scale = 1000)),
  # opaque points: transparent ones show a darker ring where fill and border overlap
  point_size = jap_point_size, point_alpha = 1, line_width = 0.5, line_color = "black"
) +
  labs(title = "Steps in Heels", subtitle = NULL) +
  theme_jap +
  theme_jap_titled +
  theme(plot.margin = margin(2, 12, 2, 4)) # room for the last x tick label and the x-axis title

# Square figure: panels fill their cells instead of being square. Panels are
# aligned by column (left and right edges) only: aligning top and bottom
# edges across all four panels would give the top row the same bottom space
# as panel D's x-axis title, leaving a blank band below the Pre / Post
# labels. Panel C gets a blank x-axis title so its plotting area matches
# panel D's. The bottom row is taller by the height of that title, so the two
# rows' plotting areas match.
stiffness_panels <- list(
  stiffness_users_fig    + theme(plot.margin = margin(2, 2, 6, 4)), # 6 pt below Pre / Post
  stiffness_nonusers_fig + theme(plot.margin = margin(2, 2, 6, 4)),
  stiffness_diff_fig     + labs(x = " ") + theme(axis.title.x = element_text(size = 8, margin = margin(t = 3))),
  stiffness_steps_fig
) |>
  map(~ .x + theme(aspect.ratio = NULL))
combined_stiffness_fig <- ggdraw() +
  draw_plot(plot_grid(plotlist = stiffness_panels, ncol = 2, rel_heights = c(1, 1.02),
                      labels = LETTERS[1:4], label_size = 10, label_fontfamily = "Helvetica",
                      align = "v", axis = "lr")) +
  theme(plot.background = element_rect(fill = "white", color = NA))
combined_stiffness_fig
save_fig(combined_stiffness_fig, "users_vs_nonusers_stiffness_fig.pdf", width = jap_width, height = jap_width)


# 12. Figure: Q2 heels vs flats loading and strain -----------------------------

heels_flats_comp <- heels_flats_comp |>
  mutate(x_num = if_else(Condition == "Flats", 1.7, 2.3),
         box_x = if_else(Condition == "Flats", 1.5, 2.5))

theme_footwear <- theme(
  plot.title   = element_text(size = 28),
  plot.subtitle = element_text(size = 18),
  axis.title.x = element_blank(),
  axis.title.y = element_text(size = 22),
  axis.text.x  = element_text(size = 20, color = "black", margin = margin(t = 10)),
  axis.text.y  = element_text(size = 20, color = "black", margin = margin(r = 10))
)

# Figure vs test: the P values come from the Q2 tests, which use one heels -
# flats difference per participant averaged across the Pre and Post visits
# (footwear_diff). The figure instead shows both visits separately: each box
# pools every participant-visit (up to 2 per participant), and lines join each
# participant's flats and heels values within a visit. State this in the
# legend, since the boxes contain more points than the n used for the tests.
footwear_fig <- function(y, title, test, y_label, y_limits) {
  paired_box_fig(heels_flats_comp, {{ y }}, interaction(ParticipantID, Time),
                 c("Flats", "Heels"), title, format_p(test$p_val), y_label, y_limits) +
    theme_footwear
}

peak_forces_fig    <- footwear_fig(pushoff_Fr, "Push-off Peak GRF", pushoff_GRF_test,
                                   "Resultant GRF (BW)", c(0.95, 1.35))
peak_strain_fig    <- footwear_fig(peak_strain, "Peak Strain", peak_strain_test,
                                   "Peak Tendon Strain (%)", c(2.5, 10))
mean_strain_fig    <- footwear_fig(mean_strain, "Mean Strain", mean_strain_test,
                                   "Mean Tendon Strain (%)", c(1, 4.5))
strain_impulse_fig <- footwear_fig(strain_impulse, "Strain Impulse", strain_impulse_test,
                                   "Tendon Strain Impulse (% · s)", c(0.8, 3.1))

combined_strain_fig <- plot_grid(
  peak_strain_fig, peak_forces_fig, strain_impulse_fig, mean_strain_fig,
  labels = c("A", "B", "C", "D"), ncol = 2, align = "v"
)
combined_strain_fig
save_fig(combined_strain_fig, "flats_vs_heels_kinetics_fig.pdf", width = 10.61, height = 9.88)


# 13. Figure: daily step counts, Users vs Nonusers -----------------------------

# Step counts are one average per participant over the intervention period,
# repeated on the Pre and Post rows of d. Keep one row per participant so each
# person counts once in the group mean and SE.
step_counts <- d |>
  group_by(ParticipantID, Compliance) |>
  summarize(
    n_values   = n_distinct(HTDSteps) + n_distinct(TotalSteps),
    HTDSteps   = first(HTDSteps),
    TotalSteps = first(TotalSteps),
    .groups = "drop"
  )
stopifnot(all(step_counts$n_values == 2)) # Pre and Post rows must hold the same step counts

# Mean, SD, SE and range of daily step counts by group (one value per participant).
# Participants without a step count are left out and n shows how many remain.
step_summary <- step_counts |>
  pivot_longer(c(HTDSteps, TotalSteps), names_to = "measure", values_to = "steps") |>
  mutate(measure = recode(measure, HTDSteps = "Steps in heels per day",
                          TotalSteps = "Total steps per day")) |>
  group_by(measure, Compliance) |>
  summarize(
    n       = sum(!is.na(steps)),
    mean    = mean(steps, na.rm = TRUE),
    sd      = sd(steps, na.rm = TRUE),
    se      = sd / sqrt(n),
    min   = min(steps, na.rm = TRUE),
    max     = max(steps, na.rm = TRUE),
    missing = paste(ParticipantID[is.na(steps)], collapse = ", "),
    .groups = "drop"
  )
print(step_summary, width = Inf)
write_csv(step_summary, file.path(table_dir, "step_counts_by_group.csv"))

# Between-group comparison of step counts (Users - Nonusers), using the same
# exact group permutation test as Q1. Participants without a step count are
# dropped, so total steps compares 3 vs 3 (20 possible assignments, smallest
# attainable P = 0.1).
# Steps in heels: the groups were defined by daily steps in heels (Users
# > 1,500, Nonusers < 1,000), so this difference is expected by design. The
# test documents the size of the exposure contrast; it is not a finding.
# Total steps: checks that the groups were similarly active overall, so a
# stiffness difference is not explained by Users simply walking more. A
# non-significant P with n = 3 per group does not show the groups were
# equivalent; report the difference and its CI.
step_group_tests <- list(
  "Steps in heels per day" = group_perm_test(step_counts$HTDSteps, step_counts$Compliance),
  "Total steps per day"    = group_perm_test(step_counts$TotalSteps, step_counts$Compliance)
) |>
  map(as_tibble) |>
  bind_rows(.id = "measure")
print(step_group_tests, width = Inf)
write_csv(step_group_tests, file.path(table_dir, "step_counts_group_tests.csv"))

# Bar = group mean, error bar = SE, points = individual participants.
# Participants with no step data (NA) are left out of that panel.
steps_fig <- function(y, y_label, y_max, y_step, star = FALSE) {
  users <- step_counts |> filter(Compliance == "User") |> pull({{ y }}) |> na.omit()
  p <- step_counts |>
    mutate(x_num = if_else(Compliance == "Nonuser", 1.15, 1.35),
           box_x = if_else(Compliance == "Nonuser", 1, 1.5)) |>
    ggplot(aes(x = box_x, y = {{ y }})) +
    stat_summary(aes(group = box_x, fill = factor(box_x)), fun = mean, geom = "bar",
                 width = 0.18, color = "black", linewidth = jap_line_width) +
    stat_summary(aes(group = box_x), fun.data = mean_se, geom = "errorbar",
                 width = 0.09, color = "black", linewidth = jap_line_width) +
    geom_point(aes(x = x_num, color = ParticipantID), size = 1.5) +
    scale_x_continuous(breaks = c(1, 1.5), labels = c("Nonusers", "Users"), limits = c(0.8, 1.7)) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0.05)),
                       breaks = scales::breaks_width(y_step), labels = scales::label_comma()) +
    coord_cartesian(clip = "off") +
    scale_fill_manual(values = c("1" = col_light, "1.5" = col_dark)) +
    participant_color_scale +
    labs(x = NULL, y = y_label) + # tick labels name the groups # no panel titles: the y-axis titles name each measure
    theme_wcb() +
    theme_jap # square panels (aspect.ratio = 1 in theme_jap)
  # asterisk over the Users bar
  if (star) p <- p + star_layer(1.5, mean(users) + se(users) + 0.02 * y_max)
  p
}

htd_steps_fig <- steps_fig(HTDSteps, "Steps in High Heels per Day", 3800, 500, star = TRUE)
total_steps_fig <- steps_fig(TotalSteps, "Total Steps per Day", 16000, 2500)

# Journal of Applied Physiology format (see theme_jap)
combined_steps_fig <- jap_combine(list(htd_steps_fig, total_steps_fig), ncol = 2)
combined_steps_fig
# 1.5-column width, so the panels are large relative to the 8 pt text; the
# height fits the square panels with no blank space above or below
save_fig(combined_steps_fig, "users_vs_nonusers_steps_fig.pdf", width = jap_width_mid, height = 2.3)


# 14. Stance-phase time series: participant averages ------------------------

# Curves come from run_batch_stance_curves.m, which uses the same processing as
# the summary values in the data sheet and averages every stance in each trial
# after time-normalizing it to 0-100% of stance. Every curve therefore starts at
# heel strike and ends at toe-off on the same 101-point grid.
#
# Curves are kept only for participant-visits that have both heels and flats
# strain in the data sheet, so the figures use the same data as the Q2 tests.
# This drops GJ03 Pre (excluded from the data sheet as unreliable) and DF07
# (heels only). Each participant's curves are averaged across the visits in
# stance_visits, then averaged across participants (sections 15-16), so every
# participant counts once. Pre only (n = 5), Post only (n = 7) and both visits
# (n = 7) give nearly identical strain curves (peak strain within 0.25%, peak
# at 79-80% of stance).
stance_visits <- c("Pre", "Post")

valid_visits <- d |>
  filter(!is.na(heels_peak_strain), !is.na(flats_peak_strain)) |>
  select(ParticipantID, Visit = Time)

# Shared x-axis for the stance figures. Stance runs from heel strike (0%) to
# toe-off (100%); both events are labeled below the axis. The axis starts
# exactly at heel strike, with no gap between 0% and the y-axis.
stance_x_scale <- scale_x_continuous(
  name = "Stance (%)",
  breaks = seq(0, 100, by = 25),
  labels = c("0%\nHeel strike", "25%", "50%", "75%", "100%\nToe-off"),
  limits = c(0, 100), # full stance even when a line (e.g. EMA) covers only part
  expand = expansion(mult = c(0, 0.01))
)

participant_curves <- stance_curves |>
  semi_join(valid_visits, by = c("ParticipantID", "Visit")) |>
  filter(Visit %in% stance_visits) |>
  group_by(ParticipantID, Condition, stance_pct) |>
  summarize(across(c(strain_mean, grf_bw, fmtu_bw, r_internal, R_external), mean), .groups = "drop")


# 15. Figure: GRF and EMA over stance -------------------------------------------

# GRF is the mean across participants of resultant GRF / body weight.
#
# EMA = r / R, where r is the AT (internal) moment arm and R the GRF (external)
# moment arm, R = ankle moment / resultant GRF. Near heel strike and toe-off the
# ankle moment is close to zero or dorsiflexor, so R approaches or crosses zero
# and EMA becomes undefined (values jump to +/- infinity). To keep the average
# stable, EMA is computed as mean r / mean R across participants, and it is only
# shown where every participant's R exceeds min_R_external (the ankle moment is
# clearly plantarflexor). In that window this matches the mean of per-stance
# EMA medians within about 0.05. Outside it EMA is left blank.
min_R_external <- 0.02 # m

grf_ema_curves <- participant_curves |>
  group_by(Condition, stance_pct) |>
  summarize(
    n          = n(),
    grf_bw     = mean(grf_bw),
    ema        = mean(r_internal) / mean(R_external),
    ema_valid  = all(R_external > min_R_external),
    .groups = "drop"
  ) |>
  group_by(stance_pct) |>
  mutate(ema_valid = all(ema_valid)) |> # same window for both conditions
  ungroup() |>
  mutate(ema = if_else(ema_valid, ema, NA_real_),
         Source     = if_else(Condition == "HEEL", "Heels", "Flats"),
         GRF_series = paste(Source, "GRF"),
         EMA_series = paste(Source, "EMA"))
stopifnot(n_distinct(grf_ema_curves$n) == 1) # same participants at every point and in both conditions

ema_window <- range(grf_ema_curves$stance_pct[!is.na(grf_ema_curves$ema)])
cat("EMA shown from", ema_window[1], "to", ema_window[2], "% of stance\n")

# GRF (BW) is on the left axis and EMA on the right. EMA is multiplied by
# ema_scale so its peak sits just below the top of the shared y range
shared_ylim   <- c(0, 1.75)
shared_breaks <- seq(0, 1.75, by = 0.25)
ema_scale     <- shared_ylim[2] / (1.05 * max(grf_ema_curves$ema, na.rm = TRUE))

# All four lines in one layer, on the GRF axis (EMA multiplied by ema_scale).
# Series are drawn in factor-level order: solid heels lines first, then the
# dashed flats lines on top so the dashes stay visible where lines overlap.
series_draw_order   <- c("Heels GRF", "Heels EMA", "Flats GRF", "Flats EMA")
series_legend_order <- c("Flats EMA", "Flats GRF", "Heels EMA", "Heels GRF")

grf_ema_long <- bind_rows(
  grf_ema_curves |> transmute(stance_pct, series = GRF_series, value = grf_bw),
  grf_ema_curves |> transmute(stance_pct, series = EMA_series, value = ema * ema_scale)
) |>
  filter(!is.na(value)) |>
  mutate(series = factor(series, levels = series_draw_order))

combined_grf_ema_fig <- grf_ema_long |>
  ggplot(aes(x = stance_pct, y = value, color = series, linetype = series)) +
  geom_line(linewidth = 2) +
  scale_y_continuous(
    name = "Ground Reaction Force (BW)",
    breaks = shared_breaks,
    sec.axis = sec_axis(~ . / ema_scale, name = "Effective Mechanical Advantage (r/R)")
  ) +
  stance_x_scale +
  coord_cartesian(ylim = shared_ylim) +
  scale_color_manual(name = NULL, breaks = series_legend_order, values = c(
    "Heels GRF" = "black", "Flats GRF" = "grey60",
    "Flats EMA" = col_light, "Heels EMA" = col_dark
  )) +
  # Flats lines are dashed (the light flats EMA color stays visible this way)
  scale_linetype_manual(name = NULL, breaks = series_legend_order, values = c(
    "Heels GRF" = "solid", "Flats GRF" = "dashed",
    "Flats EMA" = "dashed", "Heels EMA" = "solid"
  )) +
  theme_wcb() +
  theme(
    text                = element_text(size = 16),
    axis.title.y.left   = element_text(color = "black", size = 26, margin = margin(r = 14)),
    axis.title.y.right  = element_text(color = "black", size = 26, margin = margin(l = 14)),
    axis.title.x        = element_text(size = 26, margin = margin(t = 14)),
    axis.text           = element_text(color = "black", size = 16),
    axis.text.y.right   = element_text(color = "black", size = 14),
    axis.line.y.right   = element_line(color = col_dark, linewidth = 0.5),
    plot.margin         = margin(r = 20, l = 20),
    legend.position     = "inside",
    legend.position.inside = c(0.95, 0.95),
    legend.justification = c("right", "top"),
    legend.background   = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.margin       = margin(t = 4, r = 6, b = 4, l = 6),
    legend.key          = element_rect(fill = "white", color = NA),
    legend.key.width    = unit(2.5, "lines"), # long enough to show the dashes
    legend.text         = element_text(size = 18)
  )
combined_grf_ema_fig
save_fig(combined_grf_ema_fig, "flats_vs_heels_grf_ema_combined_fig.pdf", width = 13, height = 7.03)


# 16. Figure: AT strain over stance ---------------------------------------------

strain_curves <- participant_curves |>
  group_by(Condition, stance_pct) |>
  summarize(n = n(), avg_lin_strain = mean(strain_mean), sd_lin_strain = sd(strain_mean), .groups = "drop")
stopifnot(n_distinct(strain_curves$n) == 1) # same participants at every point and in both conditions

# Flats in col_light, dashed and drawn on top of the solid heels line
strain_stance_fig <- strain_curves |>
  mutate(Condition = factor(Condition, levels = c("HEEL", "FLAT"))) |> # draw order: flats on top
  ggplot(aes(x = stance_pct, y = avg_lin_strain, color = Condition, linetype = Condition)) +
  geom_line(linewidth = 2) +
  labs(y = "Strain (%)", title = "Achilles Tendon Strain Over Stance") +
  stance_x_scale +
  scale_color_manual(name = NULL, values = c("FLAT" = col_light, "HEEL" = col_dark),
                     breaks = c("FLAT", "HEEL"), labels = c("Flats", "Heels")) +
  scale_linetype_manual(name = NULL, values = c("FLAT" = "dashed", "HEEL" = "solid"),
                        breaks = c("FLAT", "HEEL"), labels = c("Flats", "Heels")) +
  theme_wcb() +
  theme(
    plot.title         = element_text(size = 30),
    axis.title.y       = element_text(size = 26, color = "black", margin = margin(r = 10)),
    axis.title.x       = element_text(size = 26, margin = margin(t = 10)),
    axis.text.x        = element_text(size = 18, color = "black", margin = margin(t = 10)),
    axis.text.y        = element_text(size = 18, color = "black", margin = margin(r = 10)),
    legend.position    = "inside",
    legend.position.inside = c(0.02, 0.95),
    legend.justification = c("left", "top"),
    legend.background  = element_rect(fill = "white", color = "black", linewidth = 0.4),
    legend.margin      = margin(t = 4, r = 6, b = 4, l = 6),
    legend.key         = element_rect(fill = "white", color = NA),
    legend.key.width   = unit(2.5, "lines"), # long enough to show the dashes
    legend.text        = element_text(size = 20),
    plot.margin        = margin(t = 5, r = 25, b = 5, l = 5)
  )
strain_stance_fig
save_fig(strain_stance_fig, "flats_vs_heels_strain_stance_fig.pdf", width = 12.32, height = 7.03)


# 17. Figure: stance time series with heels vs flats summaries -------------------

# Four rows: GRF, EMA, AT force and AT strain. Left column: mean time series over
# stance across participants (participant_curves, section 14), heels vs flats.
# Right column: heels vs flats bar plot (mean +/- SE) of the matching per-trial
# summary value, with each participant-visit's flats and heels values joined by
# a line (Q2 test P values go in the figure legend). The y-axes do not start at
# zero, which a break mark near the bottom of each y-axis shows. The bars have
# the same figure-vs-test caveat as section 12: they pool every
# participant-visit, while the tests use one value per participant. Forces are
# in body weights (BW).
#
# EMA: the time series is mean r / mean R across participants at every point of
# stance, drawn from where it first falls to ema_ymax (1.25) through toe-off.
# Earlier in stance the ankle moment is near zero or dorsiflexor, so mean R
# approaches or crosses zero and EMA rises without bound or turns negative
# (section 15). The line starts at the interpolated point where EMA crosses
# ema_ymax (flats ~19%, heels ~21% of stance). The box plot is EMA at the
# push-off (second) GRF peak, the
# highest GRF peak in the second half of each stance (~78% of stance). The
# largest GRF peak is not used because it is the loading peak (~25%) in most
# trials but the push-off peak in others, so it is not a consistent event.
ema_ymax <- 1.25

# Group EMA at every point, kept from the last point above ema_ymax (or
# negative) onward, plus the interpolated crossing of ema_ymax
ema_extended <- participant_curves |>
  group_by(Condition, stance_pct) |>
  summarize(ema = mean(r_internal) / mean(R_external), .groups = "drop") |>
  group_by(Condition) |>
  arrange(stance_pct, .by_group = TRUE) |>
  group_modify(function(df, key) {
    last_out <- max(df$stance_pct[df$ema > ema_ymax | df$ema < 0])
    before   <- df[df$stance_pct == last_out, ]
    after    <- df[df$stance_pct == last_out + 1, ]
    crossing <- tibble(
      stance_pct = before$stance_pct + (before$ema - ema_ymax) / (before$ema - after$ema),
      ema        = ema_ymax
    )
    bind_rows(crossing, filter(df, stance_pct > last_out))
  }) |>
  ungroup()

stance_means <- participant_curves |>
  group_by(Condition, stance_pct) |>
  summarize(grf = mean(grf_bw), fmtu = mean(fmtu_bw), strain = mean(strain_mean),
            .groups = "drop") |>
  full_join(ema_extended, by = c("Condition", "stance_pct")) |>
  arrange(Condition, stance_pct)

# Journal (JAP) styling, as in sections 11 and 13: square panels, 8 pt text, no
# panel titles or P values (statistics go in the figure legend).

# Stance axis for the journal panels: plain numbers (0 = heel strike, 100 =
# toe-off, stated in the legend), since the event labels do not fit at 8 pt
stance_x_scale_jap <- scale_x_continuous(
  name = "Stance (%)", breaks = seq(0, 100, by = 25), limits = c(0, 100),
  expand = expansion(mult = c(0, 0.02)),
  # the x-axis 0 label is left blank; the y-axis 0 label marks the shared origin
  labels = function(b) {
    l <- format(b, trim = TRUE)
    l[!is.na(b) & b == 0] <- ""
    l
  }
)

# y-axis for the stance panels: starts at exactly 0 (no padding below), so the
# x- and y-axes meet at 0 and share the y-axis "0" label (the x-axis 0 label is
# left blank). Values just below 0 (e.g. the small dip in AT force and strain
# at heel strike) are clipped at the axis.
stance_y_scale <- function(...) {
  scale_y_continuous(
    ...,
    expand = expansion(mult = c(0, 0.05)),
    oob    = scales::oob_keep
  )
}

# Mean time series over stance, heels vs flats. Flats are drawn last so the
# dashed line stays visible where it overlaps the solid heels line. The legend
# is drawn in one panel only (bottom center of the rGRF panel, in the empty
# space below the curves between the two peaks),
# and the x-axis title on the bottom row only.
stance_panel <- function(y, y_label, show_legend = FALSE, show_x_title = FALSE,
                         y_scale = stance_y_scale(limits = c(0, NA))) {
  stance_means |>
    filter(!is.na({{ y }})) |> # EMA crossing points have no GRF, force or strain
    mutate(Condition = factor(Condition, levels = c("HEEL", "FLAT"))) |> # draw order: flats on top
    ggplot(aes(x = stance_pct, y = {{ y }}, color = Condition, linetype = Condition)) +
    geom_line(linewidth = 0.6) +
    stance_x_scale_jap +
    y_scale +
    # Flats in col_light, heels in col_dark, both solid
    scale_color_manual(name = NULL, values = c("FLAT" = col_light, "HEEL" = col_dark),
                       breaks = c("FLAT", "HEEL"), labels = c("Flats", "Heels")) +
    scale_linetype_manual(name = NULL, values = c("FLAT" = "solid", "HEEL" = "solid"),
                          breaks = c("FLAT", "HEEL"), labels = c("Flats", "Heels")) +
    labs(y = y_label) +
    theme_wcb() +
    theme_jap +
    theme(
      axis.title.x           = if (show_x_title) element_text(size = 8, margin = margin(t = 3)) else element_blank(),
      legend.position        = if (show_legend) "inside" else "none",
      legend.position.inside = c(0.53, 0.03),
      legend.justification   = c("center", "bottom"),
      legend.direction       = "vertical",
      legend.text            = element_text(size = 7),
      legend.background      = element_blank(),
      legend.key             = element_blank(),
      legend.key.width       = unit(1.2, "lines"),
      legend.key.height      = unit(0.6, "lines"),
      legend.spacing.x       = unit(2, "pt"),
      legend.margin          = margin(0, 0, 0, 0),
      plot.margin            = margin(14, 8, 4, 4) # room for "100"
    )
}

# y limits padded 8% beyond the data range, so no point is hidden
padded_limits <- function(x) {
  r <- range(x, na.rm = TRUE)
  r + c(-1, 1) * 0.08 * diff(r)
}

# Heels vs flats bar plot of one per-trial summary value: bar = mean, error
# bar = SE, as in the stiffness figure (section 11). The y-axis keeps the
# range of the earlier box plots (data range padded 8%, plus ggplot's 5%
# expansion), so each bar is drawn from the bottom of the axis up to the mean.
# Two short diagonal lines across the y-axis near its bottom mark the break.
summary_bar_panel <- function(y, y_label, star = FALSE) {
  y_lims    <- padded_limits(pull(heels_flats_comp, {{ y }})) # axis range unchanged
  y_bottom  <- y_lims[1] - 0.05 * diff(y_lims)           # bottom of the axis (5% expansion)
  y_top     <- y_lims[2] + 0.05 * diff(y_lims)
  y_breaks  <- scales::breaks_extended()(c(y_bottom, y_top)) # same ticks as the box plots
  y_breaks  <- y_breaks[y_breaks >= y_bottom & y_breaks <= y_top]
  y_mark    <- y_bottom + 0.4 * (min(y_breaks) - y_bottom) # break mark, below the lowest tick
  dy        <- 0.025 * diff(y_lims)
  x_axis    <- 1.2                                         # x of the y-axis line (no x expansion)
  dx        <- 0.05
  bar_half  <- 0.16
  plot_data <- heels_flats_comp |>
    filter(!is.na({{ y }})) |>
    # only participant-visits with both conditions (drops DF07 Pre, heels
    # only), matching the time series (section 14) and the Q2 tests
    group_by(ParticipantID, Time) |>
    filter(n_distinct(Condition) == 2) |>
    ungroup() |>
    # points moved toward the center (from 1.7 / 2.3), clear of the bar edges
    # at 1.66 / 2.34
    mutate(pair_id = paste(ParticipantID, Time),
           x_num   = if_else(Condition == "Flats", 1.82, 2.18))
  bars <- plot_data |>
    group_by(box_x) |>
    summarize(mean_se(pick(everything()) |> pull({{ y }})))
  ggplot(plot_data, aes(y = {{ y }})) +
    geom_rect(data = bars, aes(xmin = box_x - bar_half, xmax = box_x + bar_half,
                               ymin = y_bottom, ymax = y, fill = factor(box_x)),
              inherit.aes = FALSE, color = "black", linewidth = jap_line_width) +
    geom_errorbar(data = bars, aes(x = box_x, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
                  width = bar_half, color = "black", linewidth = jap_line_width) +
    geom_line(aes(x = x_num, group = pair_id, color = ParticipantID), linewidth = jap_line_width) +
    geom_point(aes(x = x_num, color = ParticipantID), size = jap_point_size) +
    # y-axis line drawn here in two pieces with a gap at the break (the
    # theme's y-axis line is turned off below), then two diagonal lines
    annotate("segment", x = x_axis, xend = x_axis, y = y_bottom, yend = y_mark - dy,
             color = "black", linewidth = jap_line_width) +
    annotate("segment", x = x_axis, xend = x_axis, y = y_mark + dy, yend = y_top,
             color = "black", linewidth = jap_line_width) +
    annotate("segment", x = x_axis - dx, xend = x_axis + dx,
             y = y_mark - dy - dy * 0.8, yend = y_mark - dy + dy * 0.8,
             color = "black", linewidth = jap_line_width) +
    annotate("segment", x = x_axis - dx, xend = x_axis + dx,
             y = y_mark + dy - dy * 0.8, yend = y_mark + dy + dy * 0.8,
             color = "black", linewidth = jap_line_width) +
    # x and y ranges set in coord_cartesian, not the scales, so the break
    # marks just left of the axis are not dropped as out of range
    scale_x_continuous(breaks = c(1.5, 2.5), labels = c("Flats", "Heels")) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(xlim = c(x_axis, 2.8), ylim = c(y_bottom, y_top), expand = FALSE, clip = "off") +
    scale_fill_manual(values = c("1.5" = col_light, "2.5" = col_dark)) +
    participant_color_scale +
    labs(x = NULL, y = y_label) + # tick labels name the conditions
    theme_wcb() +
    theme_jap +
    theme(axis.line.y = element_blank()) +
    # asterisk over the heels bar
    (if (star) star_layer(2.5, bars$ymax[bars$box_x == 2.5] + 0.02 * diff(y_lims)) else NULL)
}

stance_summary_fig <- jap_combine(
  list(
    stance_panel(grf, "rGRF (BW)", show_legend = TRUE),
    summary_bar_panel(pushoff_Fr, "rGRF (BW)"),
    stance_panel(ema, "EMA (r/R)",
                 y_scale = stance_y_scale(limits = c(0, ema_ymax),
                                              breaks = seq(0, ema_ymax, by = 0.25))),
    summary_bar_panel(EMA_pushoff, "EMA (r/R)", star = TRUE),
    stance_panel(fmtu, "AT Force (BW)"),
    summary_bar_panel(peak_Fmtu, "Peak AT Force (BW)", star = TRUE),
    stance_panel(strain, "AT Strain (%)", show_x_title = TRUE),
    summary_bar_panel(peak_strain, "Peak AT Strain (%)", star = TRUE)
  ) |>
    # Panels fill their cells, and the figure height is set so the plotting
    # areas come out square; locking each panel to a square instead leaves
    # blank bands between the rows. The bottom row is taller by the height of
    # the x-axis title.
    map(~ .x + theme(aspect.ratio = NULL)),
  ncol = 2, rel_heights = c(1, 1, 1, 1.1)
)
stance_summary_fig
save_fig(stance_summary_fig, "flats_vs_heels_stance_summary_fig.pdf", width = jap_width, height = 7.05)


# 18. Statistics summary sheet --------------------------------------------------

# Collects every statistic computed above into one readable sheet,
# output/statistics_summary.md, and writes the underlying tables to
# output/tables/ as CSV. The sheet is regenerated on every run: edit this
# section, not the .md file.

# Formatting helpers
# (digits may differ by row, so each value is formatted separately)
fmt <- function(x, digits, flag = "") {
  map2_chr(x, rep_len(digits, length(x)), function(v, dg) {
    if (is.na(v)) "n/a" else formatC(round(v, dg) + 0, digits = dg, format = "f", big.mark = ",", flag = flag)
  })
}
fmt_s <- function(x, digits) fmt(x, digits, flag = "+")
fmt_pval <- function(p) {
  case_when(is.na(p) ~ "n/a", p < 0.001 ~ "< 0.001", TRUE ~ formatC(p, digits = 3, format = "f"))
}
# Estimate with its SD (or SE for the regression): "+1.2 (0.4)"
fmt_est_se <- function(est, se, digits) paste0(fmt_s(est, digits), " (", fmt(se, digits), ")")
# 95% CI: "-1.2 to +3.4"
fmt_ci <- function(lo, hi, digits) paste0(fmt_s(lo, digits), " to ", fmt_s(hi, digits))
md_table <- function(df) c(knitr::kable(df, format = "pipe", align = "l"), "")

# Heels - flats outcomes: labels, units and decimal places
footwear_measures <- tribble(
  ~measure,              ~label,                          ~units,    ~digits,
  "impact_Fr_diff",      "Impact peak GRF (first half)",  "BW",      3,
  "pushoff_Fr_diff",     "Push-off peak GRF (second half)", "BW",    3,
  "EMA_pushoff_diff",    "EMA at push-off GRF peak",      "r/R",     3,
  "peak_Fmtu_diff",      "Peak AT force",                 "BW",      2,
  "peak_strain_diff",    "Peak AT strain",                "%",       2,
  "mean_strain_diff",    "Mean AT strain (stance)",       "%",       2,
  "strain_impulse_diff", "AT strain impulse",             "% · s",   2,
  "peak_disp_diff",      "Peak AT displacement",          "mm",      2,
  "mean_disp_diff",      "Mean AT displacement (stance)", "mm",      2,
  "disp_impulse_diff",   "AT displacement impulse",       "mm · s",  2
)

# Flats and heels values for the same participants and visits as the Q2 tests:
# each participant's mean over the visits with both conditions, then the group
# Avg (SD). heels mean - flats mean equals the tested mean difference.
footwear_levels <- d |>
  transmute(
    ParticipantID, Time,
    heels_impact_Fr      = heels_impact_Fr / (Mass * g), flats_impact_Fr = flats_impact_Fr / (Mass * g),
    heels_pushoff_Fr     = heels_pushoff_Fr / (Mass * g), flats_pushoff_Fr = flats_pushoff_Fr / (Mass * g),
    heels_EMA_pushoff,   flats_EMA_pushoff,
    heels_peak_Fmtu      = heels_peak_Fmtu / (Mass * g), flats_peak_Fmtu = flats_peak_Fmtu / (Mass * g),
    heels_peak_strain,   flats_peak_strain,
    heels_mean_strain,   flats_mean_strain,
    heels_strain_impulse, flats_strain_impulse,
    heels_peak_disp      = heels_peak_strain * ATLength / 100, flats_peak_disp = flats_peak_strain * ATLength / 100,
    heels_mean_disp      = heels_mean_strain * ATLength / 100, flats_mean_disp = flats_mean_strain * ATLength / 100,
    heels_disp_impulse   = heels_strain_impulse * ATLength / 100,
    flats_disp_impulse   = flats_strain_impulse * ATLength / 100
  ) |>
  pivot_longer(-c(ParticipantID, Time), names_to = c("condition", "measure"),
               names_pattern = "^(heels|flats)_(.*)$") |>
  pivot_wider(names_from = condition, values_from = value) |>
  filter(!is.na(heels), !is.na(flats)) |>
  group_by(measure, ParticipantID) |>
  summarize(heels = mean(heels), flats = mean(flats), .groups = "drop") |>
  group_by(measure = paste0(measure, "_diff")) |>
  summarize(n_levels = n(), flats_mean = mean(flats), flats_sd = sd(flats),
            heels_mean = mean(heels), heels_sd = sd(heels))

q2_tests <- list(impact_Fr_diff = impact_GRF_test,
                 pushoff_Fr_diff = pushoff_GRF_test, EMA_pushoff_diff = EMA_test,
                 peak_Fmtu_diff = peak_Fmtu_test, peak_strain_diff = peak_strain_test,
                 mean_strain_diff = mean_strain_test, strain_impulse_diff = strain_impulse_test,
                 peak_disp_diff = peak_disp_test, mean_disp_diff = mean_disp_test,
                 disp_impulse_diff = disp_impulse_test) |>
  map(as_tibble) |>
  bind_rows(.id = "measure")

q2_summary <- footwear_measures |>
  left_join(footwear_levels, by = "measure") |>
  left_join(q2_tests, by = "measure")
stopifnot(all(q2_summary$n_levels == q2_summary$n),
          all(abs(q2_summary$heels_mean - q2_summary$flats_mean - q2_summary$obs_diff) < 1e-9))

# --- Tables for the sheet ---

# Group summaries, then the Users - Nonusers comparison of each characteristic
baseline_test_row <- function(label, f) {
  vals <- map_chr(seq_len(nrow(baseline_group_tests)), ~ f(baseline_group_tests[.x, ]))
  as_tibble(as.list(set_names(c(label, vals), c(" ", baseline_group_tests$characteristic))))
}
tbl_baseline <- bind_rows(
  baseline_table |>
    filter(str_detect(Participant, "Avg \\(SD\\)")) |>
    select(-Group) |>
    rename(` ` = Participant),
  baseline_test_row("Users - Nonusers, Avg (pooled SD)", function(t) {
    if (t$characteristic == "Sex") return("")
    fmt_est_se(t$obs_diff, t$pooled_sd, baseline_digits[[t$characteristic]])
  }),
  baseline_test_row("95% CI", function(t) {
    if (t$characteristic == "Sex") return("")
    fmt_ci(t$ci_low, t$ci_high, baseline_digits[[t$characteristic]])
  }),
  baseline_test_row("Cohen's d", function(t) if (t$characteristic == "Sex") "" else fmt(t$cohens_d, 2)),
  baseline_test_row("P", function(t) fmt_pval(t$p_val)),
  baseline_test_row("Min. attainable P", function(t) fmt_pval(t$min_p))
)

# Two rows per measure (Users, then Nonusers) with n, Avg (SD) and range; the
# Users - Nonusers difference, Avg (pooled SD), Cohen's d and permutation P are on
# the first row of each measure. Plain text only (no HTML line breaks), so the
# table reads correctly in any Markdown viewer.
tbl_steps <- step_summary |>
  left_join(select(step_group_tests, -n, -se, diff_sd = pooled_sd), by = "measure") |> # n: per group, from step_summary
  mutate(Compliance = factor(Compliance, levels = c("User", "Nonuser"))) |>
  arrange(measure, Compliance) |>
  group_by(measure) |>
  mutate(first = row_number() == 1) |>
  ungroup() |>
  transmute(
    Measure = if_else(first, measure, ""),
    Group = if_else(Compliance == "User", "Users", "Nonusers"),
    n = as.character(n),
    `Avg (SD)` = paste0(fmt(mean, 0), " (", fmt(sd, 0), ")"),
    Range = paste0(fmt(min, 0), " to ", fmt(max, 0)),
    `Users - Nonusers, Avg (pooled SD)` = if_else(first, fmt_est_se(obs_diff, diff_sd, 0), ""),
    `95% CI` = if_else(first, fmt_ci(ci_low, ci_high, 0), ""),
    `Cohen's d` = if_else(first, fmt(cohens_d, 2), ""),
    P = if_else(first, fmt_pval(p_val), ""),
    `Min. attainable P` = if_else(first, fmt_pval(min_p), "")
  )
steps_missing <- step_summary |>
  filter(missing != "") |>
  group_by(measure) |>
  summarize(ids = paste(sort(missing), collapse = " and "))

q1_rows <- list(Users = stiffness_user_test, Nonusers = stiffness_nonuser_test,
                `Users - Nonusers` = stiffness_group_test)
tbl_q1 <- imap(q1_rows, function(t, name) {
  tibble(
    Comparison = name,
    n = as.character(t$n),
    `Avg % change (SD)` = fmt_est_se(t$obs_diff, if (is.null(t$pooled_sd)) t$sd else t$pooled_sd, 1),
    `95% CI` = fmt_ci(t$ci_low, t$ci_high, 1),
    `Increased` = if (is.null(t$n_positive)) "n/a" else paste0(t$n_positive, " of ", t$n),
    `Cohen's d` = if (is.null(t$cohens_d)) "n/a" else fmt(t$cohens_d, 2),
    P = fmt_pval(t$p_val),
    `Min. attainable P` = fmt_pval(t$min_p),
    Role = if (name == "Users - Nonusers") "Primary test" else "Descriptive"
  )
}) |>
  bind_rows()

# Slack length: Pre and Post group means with the within-group change, then
# the Users - Nonusers difference in change
slack_rows <- list(Users = slack_user_test, Nonusers = slack_nonuser_test,
                   `Users - Nonusers` = slack_group_test)
slack_levels <- slack_data |>
  mutate(group = if_else(compliance == "User", "Users", "Nonusers")) |>
  group_by(group) |>
  summarize(pre = paste0(fmt(mean(slack_pre), 1), " (", fmt(sd(slack_pre), 1), ")"),
            post = paste0(fmt(mean(slack_post), 1), " (", fmt(sd(slack_post), 1), ")"))
tbl_slack <- imap(slack_rows, function(t, name) {
  lv <- filter(slack_levels, group == name)
  tibble(
    Comparison = name,
    n = as.character(t$n),
    `Pre, Avg (SD)` = if (nrow(lv) == 1) lv$pre else "",
    `Post, Avg (SD)` = if (nrow(lv) == 1) lv$post else "",
    `Avg change, mm (SD)` = fmt_est_se(t$obs_diff, if (is.null(t$pooled_sd)) t$sd else t$pooled_sd, 1),
    `95% CI` = fmt_ci(t$ci_low, t$ci_high, 1),
    Increased = if (is.null(t$n_positive)) "n/a" else paste0(t$n_positive, " of ", t$n),
    `Cohen's d` = if (is.null(t$cohens_d)) "n/a" else fmt(t$cohens_d, 2),
    P = fmt_pval(t$p_val),
    `Min. attainable P` = fmt_pval(t$min_p)
  )
}) |>
  bind_rows()

tbl_q2 <- q2_summary |>
  transmute(
    Measure = label,
    Units = units,
    n = as.character(n),
    `Flats, Avg (SD)` = paste0(fmt(flats_mean, digits), " (", fmt(flats_sd, digits), ")"),
    `Heels, Avg (SD)` = paste0(fmt(heels_mean, digits), " (", fmt(heels_sd, digits), ")"),
    `Heels - flats, Avg (SD)` = fmt_est_se(obs_diff, sd, digits),
    `95% CI` = fmt_ci(ci_low, ci_high, digits),
    `Heels > flats` = paste0(n_positive, " of ", n),
    P = fmt_pval(p_val),
    `Min. attainable P` = fmt_pval(min_p)
  )

tbl_q2_visits <- footwear_by_time |>
  left_join(footwear_measures, by = "measure") |>
  mutate(measure = factor(measure, levels = footwear_measures$measure),
         Time = factor(Time, levels = c("Pre", "Post"))) |>
  arrange(measure, Time) |>
  transmute(
    Measure = label,
    Visit = as.character(Time),
    n = as.character(n),
    `Heels - flats, Avg (SD)` = fmt_est_se(obs_diff, sd, digits),
    `95% CI` = fmt_ci(ci_low, ci_high, digits),
    `Heels > flats` = paste0(n_positive, " of ", n),
    P = fmt_pval(p_val),
    `Min. attainable P` = fmt_pval(min_p)
  )

# Table 7 reports the primary predictor only. The supplementary push-off GRF
# regression stays in reg_results (output/tables/regressions.csv) and its
# figure, supp_pushoff_grf_reg_fig.pdf.
tbl_q3 <- reg_results |>
  filter(role == "primary") |>
  transmute(
    Predictor = "Steps in heels (per 1,000 steps/day)",
    n = as.character(n),
    `Slope, % stiffness change (SE)` = fmt_est_se(slope, slope_se, 1),
    `Slope 95% CI` = fmt_ci(slope_ci_low, slope_ci_high, 1),
    `r (SE)` = fmt_est_se(r, r_se, 2),
    `r 95% CI` = fmt_ci(r_ci_low, r_ci_high, 2),
    `R²` = fmt(r_squared, 2),
    `P (permutation)` = fmt_pval(perm_p_val),
    `Min. attainable P` = fmt_pval(perm_min_p),
    `P (regression)` = fmt_pval(p_val)
  )

# Q4: preferred walking speed. Per-participant speeds, then the three sets of tests
tbl_pws_data <- pws |>
  mutate(col = paste(Condition, Session)) |>
  select(ParticipantID, Compliance, col, speed) |>
  pivot_wider(names_from = col, values_from = speed) |>
  arrange(desc(Compliance), ParticipantID) |>
  mutate(Group = if_else(Compliance == "User", "User", "Nonuser"), .after = ParticipantID) |>
  select(Participant = ParticipantID, Group, `Flats Pre`, `Flats Mid`, `Flats Post`,
         `Heels Pre`, `Heels Mid`, `Heels Post`) |>
  mutate(across(starts_with(c("Flats", "Heels")), ~ fmt(.x, 2)))

tbl_pws_footwear <- pws_footwear_tests |>
  transmute(Sessions, n = as.character(n),
            `Flats, Avg (SD)` = fmt_est_se(flats_mean, flats_sd, 2) |> str_remove("^\\+"),
            `Heels, Avg (SD)` = fmt_est_se(heels_mean, heels_sd, 2) |> str_remove("^\\+"),
            `Heels - flats, Avg (SD)` = fmt_est_se(diff, diff_sd, 2),
            `95% CI` = fmt_ci(ci_low, ci_high, 2),
            `Heels > flats` = paste0(n_positive, " of ", n),
            P = fmt_pval(p_val), `Min. attainable P` = fmt_pval(min_p))

tbl_pws_prepost <- pws_prepost_tests |>
  transmute(Comparison, n = as.character(n),
            `Pre, Avg (SD)` = fmt_est_se(pre_mean, pre_sd, 2) |> str_remove("^\\+"),
            `Post, Avg (SD)` = fmt_est_se(post_mean, post_sd, 2) |> str_remove("^\\+"),
            `Post - Pre, Avg (SD)` = fmt_est_se(diff, diff_sd, 2),
            `95% CI` = fmt_ci(ci_low, ci_high, 2),
            Increased = paste0(n_positive, " of ", n),
            P = fmt_pval(p_val), `Min. attainable P` = fmt_pval(min_p),
            Role = if_else(Comparison == "All participants", "Inferential", "Descriptive"))

tbl_pws_trial <- pws_vs_trial |>
  transmute(Footwear = Condition, Sessions = as.character(Session), n = as.character(n),
            `PWS, Avg (SD)` = fmt_est_se(mean, sd, 2) |> str_remove("^\\+"),
            `PWS - 1.3, Avg (SD)` = fmt_est_se(diff, sd, 2),
            `95% CI` = fmt_ci(ci_low, ci_high, 2),
            `Above 1.3` = paste0(n_above, " of ", n),
            P = fmt_pval(p_val), `Min. attainable P` = fmt_pval(min_p))

# --- Write the sheet ---

summary_lines <- c(
  "# Statistical summary: high-heel intervention and Achilles tendon stiffness",
  "",
  paste0("Generated by `R/WCB2026_Stats.R` on ", format(Sys.Date(), "%Y-%m-%d"),
         ". Do not edit by hand: rerun the script to update it."),
  "",
  "## Statistical methods",
  "",
  "- All tests are two-sided permutation tests with the null distribution enumerated exactly (every possible sign combination, group assignment or pairing), at alpha = 0.05.",
  "- **Q1 (stiffness change):** the primary test compares the mean Pre to Post % change in linear AT stiffness between Users and Nonusers (group labels reassigned; 70 possible assignments). Values are Avg (SD). Within-group changes show the SD of the individual changes; Users - Nonusers differences show the pooled SD (the SD used for Cohen's d) with a Welch 95% CI. Within-group changes are descriptive: with 4 participants the sign-flip test cannot give P below 0.125.",
  "- **Q2 (heels vs flats):** sign-flip test on each participant's heels - flats difference, averaged across the Pre and Post visits that had both conditions. Differences are Avg (SD) of the paired differences with t-based 95% CIs. Robustness: the same test within each visit separately. GRF peaks are of the resultant GRF in each stance: impact peak = the highest peak in the first half of stance (the weight-acceptance peak, ~25% of stance; the brief heel-strike transient is removed by the 10 Hz filter); push-off peak = the highest peak in the second half (~75-80%). Both peaks were found in every stance analyzed.",
  "- **Q3 (dose-response):** simple linear regression of % change in stiffness on daily steps in heels. The slope is tested by permuting the outcomes across participants (8! = 40,320 pairings); its SE and t-based 95% CI are from the linear model; r's SE is sqrt((1 - r²) / (n - 2)) and its 95% CI uses Fisher's z. These are the only SEs in the sheet: a slope or correlation has no SD. P (regression) is the conventional t-test P from the linear model, shown for comparison.",
  "- **Min. attainable P** is the smallest P value the design can produce for that test.",
  "- GRF and AT force are in body weights (BW). Summary values are calculated within each stance (heel strike to toe-off) and averaged over the 12-15 stances of each 15 s walking trial at 1.3 m/s.",
  "",
  "## 1. Participants and intervention exposure",
  "",
  paste0("**Table 1.** Baseline characteristics at the Pre visit, Avg (SD), and the Users - Nonusers ",
         "difference in each, Avg (pooled SD) (exact group permutation test with Welch 95% CI, and Cohen's d; ",
         "Fisher's exact test for sex). Participants without a step count are left out of that comparison. ",
         "With 4 per group these tests have little power, so a non-significant P does not show the groups were comparable. ",
         "Individual values are in `output/tables/baseline_characteristics.csv`."),
  "",
  md_table(tbl_baseline),
  paste0("**Table 2.** Daily step counts during the intervention (one average per participant) ",
         "and the Users - Nonusers difference, Avg (pooled SD) (exact group permutation test; Welch 95% CI). ",
         paste0(steps_missing$ids, " have no ", tolower(steps_missing$measure), " count",
                collapse = "; "), ". ",
         "Groups were defined by steps in heels (Users > 1,500/day, Nonusers < 1,000/day), ",
         "so that difference is expected by design and shows the size of the exposure contrast. ",
         "The total steps comparison checks whether the groups differed in overall activity; ",
         "with 3 per group a non-significant P does not show the groups were equivalent."),
  "",
  md_table(tbl_steps),
  "## 2. Q1: Change in AT stiffness and slack length, Pre to Post",
  "",
  "**Table 3.** % change in linear AT stiffness. Users vs Nonusers is the primary test; within-group P values are descriptive. The SD is of the individual changes within a group, and the pooled SD for Users - Nonusers.",
  "",
  md_table(tbl_q1),
  "Note: Users started with lower stiffness than Nonusers (Table 1). A lower baseline gives a larger % change for the same absolute change and may also reflect regression to the mean; with 4 per group this cannot be adjusted for.",
  "",
  "**Table 4.** Pre to Post change in AT slack length (mm), tested as in Table 3 (Users vs Nonusers by exact group permutation with Welch 95% CI; within-group sign-flip tests are descriptive). Slack length is not used to calculate stiffness, but it is the reference length for strain, so a change in it affects strain comparisons between visits.",
  "",
  md_table(tbl_slack),
  "## 3. Q2: Walking in heels vs flats",
  "",
  "**Table 5.** Per-participant values averaged across the visits with both conditions. GJ03 Pre is excluded (stance detection failed); BO11 Pre and DF07 Post have no walking data, and DF07 Pre has heels only. AT displacement is AT elongation in mm (force / stiffness, equal to strain × slack length / 100), so unlike strain it does not depend on slack length.",
  "",
  md_table(tbl_q2),
  "**Table 6.** Robustness: the same comparison within each visit.",
  "",
  md_table(tbl_q2_visits),
  "## 4. Q3: Dose-response",
  "",
  "**Table 7.** Regression of % change in AT stiffness on daily steps in heels. The slope is the % change per additional 1,000 steps/day sustained over the intervention (89-111 days).",
  "",
  md_table(tbl_q3),
  "## 5. Q4: Preferred walking speed",
  "",
  paste0("Preferred walking speed (PWS, m/s) is 10 m divided by the average time of three 10 m walking trials ",
         "in each footwear condition at the first (Pre), middle (Mid) and final (Post) lab sessions ",
         "(`data/raw/PWS (1).xlsx`). OJ08 has no Mid session. All tests are two-sided sign-flip permutation tests, ",
         "with Avg (SD) and t-based 95% CI of the paired differences; P values are not adjusted for the number of tests."),
  "",
  "**Table 8.** PWS (m/s) for each participant.",
  "",
  md_table(tbl_pws_data),
  "**Table 9.** PWS in heels vs flats: each participant's heels - flats difference, averaged across the sessions with both conditions (All sessions) and within each session.",
  "",
  md_table(tbl_pws_footwear),
  "**Table 10.** PWS in heels, Pre vs Post. The test across all participants is inferential; within-group tests are descriptive (min. attainable P = 0.125).",
  "",
  md_table(tbl_pws_prepost),
  "**Table 11.** PWS compared with the 1.3 m/s speed of the walking trials analyzed in Q2: each participant's PWS - 1.3 m/s, averaged across sessions (All sessions) and within each session.",
  "",
  md_table(tbl_pws_trial),
  ""
)
summary_file <- file.path(repo_dir, "output", "statistics_summary.md")
writeLines(summary_lines, summary_file)

# Machine-readable copies of the tables in the sheet
write_csv(perm_results, file.path(table_dir, "permutation_tests.csv"))
write_csv(footwear_by_time, file.path(table_dir, "footwear_tests_by_visit.csv"))
write_csv(select(q2_summary, -n_levels), file.path(table_dir, "footwear_tests.csv"))
write_csv(reg_results, file.path(table_dir, "regressions.csv"))


# Report where the output was written, so it is clear which copy of the
# repository was run
message("Figures saved to: ", normalizePath(fig_dir),
        "\nTables saved to:  ", normalizePath(table_dir),
        "\nSummary sheet:    ", normalizePath(summary_file))

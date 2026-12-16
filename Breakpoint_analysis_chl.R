##Breakpoint analysis for chlorophyll

#load packages

library(tidyverse)
library(lubridate)
library(zoo)
library(strucchange)
library(changepoint)
library(purrr)

#Load in data - full time series
dat <- read.csv('coastal_data_month3.csv')
#Taylor Slough flows and stage
tsflow <- read.csv('Data/Taylor_bridge_flow.csv')
tsstage <- read.csv('Data/Taylor_bridge_stage.csv')
marsh <- read.csv('Data/clean/Marsh_CHP_rain.csv')
head(marsh)

#set up dataset
#Time column - monthly
dat$date <- ymd(dat$date)
str(dat)

tsflow$date <- mdy(tsflow$Daily.Date)
tsstage$date <- mdy(tsstage$Daily.Date)
str(tsflow)

marshstage <- marsh %>% dplyr::filter(DBKEY == 'meanstage') %>% mutate(date = mdy(Daily.Date))

#reduce columns, remove NAs at beginning, fill in NAs
dat2 <- dat %>% dplyr::select(date, gchl, rchl, gargrabchl)
head(dat2)
#chlorophyll data is not viable before 2011. subset
dat2 <- dat2 %>% dplyr::filter(date > ymd('2010-10-01')) %>% dplyr::filter(date < ymd('2025-01-01'))

dat_int <- dat2 %>% dplyr::select(-date) %>% 
  mutate(across(everything(), ~ na.approx(., na.rm = FALSE)))

dat_date <- dat2 %>% dplyr::select(date)

dat3 <- cbind(dat_date, dat_int)
str(dat3)

ggplot()+
  geom_line(data = dat3, aes(x = date, y = rchl))

ggplot()+
  geom_line(data = tsflow, aes(x = date, y = Data.Value))
ggplot()+
  geom_line(data = tsstage, aes(x = date, y = Data.Value))

# --- Helper: manual AIC/BIC for piecewise-constant means (k = 0..K) ---
# BIC_k = n*log(RSS_k/n) + (k+1)*log n ; AIC_k = n*log(RSS_k/n) + 2*(k+1)
segmented_rss <- function(y, break_idx) {
  y <- as.numeric(y)
  n <- length(y)
  if (n == 0) return(NA_real_)
  cuts <- c(0L, sort(as.integer(break_idx)), n)
  rss <- 0
  for (j in seq_len(length(cuts) - 1L)) {
    idx <- (cuts[j] + 1L):cuts[j + 1L]
    mu  <- mean(y[idx])
    rss <- rss + sum((y[idx] - mu)^2)
  }
  rss
}

bic_aic_manual <- function(y, h = 12, K = 6) {
  y <- as.numeric(y)
  y <- y[is.finite(y)]
  n <- length(y)
  if (n < 2*h) {
    K_cap <- 0L
  } else {
    K_cap <- min(K, max(0L, floor(n / h) - 1L))
  }
  
  # k = 0
  rss0 <- sum((y - mean(y))^2)
  out <- tibble::tibble(
    k = 0L,
    rss = rss0,
    p   = 1L,
    AIC = n*log(rss0/n) + 2*1L,
    BIC = n*log(rss0/n) + log(n)*1L
  )
  
  if (K_cap == 0L) return(out)
  
  fits <- purrr::map(1:K_cap, function(k) {
    bp <- tryCatch(strucchange::breakpoints(y ~ 1, h = h, breaks = k), error = function(e) NULL)
    if (is.null(bp) || any(is.na(bp$breakpoints))) {
      return(tibble::tibble(k = k, rss = NA_real_, p = k+1L, AIC = NA_real_, BIC = NA_real_))
    }
    rssk <- segmented_rss(y, bp$breakpoints)
    tibble::tibble(
      k = k,
      rss = rssk,
      p   = k + 1L,
      AIC = n*log(rssk/n) + 2*(k+1L),
      BIC = n*log(rssk/n) + log(n)*(k+1L)
    )
  })
  
  dplyr::bind_rows(out, dplyr::bind_rows(fits))
}
# ---- Breakpoint analysis (with optional STL deseasoning) ----
breakpoint_analysis_chl <- function(
    data,
    date_col = "date",
    value_col = "chl",
    min_seg_months = 12,
    max_breaks = 5,
    deseason_stl = TRUE,
    ic = c("BIC","AIC")      # choose which IC selects the # of breaks (for mean model)
){
  ic <- match.arg(ic)
  
  library(tidyverse); library(lubridate); library(zoo)
  library(strucchange); library(changepoint)
  
  # ---- Monthly regularization ----
  dat <- data %>%
    mutate(.date = as.Date(.data[[date_col]]),
           .value = as.numeric(.data[[value_col]])) %>%
    filter(!is.na(.date)) %>%
    mutate(.ym = as.yearmon(.date)) %>%
    group_by(.ym) %>%
    summarize(chl = mean(.value, na.rm = TRUE), .groups = "drop") %>%
    arrange(.ym)
  
  full_ym <- seq(min(dat$.ym), max(dat$.ym), by = 1/12)
  monthly <- tibble(.ym = full_ym) %>%
    left_join(dat, by = ".ym") %>%
    mutate(date = as.Date(.ym))
  
  df_clean <- monthly %>% drop_na(chl) %>% mutate(t_idx = row_number())
  n <- nrow(df_clean)
  max_feasible <- max(0L, floor(n / min_seg_months) - 1L)
  cap_b <- min(max_breaks, max_feasible)
  
  # ---- Series for mean-shift model (optional STL deseason) ----
  y_for_mean <- df_clean$chl
  if (deseason_stl) {
    ts_chl <- ts(df_clean$chl, frequency = 12)
    stl_fit <- stl(ts_chl, s.window = "periodic", robust = TRUE)
    y_for_mean <- as.numeric(ts_chl - stl_fit$time.series[, "seasonal"])
  }
  
  # If no breaks are feasible, return early (cleanly)
  if (cap_b == 0L) {
    base <- ggplot(monthly, aes(date, chl)) + geom_line(linewidth = 0.7) +
      theme_classic() + labs(x = NULL, y = "Chlorophyll")
    return(list(
      monthly_data = monthly,
      results_mean = tibble(method="strucchange_mean", break_id=integer(), index=integer(),
                            date=as.Date(character()), ci_lower=as.Date(character()),
                            ci_upper=as.Date(character()), n_breaks=0),
      results_trend = tibble(method="strucchange_trend", break_id=integer(), index=integer(),
                             date=as.Date(character()), ci_lower=as.Date(character()),
                             ci_upper=as.Date(character()), n_breaks=0),
      results_changepoint = tibble(method="changepoint_PELT_mean",
                                   break_id=integer(), index=integer(), date=as.Date(character())),
      ic_curves_mean  = tibble(n_breaks = 0L, BIC = NA_real_, AIC = NA_real_, model = "mean"),
      ic_curves_trend = tibble(n_breaks = 0L, BIC = NA_real_, AIC = NA_real_, model = "trend"),
      test_global_mean  = tibble(test="supF", statistic=NA_real_, p_value=NA_real_),
      test_global_trend = tibble(test="supF", statistic=NA_real_, p_value=NA_real_),
      plot_mean  = base + labs(title = "No feasible breaks given h"),
      plot_trend = base + labs(title = "No feasible breaks given h")
    ))
  }
  
  # ---- MEAN MODEL: manual ICs over k = 0..cap_b ----
  ics_mean <- bic_aic_manual(y_for_mean, h = min_seg_months, K = cap_b)
  k_sel_mean <- with(ics_mean, if (ic == "BIC") k[which.min(BIC)] else k[which.min(AIC)])
  
  # Global supF (H0: no break) on the *path* up to cap_b (for a p-value)
  bp_mean_path <- breakpoints(y_for_mean ~ 1, h = min_seg_months, breaks = cap_b)
  test_global_mean <- {
    out <- tryCatch(sctest(bp_mean_path, type = "supF"), error = function(e) NULL)
    if (is.null(out)) tibble(test="supF", statistic=NA_real_, p_value=NA_real_)
    else tibble(test="supF", statistic=unname(out$statistic), p_value=unname(out$p.value))
  }
  
  # Fit at selected k (if > 0) and extract CI table
  bp_mean <- if (k_sel_mean > 0L)
    breakpoints(y_for_mean ~ 1, h = min_seg_months, breaks = k_sel_mean) else NULL
  
  mean_tbl <- if (is.null(bp_mean)) {
    tibble(method = "strucchange_mean",
           break_id = integer(), index = integer(),
           date = as.Date(character()), ci_lower = as.Date(character()),
           ci_upper = as.Date(character()), n_breaks = 0L)
  } else {
    ci <- confint(bp_mean)$confint
    tibble(
      method   = "strucchange_mean",
      break_id = seq_along(bp_mean$breakpoints),
      index    = bp_mean$breakpoints,
      date     = df_clean$date[bp_mean$breakpoints],
      ci_lower = df_clean$date[pmax(ci[,1], 1)],
      ci_upper = df_clean$date[pmin(ci[,2], nrow(df_clean))],
      n_breaks = k_sel_mean
    )
  }
  
  # ---- TREND (slope) MODEL: keep original IC selection (quick) ----
  bp_trend_all <- breakpoints(df_clean$chl ~ df_clean$t_idx, h = min_seg_months, breaks = cap_b)
  bic_trnd <- BIC(bp_trend_all); aic_trnd <- AIC(bp_trend_all)
  k_sel_trend <- if (ic == "BIC") which.min(bic_trnd) - 1L else which.min(aic_trnd) - 1L
  
  test_global_trend <- {
    out <- tryCatch(sctest(bp_trend_all, type = "supF"), error = function(e) NULL)
    if (is.null(out)) tibble(test="supF", statistic=NA_real_, p_value=NA_real_)
    else tibble(test="supF", statistic=unname(out$statistic), p_value=unname(out$p.value))
  }
  
  bp_trend <- if (k_sel_trend > 0L)
    breakpoints(df_clean$chl ~ df_clean$t_idx, h = min_seg_months, breaks = k_sel_trend) else NULL
  
  trend_tbl <- if (is.null(bp_trend)) {
    tibble(method = "strucchange_trend",
           break_id = integer(), index = integer(),
           date = as.Date(character()), ci_lower = as.Date(character()),
           ci_upper = as.Date(character()), n_breaks = 0L)
  } else {
    ci <- confint(bp_trend)$confint
    tibble(
      method   = "strucchange_trend",
      break_id = seq_along(bp_trend$breakpoints),
      index    = bp_trend$breakpoints,
      date     = df_clean$date[bp_trend$breakpoints],
      ci_lower = df_clean$date[pmax(ci[,1], 1)],
      ci_upper = df_clean$date[pmin(ci[,2], nrow(df_clean))],
      n_breaks = k_sel_trend
    )
  }
  
  # ---- PELT cross-check (mean, raw series) ----
  cp <- tryCatch(changepoint::cpt.mean(df_clean$chl, method = "PELT",
                                       penalty = "MBIC", minseglen = min_seg_months, class = TRUE),
                 error = function(e) NULL)
  cpt_tbl <- tibble(
    method = "changepoint_PELT_mean",
    break_id = if (is.null(cp)) integer() else seq_along(cpts(cp)),
    index    = if (is.null(cp)) integer() else cpts(cp),
    date     = if (is.null(cp)) as.Date(character()) else df_clean$date[cpts(cp)]
  )
  
  # ---- IC curves for output ----
  ic_curves_mean <- ics_mean %>%
    transmute(n_breaks = k, BIC, AIC, model = "mean")
  
  ic_curve_trend <- tibble(
    n_breaks = 0:cap_b,
    BIC = bic_trnd,
    AIC = aic_trnd,
    model = "trend"
  )
  
  # ---- Plots ----
  base <- ggplot(monthly, aes(date, chl)) + geom_line(linewidth = 0.7) +
    theme_classic() + labs(x = NULL, y = "Flow (CFS)")
  
  p_mean <- base +
    { if (nrow(mean_tbl)) geom_rect(data = mean_tbl, aes(xmin = ci_lower, xmax = ci_upper, ymin = -Inf, ymax = Inf),
                                    inherit.aes = FALSE, alpha = 0.12) } +
    { if (nrow(mean_tbl)) geom_vline(data = mean_tbl, aes(xintercept = as.numeric(date)), linetype = 2, color = 'red') } +
    labs(title = paste0("Mean-shift breaks (", if (deseason_stl) "STL-deseasoned" else "raw",
                        ", IC=", ic, ", h=", min_seg_months, ")"))
  
  p_trend <- base +
    { if (nrow(trend_tbl)) geom_rect(data = trend_tbl, aes(xmin = ci_lower, xmax = ci_upper, ymin = -Inf, ymax = Inf),
                                     inherit.aes = FALSE, alpha = 0.12) } +
    { if (nrow(trend_tbl)) geom_vline(data = trend_tbl, aes(xintercept = as.numeric(date)), linetype = 2, color = 'red') } +
    labs(title = paste0("Trend (slope) breaks (raw, IC=", ic, ", h=", min_seg_months, ")"))
  
  # ---- Return ----
  list(
    monthly_data = monthly,
    results_mean = mean_tbl,
    results_trend = trend_tbl,
    results_changepoint = cpt_tbl,
    ic_curves_mean  = ic_curves_mean,
    ic_curves_trend = ic_curve_trend,
    test_global_mean  = test_global_mean,
    test_global_trend = test_global_trend,
    plot_mean = p_mean,
    plot_trend = p_trend
  )
}

#run the breakpoint analysis - garfield
out_bic <- breakpoint_analysis_chl(
  dat3, date_col="date", value_col="gargrabchl",
  min_seg_months=12, max_breaks=1,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$results_mean
out_bic$plot_mean

df_clean <- out_bic$monthly_data %>% tidyr::drop_na(chl)
ts_chl   <- ts(df_clean$chl, frequency = 12)
stl_fit  <- stl(ts_chl, s.window = "periodic", robust = TRUE)
y_deseas <- as.numeric(ts_chl - stl_fit$time.series[, "seasonal"])

fs <- strucchange::Fstats(y_deseas ~ 1, from = 12 / length(y_deseas))
plot(fs)


#run the breakpoint analysis - tsflow

#monthly
tsflow$month <- format(as.Date(tsflow$date, format = '%Y-%m-%d'), format = '%Y-%m-01')
str(tsflow)
tsflowmonth <- tsflow %>% group_by(month) %>% summarize(mean = mean(Data.Value), max = max(Data.Value), sum = sum(Data.Value)) %>% mutate(month = ymd(month))



out_bic <- breakpoint_analysis_chl(
  tsflowmonth, date_col="month", value_col="mean",
  min_seg_months=12, max_breaks=6,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$ic_curves_mean   
out_bic$results_mean
out_bic$plot_mean

#6 breakpoints

#monthly max
out_bic <- breakpoint_analysis_chl(
  tsflowmonth, date_col="month", value_col="max",
  min_seg_months=12, max_breaks=8,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$ic_curves_mean   
out_bic$results_mean
out_bic$plot_mean

#4 breakpoints

#monthly sum
out_bic <- breakpoint_analysis_chl(
  tsflowmonth, date_col="month", value_col="sum",
  min_seg_months=12, max_breaks=8,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$ic_curves_mean   
out_bic$results_mean
out_bic$plot_mean


#run the breakpoint analysis - tsstage
out_bic <- breakpoint_analysis_chl(
  tsstage, date_col="date", value_col="Data.Value",
  min_seg_months=12, max_breaks=6,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$ic_curves_mean   
out_bic$results_mean
out_bic$test_global_mean

#No breakpoints

#run the breakpoint analysis - marsh stage
out_bic <- breakpoint_analysis_chl(
  marshstage, date_col="date", value_col="Data.Value",
  min_seg_months=12, max_breaks=6,
  deseason_stl=TRUE, ic="BIC"
)

out_bic$ic_curves_mean   
out_bic$results_mean
out_bic$test_global_mean

#No breakpoints

# ---- Chlorophyll breakpoint tests + summary plots: one pass per site ----
# The loop below repeats the same analysis for each site in `sites`.
# Everything is computed from the test objects; nothing is typed in by hand.
# Results are stored in `site_res[["rchl"]]`, `site_res[["gchl"]]`, etc.
# (breakpoint results, supF test, Chow tests, segment summary, residual tests, plots).

# --- analysis settings (CHANGE these) ---
sites        <- c(rchl = "Rankin", gchl = "Garfield")  # column in dat3 = label used in plot axes/titles
h            <- 12           # min_seg_months: minimum months per segment
max_breaks_r <- 6            # max # of breaks the BIC search may consider
sig_level    <- 0.05         # significance level for the supF and Ljung-Box flags
lb_lag       <- 12           # Ljung-Box lag (12 = one year)

# --- plot settings (CHANGE these) ---
use_ar1_se   <- TRUE         # TRUE: segment-mean error bands use the autocorrelation-adjusted SE
col_series   <- "darkgreen"  # chlorophyll time series
# Break/marker colors use the Okabe-Ito colorblind-safe palette (blue, orange, grey);
# lines also differ by linetype (solid vs dashed), so the meaning doesn't rely on color alone.
col_sig      <- "#0072B2"    # breaks whose F exceeds the supF critical value (blue)
col_nonsig   <- "#999999"    # breaks whose F is below the critical value (grey)
col_supf     <- "#E69F00"    # supF peak marker (orange)
band_mult    <- 1.96         # error band = mean +/- band_mult * SE (1.96 ~ 95%)
base_size    <- 12           # plot font size
x_break_by   <- "4 months"   # x-axis tick spacing: "4 months" = 3 per year, "6 months" = 2 per year
x_label_fmt  <- "%b %Y"      # tick label format (e.g. "Jun 2016"); "%b '%y" gives "Jun '16"
y_units      <- "µg/L"  # y-axis units shown in the label (µ = micro sign); "µg L⁻¹" gives µg L⁻¹

site_res <- list()           # filled by the loop

for (col in names(sites)) {
  site <- sites[[col]]
  cat("\n==========", site, "(", col, ") ==========\n")

  # ---- Breakpoint run for this site ----
  # (run separately for each site so the tests below use that site's own breaks)
  out_site <- breakpoint_analysis_chl(
    dat3, date_col = "date", value_col = col,
    min_seg_months = h, max_breaks = max_breaks_r,
    deseason_stl = TRUE, ic = "BIC"
  )
  print(out_site$results_mean)

  # Break indices from the selected model (row positions in the monthly series)
  idx_breaks <- sort(out_site$results_mean$index)

  # 1) Monthly regularization (same as function)
  m_dat <- dat3 %>%
    select(date, value = all_of(col)) %>%
    mutate(date = as.Date(date),
           ym   = as.yearmon(date)) %>%
    group_by(ym) %>%
    summarise(chl = mean(value, na.rm = TRUE), .groups = "drop") %>%
    arrange(ym) %>%
    mutate(date = as.Date(ym))

  y_raw <- m_dat$chl
  ok    <- is.finite(y_raw)
  y_raw <- y_raw[ok]
  dates <- m_dat$date[ok]
  n     <- length(y_raw)

  # deseason to match the function's run (STL, periodic seasonal)
  ts_chl  <- ts(y_raw, frequency = 12)
  stl_fit <- stl(ts_chl, s.window = "periodic", robust = TRUE)
  y_ds    <- as.numeric(ts_chl - stl_fit$time.series[, "seasonal"])

  # Sanity check: these dates should match out_site$results_mean$date.
  # If they differ, the index bookkeeping between this block and the function has drifted.
  if (length(idx_breaks) > 0 && !all(dates[idx_breaks] == sort(out_site$results_mean$date))) {
    warning(site, ": break dates in the loop differ from the function output; check indexing.")
  }

  # 2) Global supF test for >= 1 break (respect h via trimming)
  fs <- Fstats(y_ds ~ 1,
               from = h / n,             # trim so each side has at least h points
               to   = 1 - h / n)
  supF <- sctest(fs, type = "supF")
  print(supF)

  # 2b) F statistic over time: F for a single mean shift at each candidate date.
  #     The peak is the supF statistic; the dashed line is the 5% supF critical value.
  #     Note: this is a single-break scan, so a second real break can be hidden
  #     in the shadow of the largest peak.
  fs_df <- tibble(
    index = round(as.numeric(time(fs$Fstats)) * n),   # Fstats time is scaled 0-1; convert to row index
    Fstat = as.numeric(fs$Fstats)
  ) %>%
    mutate(date = dates[index])

  fs_crit <- boundary(fs)[1]                           # 5% critical value (constant for supF)
  cat("supF =", round(supF$statistic, 2), " p =", signif(supF$p.value, 3),
      " critical =", round(fs_crit, 2),
      " peak date =", format(fs_df$date[which.max(fs_df$Fstat)]), "\n")

  fs_plot <- ggplot(fs_df, aes(x = date, y = Fstat)) +
    geom_line(linewidth = 0.7) +
    geom_hline(yintercept = fs_crit, linetype = 2) +
    geom_vline(xintercept = dates[idx_breaks], color = col_sig, linetype = 3) +
    labs(x = NULL, y = "F statistic (mean shift at date)",
         title = paste0(site, " chlorophyll: F statistic over time"),
         subtitle = "Dashed = 5% supF critical value; blue dotted = BIC-selected breaks") +
    theme_classic()
  print(fs_plot)
  ggsave(paste0("plots/", col, "_Fstat_over_time.png"), fs_plot, width = 8, height = 4.5, dpi = 300)

  # 3) Chow tests at the detected breakpoints (descriptive only: the break dates were
  #    chosen from the data, so these p-values are optimistic. See supF above.)
  # keep only admissible break points (enough data on both sides)
  valid_idx <- idx_breaks[idx_breaks > h & idx_breaks < (n - h)]

  chow_tbl <- tibble(
    index = valid_idx,
    date  = dates[valid_idx]
  ) %>%
    mutate(
      test      = map(index, ~ sctest(y_ds ~ 1, type = "Chow", point = .x)),
      statistic = map_dbl(test, ~ unname(.x$statistic)),
      p_value   = map_dbl(test, ~ unname(.x$p.value)),
      p_adj_BH  = p.adjust(p_value, method = "BH")  # optional multiple-testing adjust
    ) %>%
    select(-test)
  print(chow_tbl)

  # Build segment boundaries from breaks
  cuts <- c(0, idx_breaks, n)
  seg_summary <- purrr::map_dfr(seq_len(length(cuts) - 1), function(j) {
    idx <- (cuts[j] + 1):cuts[j + 1]
    tibble(
      segment = j,
      start   = dates[min(idx)],
      end     = dates[max(idx)],
      n       = length(idx),
      mean_ds = mean(y_ds[idx]),         # deseasoned mean
      sd_ds   = sd(y_ds[idx]),
      se_ds   = sd_ds / sqrt(n)
    )
  }) %>%
    mutate(delta_from_prev = mean_ds - dplyr::lag(mean_ds),
           pct_change      = 100 * delta_from_prev / dplyr::lag(mean_ds))
  print(seg_summary)

  # 4) Overall test: does a piecewise-constant mean fit better than one overall mean?
  #    (nested-model F-test; same caveat as Chow: breaks were chosen from the data)
  seg_id    <- factor(rep(seq_len(length(cuts) - 1), times = diff(cuts)))
  fit_null  <- lm(y_ds ~ 1)
  fit_seg   <- lm(y_ds ~ seg_id)
  anova_seg <- anova(fit_null, fit_seg)
  print(anova_seg)
  cat("R-squared of segmented-mean model:", round(summary(fit_seg)$r.squared, 3), "\n")

  # 5) Residual diagnostics: are the errors independent? (assumption behind the
  #    Bai CIs, supF and Chow p-values)
  res_seg <- residuals(fit_seg)
  lb      <- Box.test(res_seg, lag = lb_lag, type = "Ljung-Box")
  print(lb)
  r1 <- acf(res_seg, plot = FALSE)$acf[2]
  cat("Lag-1 autocorrelation of residuals:", round(r1, 3), "\n")

  # Save the residual ACF plot (png, in the plots folder)
  png(paste0("plots/", col, "_breakpoint_residual_acf.png"), width = 1600, height = 1000, res = 200)
  acf(res_seg, lag.max = 24, main = paste0("ACF of residuals, segmented-mean model (", col, ")"))
  dev.off()

  # Lag-1 autocorrelation -> effective-sample-size factor, used only to widen the
  # segment-mean error bands in the summary plot (use_ar1_se above).
  n_eff_factor <- max((1 - r1) / (1 + r1), 0.05)      # floor avoids dividing by ~0

  # ---- Summary plot ----
  # Monthly series actually used in the tests
  ts_df <- tibble(date = dates, value = y_raw)

  # Segment means with error bands (from seg_summary)
  seg_plot <- seg_summary %>%
    mutate(se_used = if (use_ar1_se) se_ds / sqrt(n_eff_factor) else se_ds,
           lo = mean_ds - band_mult * se_used,
           hi = mean_ds + band_mult * se_used)

  # Heights for the supF peak marker and the break F labels (above the data)
  y_top_val <- max(ts_df$value, na.rm = TRUE) * 1.05   # supF peak marker
  y_lab_val <- max(ts_df$value, na.rm = TRUE) * 1.14   # break F labels (above the marker)

  # One row per break: date, CI window, and the F statistic at the break date.
  # A break is flagged when its F exceeds the 5% supF critical value (fs_crit).
  # The Bai CI can be NA when the break is sharply located; treat as the break month itself.
  break_plot <- out_site$results_mean %>%
    arrange(index) %>%
    transmute(break_id, index, date,
              ci_lower = dplyr::coalesce(ci_lower, date),
              ci_upper = dplyr::coalesce(ci_upper, date)) %>%
    left_join(fs_df %>% select(index, Fstat), by = "index") %>%
    mutate(sig_label = if_else(Fstat > fs_crit, "F > critical", "F < critical"),
           f_text    = paste0("F = ", round(Fstat, 1)),
           y_lab     = y_lab_val)

  # supF peak: only drawn if the supF test itself is significant
  peak_row <- fs_df %>% slice_max(Fstat, n = 1, with_ties = FALSE) %>% mutate(y = y_top_val)
  supf_layers <- if (supF$p.value < sig_level) {
    list(
      geom_point(data = peak_row, aes(x = date, y = y, shape = "supF peak"),
                 fill = col_supf, color = "black", size = 4),
      geom_text(data = peak_row, aes(x = date, y = y, label = paste0("F = ", round(Fstat, 1))),
                hjust = 1.35, vjust = 0.4, size = 3)   # label sits to the LEFT of the marker
    )
  } else list()

  p_summary <- ggplot() +
    # segment-mean error bands, then the series, then the mean lines
    geom_rect(data = seg_plot, aes(xmin = start, xmax = end, ymin = lo, ymax = hi),
              fill = "black", alpha = 0.2) +
    geom_line(data = ts_df, aes(x = date, y = value), color = col_series) +
    geom_segment(data = seg_plot, aes(x = start, xend = end, y = mean_ds, yend = mean_ds),
                 linewidth = 1) +
    # break CI windows and break lines, styled by F vs. critical value
    geom_rect(data = break_plot,
              aes(xmin = ci_lower, xmax = ci_upper, ymin = -Inf, ymax = Inf, fill = sig_label),
              alpha = 0.15) +
    geom_vline(data = break_plot,
               aes(xintercept = date, color = sig_label, linetype = sig_label), linewidth = 0.8) +
    # break F labels: horizontal, in a band above the data, just right of each break line
    geom_text(data = break_plot, aes(x = date, y = y_lab, label = f_text),
              hjust = -0.1, vjust = 0.5, size = 3) +
    scale_y_continuous(limits = c(NA, y_lab_val * 1.05)) +   # headroom for the marker and labels
    scale_x_date(date_breaks = x_break_by, date_labels = x_label_fmt) +   # month ticks
    supf_layers +
    # limits fix the legend to both categories at every site, so the panel figure can share one legend
    scale_color_manual(values = c("F > critical" = col_sig, "F < critical" = col_nonsig),
                       limits = c("F > critical", "F < critical"),
                       name = "Break (F vs. supF critical)") +
    scale_fill_manual(values  = c("F > critical" = col_sig, "F < critical" = col_nonsig),
                      limits = c("F > critical", "F < critical"),
                      name = "Break (F vs. supF critical)") +
    scale_linetype_manual(values = c("F > critical" = "solid", "F < critical" = "dashed"),
                          limits = c("F > critical", "F < critical"),
                          name = "Break (F vs. supF critical)") +
    scale_shape_manual(values = c("supF peak" = 25), name = NULL) +
    labs(x = "Date", y = paste0(site, " chlorophyll (", y_units, ")")) +
    theme_classic(base_size = base_size) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))   # rotated so month labels fit
  print(p_summary)
  ggsave(paste0("plots/", col, "_breakpoints_summary.png"), p_summary, width = 10, height = 5, dpi = 300)

  # Keep everything for this site
  site_res[[col]] <- list(
    out = out_site, idx_breaks = idx_breaks, supF = supF, fs_df = fs_df, fs_crit = fs_crit,
    chow = chow_tbl, seg_summary = seg_summary, anova_seg = anova_seg,
    ljung_box = lb, lag1_autocorr = r1,
    plot_summary = p_summary, plot_fstat = fs_plot
  )
}

# Example: site_res$gchl$seg_summary, site_res$rchl$supF, site_res$gchl$plot_summary

# ---- Panel figure: one summary plot per site, stacked and tagged A, B ----
# Panels follow the order of `sites` (Rankin = A, Garfield = B). Uses the patchwork package.
panel_width   <- 10          # CHANGE: figure width (inches)
panel_height  <- 9           # CHANGE: figure height (inches)
panel_tag_fmt <- "A"         # panel tag style: "A" (A, B), "a" (a, b), or "1" (1, 2)

panel_plots <- lapply(site_res, function(x) x$plot_summary)   # list of ggplots, in site order
panel_fig <- patchwork::wrap_plots(panel_plots, ncol = 1) +
  patchwork::plot_layout(guides = "collect") +                 # one shared legend
  patchwork::plot_annotation(tag_levels = panel_tag_fmt)
print(panel_fig)

ggsave("plots/chl_breakpoints_panel.png", panel_fig,
       width = panel_width, height = panel_height, dpi = 300)

dat3 %>% filter(date > ymd('2016-06-01')) %>% summarize(meanr = mean(rchl), sdr = sd(rchl), n = length(rchl), se = sd(rchl)/sqrt(n))

?geom_hline
#garfield time series has 5 breakpoints, first one in 2016 most significant
#only highly significant breakpoint for rankin is 2016

##Correlation between rchl and area
#### Load data#####

dat <- read.csv(file = 'Data/Clean/sat_dat_usf.csv')

#Change character column to date
dat <- dat %>%
  mutate(
    year = str_extract(source_file, "^\\d{4}"),
    month = str_extract(source_file, "(?<=_)\\d{2}(?=_)"),
    date = ymd(paste(year, month, "01", sep = "-"))
  )

str(dat)

dat1 <- dat[-c(97:112), ]
dat_sat <- dat1 %>% mutate(logarea = log(total_area_m2))
ggplot()+
  geom_line(data = dat_sat, aes(x = date, y = total_area_m2))+
  theme_classic()

dat <- read.csv(file = 'coastal_data_month.csv')

dat <- dat %>% dplyr::select(-c(oflow, omaxstage, omeanstage, ominstage, wflow, wmeanstage, gNN, gNO3, gNO2, gAP, gOP, rNN, rNO3, rNO2, rAP, rOP, gchlb, rchlb))

str(dat)

str(dat_sat)
dat$date <- ymd(dat$date)

dat_all <- merge(dat_sat, dat, by = 'date')
head(dat_all)
model <- lm(total_area_m2 ~ rchl, data = dat_all)
summary(model)
model1 <- lm(total_area_m2 ~ gchl, data = dat_all)
summary(model1)
model2 <- lm(rchl ~ gchl, data = dat_all)
summary(model2)

ggplot()+
  geom_smooth(data = dat_all, aes(x = rchl, y = total_area_m2), method = 'lm')+
  geom_point(data = dat_all, aes(x = rchl, y = total_area_m2))+
  theme_classic()

ggplot()+
  geom_smooth(data = dat_all, aes(x = gchl, y = total_area_m2), method = 'lm')+
  geom_point(data = dat_all, aes(x = gchl, y = total_area_m2))+
  theme_classic()

ggplot()+
  geom_smooth(data = dat_all, aes(x = gchl, y = rchl), method = 'lm')+
  geom_point(data = dat_all, aes(x = gchl, y = rchl))+
  theme_classic()
#plot
dat <- read.csv('Data/GB_grab_chl_91-06.csv')
head(dat)
dat <- dat %>% dplyr::filter(Value > 0)

dat$Collection_Date <- ymd(dat$Collection_Date)
ggplot(data = dat)+
  geom_line(aes(x = Collection_Date, y = Value), color = 'red')+
  theme_classic()

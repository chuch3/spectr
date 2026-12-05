library(data.table)
library(ggplot2)
library(signal)
library(caTools)

random_state <- 42

amp_all <- readRDS("output/office_amp_all.rds")

sc_cols <- paste0("sc_", 1:52) # Subcarrier names

sid <- "office/2-3-7-2"
sc  <- "sc_10"

# ---------------------------------------------------------------------- #
# Data checks
# ---------------------------------------------------------------------- #

cat("\nNumber of missing values:", sum(is.na(amp_all[, ..sc_cols])), "\n")
cat("\nNumber of duplicated rows:", sum(duplicated(amp_all)), "\n")

# ---------------------------------------------------------------------- #
# Converting categorical strings to factors
# ---------------------------------------------------------------------- #

cat("\n=> Converting categorical to factors:\n")

amp_all[, activity := factor(activity,
    levels = c("arm_wave", "fall", "jump", "run", "squat", "turn", "walk"))] # nolint: indentation_linter, line_length_linter.

str(amp_all[, .SD, .SDcols = c("activity")])

# ---------------------------------------------------------------------- #
# Removing dead packets
# ---------------------------------------------------------------------- #

cat("\n=> Removing dead packets\n")

amp_all[, pkt_sd := apply(.SD, 1, sd), .SDcols = sc_cols]
n_before <- nrow(amp_all)
amp_all  <- amp_all[pkt_sd > 1e-6][, pkt_sd := NULL]

cat("Dead packets removed:", n_before - nrow(amp_all), "\n")

# NOTE: Since there are 5 zero packets across subcarriers, we can just remove it 
# jamp_all <- amp_all[rowSums(.SD == 0) == 0]
# cat("Packets dropped for zero subcarriers:", n_before - nrow(amp_all), "\n")

# ---------------------------------------------------------------------- #
# Removing dropout and saturated amplitudes from hardware errors.
# ---------------------------------------------------------------------- #

cat("\n=> Removing dropout and saturated packets\n")

# Per packet (row), count zero and saturated subcarriers
amp_all[, n_zero := rowSums(.SD == 0), .SDcols = sc_cols]
amp_all[, n_sat := rowSums(.SD >= 180), .SDcols = sc_cols]

cat("Packets with any zero:", amp_all[n_zero > 0, .N], "\n")
cat("Packets with any saturation:", amp_all[n_sat > 0, .N], "\n")

# Flag as dropout/saturation if more than 10% of subcarriers triggers
# Removing whole packets from few 0s is wasteful, since it
# its just hardware glitches in the data. It preservers minor glitches, 
# but removes clearly corrupted packets.

thresh <- ceiling(0.10 * length(sc_cols))

n_before <- nrow(amp_all)
amp_all  <- amp_all[n_zero <= thresh & n_sat <= thresh]

cat("Packets removed (dropout/saturated):", n_before - nrow(amp_all), "\n")

amp_all[, c("n_zero", "n_sat") := NULL] # Cleanup n_zero & n_sat column

# Packets were removed when >10% of subcarriers were zero or saturated, 
# to avoid discarding packets with isolated hardware glitches.

# ---------------------------------------------------------------------- #
# Resampling 100Hz
# ---------------------------------------------------------------------- #

cat("\n=> Resampling data to 100Hz \n\n")

target_hz <- 100

check_hz <- function(data) {
    # Check the actual rate of signal
    data[, .(n = .N,
                dur = max(time_sec) - min(time_sec),
                rate = (.N - 1) / (max(time_sec) - min(time_sec))),
            by = sample_id][, .(mean_rate = mean(rate), sd_rate = sd(rate))]
}

cat("Before 100hz resampling:\n")

check_hz(amp_all)

cat("\nTimestamp duplicates before resampling:\n")

amp_all[, .(time_sec_dups= .N - uniqueN(time_sec)), by = .(sample_id, activity) ][time_sec_dups > 0][order(-time_sec_dups)]

# WARN: May amplify the noise and blur the motion cues of the signal. Hence 94Hz is sufficient

# Since multiple packets can arrive at the same timestamp, duplicate
# timestamps will be collapsed by average subcarrier amplitudes before resampling.
# This requires averaging collapsed packets and interpolation between the samples 
# to extend the samples to 100Hz. So this is excluded.

cat("\nCollapsing time (ms) by mean\n")

# approx() requires an increasing time_sec to interpolate
amp_rs <- amp_all[order(sample_id, time_sec)][, {
  t_sec <- time_sec
  Y <- as.matrix(.SD[, sc_cols, with=FALSE])

  # Collapse duplicates across packets that share the same timestamp
  if (anyDuplicated(time_sec)) {
      Y <- rowsum(Y, group = time_sec, reorder = TRUE) / as.vector(table(time_sec))
      t_sec <- sort(unique(time_sec))
  }

  t_out <- seq(min(t_sec), max(t_sec), by = 1/target_hz)

  # Checks for duplicates, difference of seconds, dimensions
  # Ensure dimensions are following new Hz time steps and maintain sample dimensions
  stopifnot(length(t_sec) >= 2, # make sure no trail only have 1 timestamp
        !anyDuplicated(t_sec), all(diff(t_sec) > 0),
        nrow(Y) == length(t_sec), ncol(Y) == length(sc_cols))

  # Linearly interpolate the previous signal from old Hz into new 100Hz grid
  intrp <- apply(Y, 2, function(col)
      approx(t_sec, col, xout = t_out, method = "linear", rule = 2)$y)

  out <- data.table(time_sec = t_out)
  out[, (sc_cols) := as.data.table(intrp)]
  out
}, by = sample_id]

# When transforming old Hz to 100Hz, resampled length extends to ~1000. 
# Hence, we truncate it to 950 but we just demonstrate it now.

n_dup_time = nrow(amp_rs[, .(n = .N, n_unique = uniqueN(time_sec)), by = sample_id][n != n_unique])

cat("Timestamp duplicates after resampling:", n_dup_time, "\n")

cat("\nAfter 100hz resampling:\n")

# Should show 100hz mean and 0hz standardization
check_hz(amp_rs)

raw <- amp_all[sample_id == sid, .(time_sec, amp = get(sc), version = "Raw (~94 Hz)")]
rs  <- amp_rs [sample_id == sid, .(time_sec, amp = get(sc), version = "Resampled (100 Hz)")]

plot_dt <- rbind(raw, rs)

p <- ggplot(plot_dt, aes(time_sec, amp, colour = version)) +
  geom_line(linewidth = 0.6) +
  labs(title = paste("Raw vs resampled:", basename(sid), sc),
       subtitle = "Same signal resampled on a uniform 100 Hz grid",
       x = "Time (s)", y = "Amplitude", colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("output/raw_vs_resampled_overlay.png", p,
       width = 9, height = 4)

# ---------------------------------------------------------------------- #
# Outlier Spike Processing, Hampel filter per subcarrier per sample
# ---------------------------------------------------------------------- #

# The isolated outliers (spikes) are detected using local median and MAD
# within each subcarrier's time series. Flagged are replaced with
# local median instead of deleting , so each sample retains the
# 950-packet sequence for windowing.

cat("\n=> Hampel filter per subcarrier per sample\n\n")

set.seed(random_state)

rows_per_sample <- amp_all[, .(n_packets = .N), by = sample_id]
num_sc <- length(sc_cols)

# Median and MAD since large spike inflates mean and std.
# t0 = 3 for 3 * sd representing 99.7% of observations

hampel_core <- function(x, k, t0) {
    med <- runmed(x, k = 2*k + 1, endrule = "median")
    s <- caTools::runmad(x, k = 2*k + 1, center = med, constant = 1.4826)
    flag <- !is.na(s) & !is.nan(s) & s > 0 &
            !is.na(x) & abs(x - med) > t0 * s
    list(med = med, s = s, flag = flag)
}

hampel_filter <- function(x, k = 3, t0 = 3) {
    if (all(is.na(x))) return(x)
    h <- hampel_core(x, k, t0)
    x[h$flag] <- h$med[h$flag]
    x
}

count_hampel <- function(x, k = 3, t0 = 3) {
    if (all(is.na(x))) return(0)
    sum(hampel_core(x, k, t0)$flag)
}

hampel_bounds <- function(x, time_step = seq_along(x), k = 3, t0 = 3) {
    h <- hampel_core(x, k, t0)
    data.table(time_step = time_step, amp = x,
               median = h$med,
               lower = h$med - t0 * h$s,
               upper = h$med + t0 * h$s,
               outside = h$flag)
}

show_outliers <- function(data) {
    diag <- data[
        , .(n_outliers = sum(unlist(lapply(.SD, count_hampel))),
            n_packets = .N),
        by = .(sample_id, activity),
        .SDcols = sc_cols
    ]
    diag[, pct_outliers := n_outliers / (n_packets * num_sc) * 100]
    print(diag[order(-pct_outliers)])
}

plot_hampel <- function(data, sid, sc, out) {
    d <- data[sample_id == sid]
    stopifnot(nrow(d) > 0)

    b <- hampel_bounds(d[[sc]], d$time_step)

    p <- ggplot(b, aes(time_step)) +
      geom_ribbon(aes(ymin = lower, ymax = upper),
                  fill = "steelblue", alpha = 0.2) +
      geom_line(aes(y = amp), colour = "grey30") +
      geom_line(aes(y = median), colour = "black", linetype = "dashed") +
      geom_point(data = b[outside == TRUE], aes(y = amp),
                 colour = "red", size = 1.5) +
      labs(title = paste("Hampel Acceptance Band: ", sid),
           subtitle = "Red = outside band, blue ribbon = upper/lower limits",
           x = "Time step", y = "Amplitude") +
      theme_minimal()
    ggsave(out, p, width = 9, height = 4, dpi = 300)
    invisible(p)
}

cat("\nOutlier rate per sample per activity before Hampel:\n")

show_outliers(amp_all)

amp_hampel <- copy(amp_all)
amp_hampel[, (sc_cols) := lapply(.SD, hampel_filter),
           .SDcols = sc_cols, by = sample_id]

plot_hampel(amp_all, "office/2-3-2-2", sc, "output/hampel_before.png")
plot_hampel(amp_hampel, "office/2-3-2-2", sc, "output/hampel_after.png")

cat("\nOutlier rate per sample per activity after Hampel:\n")

show_outliers(amp_hampel)

# ---------------------------------------------------------------------- #
# Static Background Subtraction
# ---------------------------------------------------------------------- #

# ESP-Fi HAR contains no empty-room reference recording, so a true static
# background cannot be estimated. We then use the median of the 20%
# lowest-motion packets per trial as a pseudo-baseline for static background.

# NOTE: Maintains real amplitude units for "mean amplitude by activity"

cat("\n=> Static Background Subtraction (Median of 20% lowest-motion as quiet background)\n\n")

amp_bg <- copy(amp_hampel)

# Var(X) = E(X^2) − E(X)^2 instead of .SD table coercien, way faster bro
amp_bg[, pkt_sd := sqrt(rowMeans(.SD^2) - rowMeans(.SD)^2), .SDcols = sc_cols]
amp_bg[, (sc_cols) := lapply(.SD, function(v) {
    quiet <- pkt_sd <= quantile(pkt_sd, 0.2, na.rm = TRUE)
    v - median(v[quiet], na.rm = TRUE)
}), .SDcols = sc_cols, by = sample_id]
amp_bg[, pkt_sd := NULL]

# Every subcarrier's trial mean should now be around 0
chk <- amp_bg[, lapply(.SD, mean), .SDcols = sc_cols, by = sample_id]

cat("Max absolute trial mean amplitude after SBS:", max(abs(as.matrix(chk[, ..sc_cols]))), "\n")

# Variance must be unchanged from the subtraction shifts
var_before <- amp_hampel[, lapply(.SD, var), .SDcols = sc_cols, by = sample_id]
var_after  <- amp_bg[,  lapply(.SD, var), .SDcols = sc_cols, by = sample_id]

cat("Check variance identical:",
    isTRUE(all.equal(as.matrix(var_before[, ..sc_cols]),
                     as.matrix(var_after[, ..sc_cols]),
                     tolerance = 1e-10)), "\n")

# Check structure
stopifnot(nrow(amp_bg) == nrow(amp_hampel))
stopifnot(all(sapply(amp_bg[, ..sc_cols], is.numeric)))

# Plotting before and after static background subtraction
before <- amp_hampel[sample_id == sid, .(time_step, amp = get(sc), stage = "Raw")]
after  <- amp_bg[sample_id == sid, .(time_step, amp = get(sc), stage = "Background-subtracted")]
plot_dt <- rbind(before, after)

p1 <- ggplot(plot_dt, aes(time_step, amp, colour = stage)) +
  geom_line(linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(title = paste("Static background subtraction: ", basename(sid), sc),
       subtitle = "Raw amplitude is offset by empty room baseline, subtracted signal is centred on zero",
       x = "Time step", y = "Amplitude", colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("output/background_subtraction.png", p1, width = 9, height = 4, dpi = 300)

saveRDS(amp_bg, "output/amp_bg.rds")

# ---------------------------------------------------------------------- #
# Window Segementation
# ---------------------------------------------------------------------- #

# NOTE: Since the amplittude are non-stationary, we will use overlapping windows
# to compute descriptive statistics across the time steps.


# 50% overlap for 100 time step
# win_len <- 100
# step <- 50
#
# make_windows <- function(dt) {
#     n <- nrow(dt)
#     if (n < win_len) return(NULL)
#     starts <- seq(1, n - win_len + 1, by = step)
#     rbindlist(lapply(starts, function(s) {
#     w <- dt[s:(s + win_len - 1)]
#     w[, window_id := s]
#     w
#     }))
# }
#
# n_trials_before <- uniqueN(amp_bg$sample_id)
# amp_win <- amp_bg[, make_windows(.SD),
#                      by = .(sample_id, scenario, participant,
#                             activity, label, trial)]
# n_trials_after <- uniqueN(amp_win$sample_id)
# cat("Trials with windows:", n_trials_after, "of", n_trials_before, "\n")

# # Per-window statistics
# win_desc <- amp_win[, {
#   x <- unlist(.SD)
#   .(mean = mean(x), median = median(x), var = var(x),
#     skew = psych::skew(x), kurt = psych::kurtosi(x))
# }, by = .(sample_id, window_id, activity), .SDcols = sc_cols]
#
# # Activity-level report table
# report <- win_desc[, .(
#   mean_amp = mean(mean),
#   median_amp = median(median),
#   mean_skewness = mean(skew),
#   mean_kurtosis = mean(kurt),
#   mean_variance = mean(var),
#   iqr_mean = IQR(mean),
#   sd_mean = sd(mean),
#   n_windows = .N
# ), by = activity][order(-mean_amp)]
#
# print(report)

# win_sc <- amp_win[, {
#   m <- as.matrix(.SD)
#   .(
#     subcarrier = sc_cols,
#     mean  = colMeans(m),
#     sd    = apply(m, 2, sd), # applies over columns
#     range = apply(m, 2, function(v) diff(range(v))),
#     iqr   = apply(m, 2, IQR),
#     skew = psych::skew(m),
#     kurt = psych::kurtosi(m)
#   )
# }, by = .(sample_id, window_id, activity), .SDcols = sc_cols]
#
# win_desc <- win_sc[, .(
#   mean_amp   = mean(mean),
#   mean_sd    = mean(sd),
#   sd_sd      = sd(sd),
#   mean_range = mean(range),
#   mean_iqr   = mean(iqr)
# ), by = .(sample_id, window_id, activity)]
#
# report <- win_desc[, .(
#   mean_amp   = mean(mean_amp),
#   mean_sd    = mean(mean_sd),
#   sd_sd      = mean(sd_sd),
#   mean_range = mean(mean_range),
#   mean_iqr   = mean(mean_iqr),
#   n_windows  = .N
# ), by = activity][order(-mean_amp)]

# ---------------------------------------------------------------------- #
# Mild Savitzky–Golay Filter
# ---------------------------------------------------------------------- #

# NOTE: Remove jitters while maintaining shape of peaks as it smooths instead
# of replacing it like other smoothing filters like median filters

# args:
#   p = Polynomial order
#   n = Window length in packets, must be odd or greater than p

# sg_filter <- function(x, p = 3, n = 11) {
#   if (all(is.na(x))) return(x)
#   if (length(x) < n) return(x)
#   signal::sgolayfilt(x, p = p, n = n)
# }
#
# amp_sg <- copy(amp_bg)
#
# amp_sg[, (sc_cols) := lapply(.SD, sg_filter, p = 3, n = 11),
#        .SDcols = sc_cols, by = sample_id]
#
# # Check if structure changed
# stopifnot(nrow(amp_sg) == nrow(amp_bg))
# stopifnot(all(sapply(amp_sg[, ..sc_cols], is.numeric)))
#
# n_changed <- sum(abs(as.matrix(amp_sg[, ..sc_cols]) -
#                      as.matrix(amp_bg[, ..sc_cols])) > 1e-9)
#
# cat("Values changed by SG:", n_changed,
#     sprintf("(%.2f%%)\n", n_changed / (nrow(amp_bg) * length(sc_cols)) * 100))
#
# # Comparing features with/without smoothing
# feat_compare <- rbind(
#   amp_bg[, .(version = "Raw",
#               var = var(sc_10),
#               mad = mean(abs(diff(sc_10)))), by = .(sample_id, activity)],
#   amp_sg[,  .(version = "SG",
#               var = var(sc_10),
#               mad = mean(abs(diff(sc_10)))), by = .(sample_id, activity)]
# )
#
# # Relative change by activity
# feat_compare[, .(var_raw = mean(var[version == "Raw"]),
#                  var_sg  = mean(var[version == "SG"]),
#                  mad_raw = mean(mad[version == "Raw"]),
#                  mad_sg  = mean(mad[version == "SG"])),
#              by = activity][
#   , `:=`(var_change_pct = (var_sg - var_raw) / var_raw * 100,
#          mad_change_pct = (mad_sg - mad_raw) / mad_raw * 100)][
#   order(-mad_change_pct)]
#
# raw <- amp_bg[sample_id == sid, .(time_step, amp = get(sc), stage = "Raw")]
# sg  <- amp_sg[sample_id == sid, .(time_step, amp = get(sc), stage = "Savitzky–Golay")]
#
# plot_dt <- rbind(raw, sg)
#
# p1 <- ggplot(plot_dt, aes(time_step, amp, colour = stage)) +
#   geom_line(linewidth = 0.6) +
#   labs(title = paste("Savitzky–Golay smoothing —", basename(sid), sc),
#        subtitle = "p = 3, n = 11 (shape-preserving mild smoothing)",
#        x = "Time step", y = "Amplitude", colour = NULL) +
#   theme_minimal() +
#   theme(legend.position = "bottom")
#
# ggsave("output/sg_comparison.png", p1, width = 9, height = 4)
#
# # Zoom closer to the smoothed signal to see clearly 
# zoom <- plot_dt[time_step <= 150]
#
# p2 <- ggplot(zoom, aes(time_step, amp, colour = stage)) +
#   geom_line(linewidth = 0.7) +
#   labs(title = "Zoomed comparison (first 150 packets)",
#        x = "Time step", y = "Amplitude", colour = NULL) +
#   theme_minimal()
#
# ggsave("output/sg_zoom.png", p2, width = 9, height = 3.5, dpi = 300)

# WARN: Since SG smoothing was evaluated at p = 3, n = 11 but rejected
# as the mean absolute first fell to by 62–78% across activities, this
# shows that the high-frequency signals (fall/jump) would be erased.
# Features are then extracted from amp_bg (Hampel + background subtraction only)

# ---------------------------------------------------------------------- #
# CSI Scaling 
# ---------------------------------------------------------------------- #

# ---------------------------------------------------------------------- #
# Per Trial Level Z-score
# ---------------------------------------------------------------------- #

# Removes partipant/trial offset, to compare features better
amp_z <- amp_bg[, (sc_cols) := lapply(.SD, function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)),
                .SDcols = sc_cols, by = sample_id]

# ---------------------------------------------------------------------- #
# Spectral Features
# ---------------------------------------------------------------------- #

spec <- amp_bg[, {
  X <- as.matrix(.SD)
  sp <- apply(X, 2, function(v) Mod(fft(v - mean(v)))^2 / length(v))
  f  <- (0:(nrow(X)-1)) / nrow(X)
  bands <- list(
    bp_002 = mean(sp[f >= 0 & f < 0.02]),
    bp_005 = mean(sp[f >= 0.02 & f < 0.05]),
    bp_01  = mean(sp[f >= 0.05 & f < 0.1]),
    bp_02  = mean(sp[f >= 0.1 & f < 0.2]),
    bp_05  = mean(sp[f >= 0.2 & f < 0.5])
  )
  c(bands, list(centroid = sum(f * colMeans(sp)) / sum(colMeans(sp))))
}, .SDcols = sc_cols, by = .(sample_id, activity, label, scenario, participant)]

# confirm the five band names exist
print(spec)


# ---------------------------------------------------------------------- #
# Trial Level Features (560 samples (trial level) x number of features) & Merge
# ---------------------------------------------------------------------- #

feat <- amp_bg[, {
  X <- as.matrix(.SD)
  Xc <- X - colMeans(X)

  list(
    mean_amp    = mean(X),
    sd_amp      = sd(X),
    range_amp   = diff(range(X)),
    iqr_amp     = IQR(X),
    skew_amp    = psych::skew(X),
    kurt_amp    = psych::kurtosi(X),
    mad_amp     = mad(X),
    mean_absdiff = mean(abs(diff(X))),
    sd_diff      = sd(diff(X)),
    zcr          = mean(apply(Xc, 2, function(v) mean(diff(sign(v)) != 0))),
    ac1          = mean(apply(X, 2, function(v) cor(v[-1], v[-length(v)])))
  )
}, .SDcols = sc_cols, by = .(sample_id, activity, label, scenario, participant)]

# Combining descriptive, model, and spectral features
amp_trial <- merge(feat, spec,
                   by = c("sample_id","activity","label","scenario","participant"))

saveRDS(amp_trial, "output/amp_trial.rds")

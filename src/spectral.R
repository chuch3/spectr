library(data.table)
library(ggplot2)
library(signal)
library(caTools)
library(gsignal)
library(patchwork)

sc_cols <- paste0("sc_", 1:52) # Subcarrier names


# Spectral Analysis
#
# Identifying frequency bands trends across activities 
# 
# Feature extraction step to identify the correlation of sine and cosine functions of different
# frequency with the observed data. If a large correlation (sine or cosine coefficient) is identified, you can
# conclude that there is a strong periodicity of the respective frequency (or period) in the data.
#
# Ref: https://math.mcmaster.ca/~bolker/eeid/2010/Ecology/Spectral.pdf

amp_bg <- readRDS("output/amp_bg.rds")
amp_trial <- readRDS("output/amp_trial.rds")

spec <- amp_trial[, .(sample_id, activity, label, scenario, participant, bp_002, bp_005, bp_01, bp_02, bp_05)]

head(spec)

# Median packets per sec rate
rate_global <- amp_bg[, .(rate = (.N - 1) / (max(time_sec) - min(time_sec))),
                      by = sample_id][, median(rate)]
cat("Median sampling rate:", round(rate_global, 2), "Hz\n")   # ~97.9 Hz

psd_by_activity <- amp_bg[, {
  X  <- as.matrix(.SD)
  sp <- apply(X, 2, function(v) Mod(fft(v - mean(v)))^2 / length(v))
  data.table(freq_hz = (0:(nrow(X) - 1)) / nrow(X) * rate_global,
             power   = rowMeans(sp))
}, .SDcols = sc_cols, by = .(sample_id, activity)]

# Average over trials within each activity
psd_avg <- psd_by_activity[, .(power = mean(power)), by = .(activity, freq_hz)]

nyq <- rate_global / 2

p_psd <- ggplot(psd_avg[freq_hz > 0 & freq_hz <= nyq],
                aes(freq_hz, power, colour = activity)) +
  geom_line(linewidth = 0.8) +
  scale_y_log10() +
  labs(title = "Average power spectral density by activity",
       subtitle = sprintf("0-%.1f Hz (Nyquist = %.1f Hz)", nyq, nyq),
       x = "Frequency (Hz)", y = "Power (log scale)", colour = "Activity") +
  theme_minimal()

ggsave("output/psd_by_activity.png", p_psd, width = 9, height = 5)

spec_long <- melt(spec,
                  id.vars = c("sample_id", "activity", "label", "scenario", "participant"),
                  measure.vars = c("bp_002", "bp_005", "bp_01", "bp_02", "bp_05"),
                  variable.name = "band", value.name = "power")
spec_long[, activity := factor(activity,
    levels = c("squat", "arm_wave", "walk", "turn", "run", "jump", "fall"))]

p_band <- ggplot(spec_long, aes(activity, power)) +
  geom_boxplot(fill = "steelblue", outlier.size = 0.8) +
  facet_wrap(~ band, scales = "free_y", nrow = 1) +
  labs(title = "Band power distribution by activity",
       x = NULL, y = "Band power") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_log10()

ggsave("output/band_power_boxplots.png", p_band, width = 12, height = 4)

# ---------------------------------------------------------------------- #
# Spectral Entropy Features
# ---------------------------------------------------------------------- #

# Spectral Entropy is the information of the power across frequencies.
# For low entropy, power is focues on few frequencies (walking). High entropy for
# power spread on many frequencies (fall).

spectral_entropy <- function(x, rate) {
  s <- Mod(fft(x - mean(x)))^2 / length(x)
  f <- (0:(length(x) - 1)) / length(x) * rate
  keep <- f > 0 & f <= rate / 2
  s <- s[keep]
  p <- s / sum(s)
  p <- p[p > 0]
  -sum(p * log(p))
}

spec_entropy <- amp_bg[, {
  X <- as.matrix(.SD)
  ent <- apply(X, 2, function(v) spectral_entropy(v, rate_global))
  .(spec_entropy = mean(ent))
}, .SDcols = sc_cols,
   by = .(sample_id, activity, label, scenario, participant)]

head(spec_entropy)

# ---------------------------------------------------------------------- #
# Spectral Band Ratio Features
# ---------------------------------------------------------------------- #

# High ratio: most energy at high frequencies or low ratio: most energy at low frequencies 

bp_ratio <- function(x, rate, cut_hz = 10) {
  s <- Mod(fft(x - mean(x)))^2 / length(x)
  f <- (0:(length(x) - 1)) / length(x) * rate
  keep <- f > 0 & f <= rate / 2
  s <- s[keep]
  f <- f[keep]
  sum(s[f >= cut_hz]) / sum(s[f < cut_hz])
}

spec_ratio <- amp_bg[, {
  X <- as.matrix(.SD)
  .(bp_ratio_hi_lo = mean(apply(X, 2, function(v) bp_ratio(v, rate_global))))
}, .SDcols = sc_cols,
   by = .(sample_id, activity, label, scenario, participant)]

# ---------------------------------------------------------------------- #
# Spectrogram for Run, Fall, and Walk plots
# ---------------------------------------------------------------------- #

# For this spectrogram, uniform sample of 100hz is needed for the plotting 
# work. Since our original mean 94Hz is 6% noise from the linear interpolation
# of resampling, it is okay to be used for the spectogram. 

# WARN: Requires more thorough explanation of resampling -> slow drft (butterworth) 
# -> removing linear trend -> sample sc based on closest to median -> STFT (gotta 
# learn this shit) with windowed FFT with hanning -> converts to dB to represent 
# it in spectogram for 3 activites (run, walk, fall) (why this? because its all 
# heavy movement, so we can see the various types of affects on the spectogram 
# to understand the trend as a part of EDA. 

# Resampling to uniform 100Hz
resample_trial <- function(d, sc_cols, hz = 100) {
  tt <- d$time_sec
  Y  <- as.matrix(d[, ..sc_cols])

  if (anyDuplicated(tt)) {
    Y  <- rowsum(Y, group = tt, reorder = TRUE) / as.vector(table(tt))
    tt <- sort(unique(tt))
  }

  t_out <- seq(min(tt), max(tt), by = 1 / hz)
  Y_out <- apply(Y, 2, function(v) approx(tt, v, xout = t_out, rule = 2)$y)

  list(time = t_out, amp = Y_out)
}

prepare_trial <- function(Y, fs = 100, hp_hz = 0.5) {
  if (!is.null(hp_hz)) {
    bf <- signal::butter(2, hp_hz / (fs / 2), type = "high")
    Y <- apply(Y, 2, function(v) as.numeric(signal::filtfilt(bf, v)))
  }

  # Remove linear trend per subcarrier
  tt <- seq_len(nrow(Y))
  tt <- (tt - mean(tt)) / sd(tt)
  Y <- scale(Y, center = TRUE, scale = FALSE)
  beta <- colSums(Y * tt) / sum(tt^2)
  Y <- Y - outer(tt, beta)

  # Per-subcarrier z-score so one strong fade cannot dominate
  sds <- apply(Y, 2, sd)
  sds[!is.finite(sds) | sds < 1e-8] <- 1
  sweep(Y, 2, sds, "/")
}

stft_power <- function(Y, fs = 100, n = 128, overlap = 96, fmax = 20) {
  win  <- gsignal::hanning(n)
  step <- n - overlap
  starts <- seq(1, nrow(Y) - n + 1, by = step)
  stopifnot(length(starts) > 0L)

  P <- array(0, dim = c(n %/% 2 + 1, length(starts), ncol(Y)))

  for (j in seq_len(ncol(Y))) {
    S <- vapply(starts, function(s) {
      seg <- Y[s:(s + n - 1), j]
      seg <- seg - mean(seg)
      Mod(fft(seg * win))^2
    }, numeric(n))
    P[, , j] <- S[1:(n %/% 2 + 1), , drop = FALSE]
  }

  # Mean power across subcarriers.
  # For extra robustness, replace rowMeans() with a median across columns.
  P_bar <- matrix(
    rowMeans(matrix(P, nrow = dim(P)[1] * dim(P)[2])),
    nrow = dim(P)[1]
  )

  f <- (0:(n %/% 2)) * fs / n
  t <- (starts + n / 2 - 1) / fs
  keep <- f <= fmax

  list(power = P_bar[keep, , drop = FALSE],
       freq  = f[keep],
       time  = t)
}

trial_spectrogram <- function(d, sc_cols, fs = 100, hp_hz = 0.5,
                              n = 128, overlap = 96, fmax = 20) {
  rs <- resample_trial(d, sc_cols, hz = fs)
  Y  <- prepare_trial(rs$amp, fs = fs, hp_hz = hp_hz)
  sg <- stft_power(Y, fs = fs, n = n, overlap = overlap, fmax = fmax)

  dt <- data.table(
    time  = rep(sg$time, each = length(sg$freq)),
    freq  = rep(sg$freq, times = length(sg$time)),
    power = as.vector(sg$power)
  )
  dt[, db := 10 * log10(power + 1e-12)]
  dt[]
}

# Pick examples near the activity median motion energy, one per participant.
trial_motion <- amp_bg[
  activity %in% c("run", "fall", "walk"),
  .(motion = mean(vapply(.SD, function(v) sd(diff(v)), numeric(1)))),
  by = .(sample_id, activity, participant),
  .SDcols = sc_cols
]

pick_examples <- function(act, k = 3) {
  d <- trial_motion[activity == act]
  med <- median(d$motion)
  d[, dist := abs(motion - med)]
  d[order(dist)][, .SD[1], by = participant][order(dist)][
    seq_len(min(k, .N)), sample_id
  ]
}

example_ids <- rbindlist(lapply(c("run", "fall", "walk"), function(a) {
  data.table(activity = a, sample_id = pick_examples(a, 3))
}))
example_ids[, panel := paste0(activity, "\n", basename(sample_id))]

spec_dt <- rbindlist(lapply(seq_len(nrow(example_ids)), function(i) {
  trial_spectrogram(
    amp_bg[sample_id == example_ids$sample_id[i]],
    sc_cols
  )[, `:=`(
    activity = example_ids$activity[i],
    panel    = example_ids$panel[i]
  )]
}))

spec_dt[, panel := factor(panel, levels = example_ids$panel)]

lim <- quantile(spec_dt$db, c(0.02, 0.98), na.rm = TRUE)

p_spec <- ggplot(spec_dt, aes(time, freq, fill = db)) +
  geom_raster() +
  facet_wrap(~ panel, nrow = 3) +
  scale_fill_viridis_c(
    option = "magma",
    limits = lim,
    oob = scales::squish
  ) +
  coord_cartesian(ylim = c(0, 20)) +
  labs(
    title = "CSI amplitude spectrograms: run, fall, walk",
    subtitle = "Mean power across 52 subcarrier",
    x = "Time (s)",
    y = "Frequency (Hz)",
    fill = "Power (dB)"
  ) +
  theme_minimal(base_size = 10)

ggsave(
  "output/spectrogram_run_fall_walk.png",
  p_spec,
  width = 12,
  height = 8,
)

# ---------------------------------------------------------------------- #
# Merge into the model feature table
# ---------------------------------------------------------------------- #

amp_trial <- merge(amp_trial, spec_entropy,
                   by = c("sample_id","activity","label","scenario","participant"))

amp_trial <- merge(amp_trial, spec_ratio,
                   by = c("sample_id","activity","label","scenario","participant"))

saveRDS(amp_trial, "output/amp_trial.rds")

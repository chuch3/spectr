library(data.table)

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0) {
    dirname(normalizePath(sub("^--file=", "", hit[[1]])))
  } else {
    getwd()
  }
})

# Check for root directory
split <- "office"
root <- normalizePath(file.path(script_dir, "..", "dataset"), mustWork = TRUE)
env_dirs <- list.dirs(file.path(root, "ESP-Fi_dataset"), recursive = FALSE)
office_dir <- env_dirs[grepl("^EnvironmentNo\\.2", basename(env_dirs))]
stopifnot(length(office_dir) == 1)

# Collect all .csv filtes like python glob module
csv_files <- list.files(file.path(office_dir, "csv"),
                        pattern = "\\.csv$", full.names = TRUE)
stopifnot(length(csv_files) > 0L)

activity_by_id <- c("run", "walk", "jump", "squat", "arm_wave", "turn", "fall")
label_levels  <- c("arm_wave", "fall", "jump", "run", "squat", "turn", "walk")
sc_cols <- paste0("sc_", 1:52)

read_ESP_csv <- function(path) {
  dt <- fread(path, encoding = "UTF-8")

  # Drop blank rows / non-packet rows
  dt <- dt[type == "CSI_DATA" & nzchar(data)]
  # The samples must be 950 amplitudes following the specification
  stopifnot(nrow(dt) >= 950L)
  dt <- dt[1:950]

  # 52 x 2 (1 real + imaginary per subcarrier) = 104 amplitude numbers 
  clean <- gsub("\\[|\\]|\"", "", dt$data)
  parts <- strsplit(clean, ",", fixed = TRUE)
  stopifnot(all(lengths(parts) == 104L))

  vals <- matrix(
    as.numeric(unlist(parts, use.names = FALSE)),
    ncol = 104L, byrow = TRUE
  )

  # Computing sqrt(I^2 + Q^2) for 52 amplitudes per subcarrier
  amp <- sqrt(
    vals[, seq(1L, 104L, 2L), drop = FALSE]^2 +
    vals[, seq(2L, 104L, 2L), drop = FALSE]^2
  )
  colnames(amp) <- sc_cols

  # Applying regex over the path name to get sample info
  stem <- sub("\\.csv$", "", basename(path))
  f <- as.integer(strsplit(stem, "-", fixed = TRUE)[[1]])
  stopifnot(length(f) == 4L)

  # Map id to activity name
  activity <- activity_by_id[f[3]]

  dt[, ts := as.POSIXct(timestamp, format = "%Y-%m-%d %H:%M:%OS", tz = "UTC")]
  dt[, time_sec := as.numeric(ts - ts[1])]   # seconds from trial start

  out <- as.data.table(amp)
  out[, `:=`(
    time_step   = .I,
    time_sec    = dt$time_sec,
    rssi        = dt$rssi,
    noise_floor = dt$noise_floor,
    sample_id   = paste0(split, "/", stem),
    activity    = activity,
    label       = match(activity, label_levels) - 1L,

    # Taken from X-Y-Z-M format
    scenario    = f[1L],
    participant = f[2L],
    activity_id = f[3L],
    trial       = f[4L]
  )]
  out
}

amp_all <- rbindlist(
  lapply(csv_files, read_ESP_csv),
  use.names = TRUE
)

cat("Loaded", nrow(amp_all), "rows x", ncol(amp_all), "columns\n")
cat("Samples:", uniqueN(amp_all$sample_id), "\n")

out_dir <- file.path(script_dir, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(amp_all, file.path(out_dir, "office_amp_all.rds"))

# ---------------------------------------------------------------------- #
# Data Verification
# ---------------------------------------------------------------------- #

# 560 samples per scenario, so 2240 since 4 scenarios
cat("Number of unique samples:", amp_all[, uniqueN(sample_id)])

# Each sample has 950 rows
cat("\nNumber of rows per sample:", amp_all[, .N, by = sample_id][, range(N)])

head(amp_all)

dim(amp_all) # returns c(nrow, ncol)
str(amp_all) # column names, types, values

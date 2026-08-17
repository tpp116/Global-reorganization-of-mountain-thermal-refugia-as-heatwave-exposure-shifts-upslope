library(terra)

# ============================================================
# 1. Mask and align annual Tmax data
# ============================================================

# Data paths
base_dir <- "D:/tmax"  
# Daily Tmax data for 2015–2024

land_mask <- rast(
  "D:/heatwave_thresholds/land_mask.tif"
)
# Global land mask

masked_dir <- "D:/heatwave_thresholds/masked"
# Output directory for land-masked Tmax data

dir.create(
  masked_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Analysis period
years <- 2015:2024


# Process each year
for (year in years) {
  
  message("Processing year: ", year)
  
  # List all daily NetCDF files for the current year
  file_paths <- list.files(
    file.path(base_dir, as.character(year)),
    pattern = "\\.nc$",
    full.names = TRUE
  )
  
  # Sort files chronologically
  file_paths <- sort(file_paths)
  
  # Skip years without data
  if (length(file_paths) == 0) {
    warning(
      paste(
        "No data available for year",
        year,
        "- skipping."
      )
    )
    next
  }
  
  # Build the annual daily Tmax raster stack
  r_year <- lapply(
    file_paths,
    rast
  ) %>% do.call(c, .)
  
  # Resample to match the land-mask grid
  r_year_resampled <- resample(
    r_year,
    land_mask
  )
  
  # Mask non-land areas
  r_land <- mask(
    r_year_resampled,
    land_mask
  )
  
  # Save the land-masked annual Tmax data
  writeRaster(
    r_land,
    file.path(
      masked_dir,
      paste0("masked_", year, ".tif")
    ),
    overwrite = TRUE
  )
  
  gc()
}


# ============================================================
# 2. Heatwave metric functions
# ============================================================

library(dplyr)
library(magrittr)


# ------------------------------------------------------------
# Mean heatwave duration
# ------------------------------------------------------------

Heatwave_Duration <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  # Identify days exceeding the local heatwave threshold
  heat_dates <- which(t_seq > threshold)
  
  # Identify consecutive heatwave days
  heat_lags <- diff(heat_dates)
  
  heatwave_events <- split(
    heat_dates,
    cumsum(c(1, heat_lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  # Calculate mean event duration
  heatwave_duration <- lapply(
    heatwave_events,
    length
  ) %>%
    unlist() %>%
    mean()
  
  return(heatwave_duration)
}


# ------------------------------------------------------------
# Total heatwave days
# ------------------------------------------------------------

Heatwave_Total_Days <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  heat_dates <- which(t_seq > threshold)
  heat_lags <- diff(heat_dates)
  
  events <- split(
    heat_dates,
    cumsum(c(1, heat_lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  if (length(events) == 0) {
    return(0)
  }
  
  total_days <- sum(
    sapply(events, length)
  )
  
  return(total_days)
}


# ------------------------------------------------------------
# Cumulative heatwave intensity
# ------------------------------------------------------------

Heatwave_intensity <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  heat_dates <- which(t_seq > threshold)
  heat_lags <- diff(heat_dates)
  
  heatwave_events <- split(
    heat_dates,
    cumsum(c(1, heat_lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  heatwave_intensity <- lapply(
    heatwave_events,
    function(x) {
      mean(t_seq[x] - threshold) * length(x)
    }
  ) %>%
    unlist() %>%
    sum(na.rm = TRUE)
  
  return(heatwave_intensity)
}


# ------------------------------------------------------------
# Mean heatwave intensity
# ------------------------------------------------------------

Heatwave_MeanIntensity <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  heat_dates <- which(t_seq > threshold)
  heat_lags <- diff(heat_dates)
  
  events <- split(
    heat_dates,
    cumsum(c(1, heat_lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  if (length(events) == 0) {
    return(NA)
  }
  
  intensities <- sapply(
    events,
    function(x) {
      mean(t_seq[x] - threshold)
    }
  )
  
  return(
    mean(
      intensities,
      na.rm = TRUE
    )
  )
}


# ------------------------------------------------------------
# Maximum heatwave Tmax
# ------------------------------------------------------------

Heatwave_Tmax <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  heat_dates <- which(t_seq > threshold)
  heat_lags <- diff(heat_dates)
  
  events <- split(
    heat_dates,
    cumsum(c(1, heat_lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  if (length(events) == 0) {
    return(NA)
  }
  
  all_days <- unlist(events)
  
  return(
    max(
      t_seq[all_days],
      na.rm = TRUE
    )
  )
}


# ------------------------------------------------------------
# Slight heatwave frequency
# Duration: 3–4 days
# ------------------------------------------------------------

Slight_Heatwave_Frequency <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  dates <- which(t_seq > threshold)
  lags <- diff(dates)
  
  events <- split(
    dates,
    cumsum(c(1, lags != 1))
  ) %>%
    Filter(
      function(x) {
        length(x) >= 3 &&
          length(x) <= 4
      },
      .
    )
  
  return(length(events))
}


# ------------------------------------------------------------
# Moderate heatwave frequency
# Duration: 5–7 days
# ------------------------------------------------------------

Moderate_Heatwave_Frequency <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  dates <- which(t_seq > threshold)
  lags <- diff(dates)
  
  events <- split(
    dates,
    cumsum(c(1, lags != 1))
  ) %>%
    Filter(
      function(x) {
        length(x) >= 5 &&
          length(x) <= 7
      },
      .
    )
  
  return(length(events))
}


# ------------------------------------------------------------
# Severe heatwave frequency
# Duration: ≥8 days
# ------------------------------------------------------------

Severe_Heatwave_Frequency <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  dates <- which(t_seq > threshold)
  lags <- diff(dates)
  
  events <- split(
    dates,
    cumsum(c(1, lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 8,
      .
    )
  
  return(length(events))
}


# ------------------------------------------------------------
# Heatwave onset
# ------------------------------------------------------------

Heatwave_Begin <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  dates <- which(t_seq > threshold)
  lags <- diff(dates)
  
  events <- split(
    dates,
    cumsum(c(1, lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  return(
    ifelse(
      length(events) == 0,
      NA,
      min(events[[1]])
    )
  )
}


# ------------------------------------------------------------
# Heatwave termination
# ------------------------------------------------------------

Heatwave_End <- function(input_seq) {
  
  threshold <- input_seq[1]
  t_seq <- input_seq[-1]
  
  dates <- which(t_seq > threshold)
  lags <- diff(dates)
  
  events <- split(
    dates,
    cumsum(c(1, lags != 1))
  ) %>%
    Filter(
      function(x) length(x) >= 3,
      .
    )
  
  return(
    ifelse(
      length(events) == 0,
      NA,
      max(events[[length(events)]])
    )
  )
}


# ============================================================
# 3. Calculate annual heatwave metrics
# ============================================================

# Heatwave threshold raster
threshold_ras <- rast(
  "D:/heatwave_thresholds/global_land_90p_1979_2014.tif"
)

# Analysis period
years <- 2015:2024

# Directory containing annual masked Tmax data
masked_dir <- "D:/heatwave_thresholds/masked"

# Base output directory
out_base_dir <- "D:/heatwave_results"


# Create output directories
metric_dirs <- c(
  "duration",
  "intensity",
  "slight",
  "moderate",
  "severe",
  "begin",
  "end",
  "total_days",
  "mean_intensity",
  "tmax"
)

for (subdir in metric_dirs) {
  
  dir.create(
    file.path(out_base_dir, subdir),
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# ============================================================
# 4. Process each year
# ============================================================

for (year in years) {
  
  message(
    "Calculating heatwave metrics for year: ",
    year
  )
  
  
  # Load annual land-masked Tmax data
  masked_ras <- rast(
    file.path(
      masked_dir,
      paste0("masked_", year, ".tif")
    )
  )
  
  
  # Align annual Tmax data with the threshold raster
  masked_aligned <- resample(
    masked_ras,
    threshold_ras,
    method = "bilinear"
  )
  
  
  # Combine the threshold layer with daily Tmax layers
  # The first layer is the local heatwave threshold,
  # followed by daily Tmax observations.
  input_ras <- c(
    threshold_ras,
    masked_aligned
  ) %>%
    sds()
  
  
  # ----------------------------------------------------------
  # Calculate heatwave metrics
  # ----------------------------------------------------------
  
  duration <- lapp(
    input_ras,
    Heatwave_Duration
  )
  
  intensity <- lapp(
    input_ras,
    Heatwave_intensity
  )
  
  slight <- lapp(
    input_ras,
    Slight_Heatwave_Frequency
  )
  
  moderate <- lapp(
    input_ras,
    Moderate_Heatwave_Frequency
  )
  
  severe <- lapp(
    input_ras,
    Severe_Heatwave_Frequency
  )
  
  begin <- lapp(
    input_ras,
    Heatwave_Begin
  )
  
  end <- lapp(
    input_ras,
    Heatwave_End
  )
  
  total_days <- lapp(
    input_ras,
    Heatwave_Total_Days
  )
  
  mean_intensity <- lapp(
    input_ras,
    Heatwave_MeanIntensity
  )
  
  tmax_hw <- lapp(
    input_ras,
    Heatwave_Tmax
  )
  
  
  # ----------------------------------------------------------
  # Save annual heatwave metrics
  # ----------------------------------------------------------
  
  writeRaster(
    duration,
    file.path(
      out_base_dir,
      "duration",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    intensity,
    file.path(
      out_base_dir,
      "intensity",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    slight,
    file.path(
      out_base_dir,
      "slight",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    moderate,
    file.path(
      out_base_dir,
      "moderate",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    severe,
    file.path(
      out_base_dir,
      "severe",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    begin,
    file.path(
      out_base_dir,
      "begin",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    end,
    file.path(
      out_base_dir,
      "end",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    total_days,
    file.path(
      out_base_dir,
      "total_days",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    mean_intensity,
    file.path(
      out_base_dir,
      "mean_intensity",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  writeRaster(
    tmax_hw,
    file.path(
      out_base_dir,
      "tmax",
      paste0(year, ".tif")
    ),
    overwrite = TRUE
  )
  
  
  # Release memory
  gc()
}
############################################################
# Mountain Thermal Refugia Generation and Characterization
# Historical Q25 Heatwave Intensity Threshold
############################################################

library(terra)
library(dplyr)


# ============================================================
# 1. PATHS
# ============================================================

metric_dir <-
  "G:/heatwave_dem/heatwave_results/intensity"

mountain_path <-
  "G:/heatwave_dem/GDEMM2024/landplatform_reclass4.tif"

elevation_path <-
  "G:/heatwave_dem/GDEMM2024/GDEMM2024_0.1deg.tif"

out_dir <-
  "G:/heatwave_dem/results/refugia_final_Q25/"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. ANALYSIS PERIODS
# ============================================================

years <- 1979:2024

# Historical baseline period
hist_years <- 1979:1999

# Recent period
recent_years <- 2000:2024


# ============================================================
# 3. LOAD ANNUAL HEATWAVE INTENSITY
# ============================================================

files <-
  list.files(
    metric_dir,
    pattern = "\\.tif$",
    full.names = TRUE
  )

files <- sort(files)

hwi <- rast(files)


# ============================================================
# 4. CALCULATE PERIOD-MEAN HEATWAVE INTENSITY
# ============================================================

# Historical-period mean heatwave intensity
hist_hwi <-
  mean(
    hwi[[which(years %in% hist_years)]],
    na.rm = TRUE
  )

# Recent-period mean heatwave intensity
recent_hwi <-
  mean(
    hwi[[which(years %in% recent_years)]],
    na.rm = TRUE
  )


# ============================================================
# 5. PREPARE MOUNTAIN AND ELEVATION MASKS
# ============================================================

mountain <-
  rast(mountain_path)

dem <-
  rast(elevation_path)


# Match CRS to the heatwave intensity raster
crs(dem) <-
  crs(hist_hwi)


# Align mountain classification with heatwave data
mountain <-
  resample(
    mountain,
    hist_hwi,
    method = "near"
  )


# Align elevation data with heatwave data
dem <-
  resample(
    dem,
    hist_hwi,
    method = "bilinear"
  )


# Retain mountain areas only
hist_hwi <-
  mask(
    hist_hwi,
    mountain
  )

recent_hwi <-
  mask(
    recent_hwi,
    mountain
  )


# Exclude non-positive elevation
dem[dem <= 0] <- NA


# Apply elevation mask
hist_hwi <-
  mask(
    hist_hwi,
    dem
  )

recent_hwi <-
  mask(
    recent_hwi,
    dem
  )


# ============================================================
# 6. DEFINE THE HISTORICAL Q25 THRESHOLD
# ============================================================

# Extract historical heatwave intensity values
v <-
  values(
    hist_hwi,
    na.rm = TRUE
  )

# Retain positive values only
v <- v[v > 0]


# Calculate the 25th percentile
# Lower values represent relatively low heatwave exposure
Q25 <-
  quantile(
    v,
    0.25,
    na.rm = TRUE
  )

print(Q25)


# ============================================================
# 7. IDENTIFY MOUNTAIN THERMAL REFUGIA
# ============================================================

# Historical thermal refugia:
# grid cells with heatwave intensity at or below
# the historical Q25 threshold
hist_refugia <-
  hist_hwi <= Q25 &
  hist_hwi > 0


# Recent thermal refugia:
# apply the same historical threshold to the recent period
recent_refugia <-
  recent_hwi <= Q25 &
  recent_hwi > 0


# ============================================================
# 8. CLASSIFY REFUGIA CHANGE
# ============================================================

# Refugia change classes:
# 0 = Non-refugia to non-refugia
# 1 = Stable refugia
# 2 = Lost refugia
# 3 = Emerging refugia

change <-
  ifel(
    hist_refugia & recent_refugia,
    1,
    ifel(
      hist_refugia & !recent_refugia,
      2,
      ifel(
        !hist_refugia & recent_refugia,
        3,
        0
      )
    )
  )


names(hist_refugia) <-
  "Historical_refugia"

names(recent_refugia) <-
  "Recent_refugia"

names(change) <-
  "Refugia_change"


# Save refugia maps
writeRaster(
  hist_refugia,
  file.path(
    out_dir,
    "mountain_refugia_hist_Q25.tif"
  ),
  overwrite = TRUE
)

writeRaster(
  recent_refugia,
  file.path(
    out_dir,
    "mountain_refugia_recent_Q25.tif"
  ),
  overwrite = TRUE
)

writeRaster(
  change,
  file.path(
    out_dir,
    "mountain_refugia_change_Q25.tif"
  ),
  overwrite = TRUE
)

cat("Mountain thermal refugia generation completed.\n")


# ============================================================
# 9. GLOBAL REFUGIA AREA SUMMARY
# ============================================================

base <-
  "G:/heatwave_dem/results/refugia_final_Q25/"

hist <-
  rast(
    file.path(
      base,
      "mountain_refugia_hist_Q25.tif"
    )
  )

recent <-
  rast(
    file.path(
      base,
      "mountain_refugia_recent_Q25.tif"
    )
  )

change <-
  rast(
    file.path(
      base,
      "mountain_refugia_change_Q25.tif"
    )
  )


# Calculate grid-cell area in km2
area <-
  cellSize(
    hist,
    unit = "km"
  )


# Calculate area of each refugia-change class
summary <- data.frame(
  
  class = c(
    "Non_to_Non",
    "Emerging",
    "Lost",
    "Stable"
  ),
  
  area_km2 = c(
    
    global(
      (change == 0) * area,
      "sum",
      na.rm = TRUE
    )[1, 1],
    
    global(
      (change == 3) * area,
      "sum",
      na.rm = TRUE
    )[1, 1],
    
    global(
      (change == 2) * area,
      "sum",
      na.rm = TRUE
    )[1, 1],
    
    global(
      (change == 1) * area,
      "sum",
      na.rm = TRUE
    )[1, 1]
  )
)


# Calculate proportional contribution
summary$ratio <-
  summary$area_km2 /
  sum(summary$area_km2)


write.csv(
  summary,
  file.path(
    base,
    "Global_refugia_summary_Q25.csv"
  ),
  row.names = FALSE
)

print(summary)


# ============================================================
# 10. CONTINENTAL REFUGIA DISTRIBUTION
# ============================================================

continent <-
  vect(
    "E:/NUS/WorldCountries/continent_new.shp"
  )

change <-
  rast(
    file.path(
      base,
      "mountain_refugia_change_Q25.tif"
    )
  )


area <-
  cellSize(
    change,
    unit = "km"
  )


res <- data.frame()


for (ct in continent$name) {
  
  cat(ct, "\n")
  
  poly <-
    continent[
      continent$name == ct,
    ]
  
  
  # Mask refugia change map by continent
  mask_ct <-
    mask(
      change,
      poly
    )
  
  
  # Calculate area of each refugia class
  tmp <-
    data.frame(
      
      continent = ct,
      
      Emerging =
        global(
          (mask_ct == 3) * area,
          "sum",
          na.rm = TRUE
        )[1, 1],
      
      Lost =
        global(
          (mask_ct == 2) * area,
          "sum",
          na.rm = TRUE
        )[1, 1],
      
      Stable =
        global(
          (mask_ct == 1) * area,
          "sum",
          na.rm = TRUE
        )[1, 1]
    )
  
  
  res <-
    rbind(
      res,
      tmp
    )
}


write.csv(
  res,
  file.path(
    base,
    "continent_refugia_Q25.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 11. REFUGIA DISTRIBUTION ACROSS ELEVATION BANDS
# ============================================================

change <-
  rast(
    file.path(
      base,
      "mountain_refugia_change_Q25.tif"
    )
  )

dem <-
  rast(
    elevation_path
  )


# Align elevation data with refugia map
dem <-
  resample(
    dem,
    change,
    method = "bilinear"
  )


# Calculate cell area
area <-
  cellSize(
    change,
    unit = "km"
  )


# Define elevation bands
breaks <-
  c(
    0,
    500,
    1000,
    1500,
    2000,
    2500,
    3000,
    3500,
    4000,
    4500,
    5000,
    5500,
    6000,
    Inf
  )


# Create reclassification matrix
rcl <-
  cbind(
    breaks[-length(breaks)],
    breaks[-1],
    1:(length(breaks) - 1)
  )


# Classify elevation into elevation bands
elev_band <-
  classify(
    dem,
    rcl
  )


out <- data.frame()


for (i in 1:(length(breaks) - 1)) {
  
  for (type in c(1, 2, 3)) {
    
    a <-
      global(
        (
          change == type &
            elev_band == i
        ) * area,
        "sum",
        na.rm = TRUE
      )[1, 1]
    
    
    out <-
      rbind(
        out,
        data.frame(
          
          elevation_band =
            paste0(
              breaks[i],
              "-",
              breaks[i + 1]
            ),
          
          class =
            c(
              "Stable",
              "Lost",
              "Emerging"
            )[type],
          
          area_km2 = a
        )
      )
  }
}


write.csv(
  out,
  file.path(
    base,
    "elevation_refugia_Q25.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 12. ELEVATIONAL CENTROID OF REFUGIA CHANGE
# ============================================================

types <-
  c(
    "Stable",
    "Lost",
    "Emerging"
  )

ids <-
  c(
    1,
    2,
    3
  )


centroid <- data.frame()


for (i in seq_along(ids)) {
  
  # Select the target refugia class
  mask_i <-
    change == ids[i]
  
  
  # Calculate area of the selected class
  area_i <-
    area * mask_i
  
  
  # Calculate area-weighted mean elevation
  mean_elev <-
    global(
      dem * area_i,
      "sum",
      na.rm = TRUE
    )[1, 1] /
    global(
      area_i,
      "sum",
      na.rm = TRUE
    )[1, 1]
  
  
  centroid <-
    rbind(
      centroid,
      data.frame(
        class = types[i],
        mean_elevation = mean_elev
      )
    )
}


write.csv(
  centroid,
  file.path(
    base,
    "elevation_centroid_Q25.csv"
  ),
  row.names = FALSE
)


print(centroid)
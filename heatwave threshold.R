library(terra)
library(sf)
library(dplyr)
library(purrr)

# Set temporary directory for raster processing
terraOptions(tempdir = "D:/raster_temp")

# ============================================================
# Data paths
# ============================================================

base_dir <- "D:/tmax"  
# Daily Tmax data organized by year, e.g., 1979001.nc

shp_path <- "D:/tpp/WorldCountries/WorldCountries.shp"  
# Global land boundary shapefile

masked_dir <- "D:/heatwave_thresholds/masked/"     
# Directory for land-masked intermediate files

tiles_dir <- "D:/heatwave_thresholds/tiles_90p/"  
# Directory for tile-level threshold outputs

final_output <- "D:/heatwave_thresholds/global_land_90p_1979_2014.tif"
# Final global 90th-percentile heatwave threshold raster


# Create output directories if they do not exist
dir.create(masked_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tiles_dir, showWarnings = FALSE, recursive = TRUE)


# ============================================================
# 1. Set baseline period
# ============================================================

years <- 1979:2014

# Read one sample file as the raster template
sample_file <- list.files(
  file.path(base_dir, "1979"),
  pattern = "\\.nc$",
  full.names = TRUE
)[1]

r_template <- rast(sample_file)


# ============================================================
# 2. Create global land mask
# ============================================================

# Read global land boundaries
land <- vect(shp_path)

# Reproject land boundaries to match the raster CRS
land <- project(land, crs(r_template))

# Rasterize land boundaries
# Land = 1, non-land = NA
land_mask <- rasterize(
  land,
  r_template,
  field = 1
)

# Save the land mask
writeRaster(
  land_mask,
  file.path(masked_dir, "land_mask.tif"),
  overwrite = TRUE
)


# ============================================================
# 3. Mask daily Tmax data by global land area
# ============================================================

for (year in years) {
  
  message("Masking year: ", year)
  
  # List all daily NetCDF files for the current year
  file_paths <- list.files(
    file.path(base_dir, year),
    pattern = "\\.nc$",
    full.names = TRUE
  )
  
  # Sort files chronologically
  file_paths <- sort(file_paths)
  
  # Load daily Tmax data
  r_year <- rast(file_paths)
  
  # Mask non-land areas
  r_land <- mask(r_year, land_mask)
  
  # Save the masked raster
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
# 4. Create 10° × 10° global tiles
# ============================================================

create_global_tiles <- function(dx = 10, dy = 10) {
  
  lon_min <- -180
  lon_max <- 180
  
  lat_min <- -60
  lat_max <- 90
  
  lon_seq <- seq(
    lon_min,
    lon_max - dx,
    by = dx
  )
  
  lat_seq <- seq(
    lat_min,
    lat_max - dy,
    by = dy
  )
  
  tile_list <- list()
  idx <- 1
  
  for (lon in lon_seq) {
    
    for (lat in lat_seq) {
      
      # Define the extent of each tile
      ext_tile <- ext(
        lon,
        lon + dx,
        lat,
        lat + dy
      )
      
      # Convert extent to polygon
      poly <- as.polygons(ext_tile)
      
      tile_list[[idx]] <- poly
      idx <- idx + 1
    }
  }
  
  # Combine all tiles into a single vector layer
  tiles <- do.call(rbind, tile_list)
  
  # Assign geographic coordinate system
  crs(tiles) <- "EPSG:4326"
  
  return(tiles)
}


# Create 10° × 10° tiles
tiles <- create_global_tiles(
  dx = 10,
  dy = 10
)


# ============================================================
# 5. Visual quality check
# ============================================================

plot(
  land_mask,
  main = "Global Land Mask and Processing Tiles"
)

plot(
  tiles,
  add = TRUE,
  border = "red"
)


# ============================================================
# 6. Calculate the 90th-percentile Tmax threshold by tile
# ============================================================

tile_results <- list()

for (i in 1:nrow(tiles)) {
  
  message(
    "Processing tile ",
    i,
    "/",
    nrow(tiles)
  )
  
  tile <- tiles[i, ]
  
  stack_list <- list()
  
  
  # ----------------------------------------------------------
  # Load all baseline-period Tmax data for the current tile
  # ----------------------------------------------------------
  
  for (year in years) {
    
    r_path <- file.path(
      masked_dir,
      paste0("masked_", year, ".tif")
    )
    
    if (!file.exists(r_path)) {
      next
    }
    
    # Load annual Tmax raster
    r <- rast(r_path)
    
    # Crop to the current tile
    r_crop <- crop(
      r,
      tile
    )
    
    stack_list[[length(stack_list) + 1]] <- r_crop
    
    gc()
  }
  
  
  # Skip empty tiles
  if (length(stack_list) == 0) {
    
    message(
      "Skipping empty tile: ",
      i
    )
    
    next
  }
  
  
  # Combine all baseline-period data
  r_stack <- do.call(
    c,
    stack_list
  )
  
  
  # Calculate the 90th percentile for each grid cell
  r_thresh <- app(
    r_stack,
    fun = function(x) {
      quantile(
        x,
        probs = 0.9,
        na.rm = TRUE
      )
    }
  )
  
  
  # Save tile-level threshold raster
  out_path <- file.path(
    tiles_dir,
    paste0(
      "tile_",
      i,
      "_90p.tif"
    )
  )
  
  writeRaster(
    r_thresh,
    out_path,
    overwrite = TRUE
  )
  
  
  # Store the result for later merging
  tile_results[[i]] <- rast(out_path)
  
  gc()
}


# ============================================================
# 7. Merge all tiles into a global threshold raster
# ============================================================

message("Merging all tiles...")

global_thresh <- do.call(
  merge,
  tile_results
)


# Save the final global threshold raster
writeRaster(
  global_thresh,
  final_output,
  overwrite = TRUE
)


# ============================================================
# 8. Visualize the final heatwave threshold
# ============================================================

plot(
  global_thresh,
  main = "Global Land Tmax 90th-Percentile Threshold (1979–2014)"
)
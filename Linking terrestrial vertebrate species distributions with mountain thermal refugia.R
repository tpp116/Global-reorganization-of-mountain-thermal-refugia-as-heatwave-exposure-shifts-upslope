library(terra)
library(sf)
library(data.table)


# ============================================================
# 0. Paths and input data
# ============================================================

out_dir <-
  "G:/heatwave_dem/results/refugia_final_Q25/"


# Historical and recent thermal refugia
hab_hist <-
  rast(
    file.path(
      out_dir,
      "habitat_hist.tif"
    )
  )

hab_recent <-
  rast(
    file.path(
      out_dir,
      "habitat_recent.tif"
    )
  )


# Calculate grid-cell area in km2
area_raster <-
  cellSize(
    hab_hist,
    unit = "km"
  )


# ============================================================
# 1. Load terrestrial mammal distributions
# ============================================================

mammals <-
  st_read(
    "F:/biological/MAMMALS_TERRESTRIAL_ONLY/MAMMALS_TERRESTRIAL_ONLY.shp"
  )


# Reproject species distributions to match the refugia raster
mammals <-
  st_transform(
    mammals,
    crs(hab_hist)
  )


# Extract unique species
species_list <-
  unique(
    mammals$sci_name
  )


# ============================================================
# 2. Link species distributions with thermal refugia
# ============================================================

results <- list()


for (sp in species_list) {
  
  message(
    "Processing species: ",
    sp
  )
  
  
  # Select the current species
  sp_data <-
    mammals[
      mammals$sci_name == sp,
    ]
  
  
  if (nrow(sp_data) == 0) {
    next
  }
  
  
  # Convert species range polygons to terra vector
  sp_vect <-
    vect(sp_data)
  
  
  # Dissolve overlapping polygons within the species range
  # to avoid double-counting overlapping areas
  sp_vect <-
    aggregate(sp_vect)
  
  
  # Rasterize the species distribution
  # 1 = within species range
  # 0 = outside species range
  sp_r <-
    rasterize(
      sp_vect,
      hab_hist,
      field = 1,
      background = 0
    )
  
  
  # ==========================================================
  # 3. Calculate species-level refugia exposure
  # ==========================================================
  
  # Historical refugia area within the species range
  A_hist <-
    global(
      hab_hist *
        sp_r *
        area_raster,
      fun = "sum",
      na.rm = TRUE
    )[1, 1]
  
  
  # Recent refugia area within the species range
  A_recent <-
    global(
      hab_recent *
        sp_r *
        area_raster,
      fun = "sum",
      na.rm = TRUE
    )[1, 1]
  
  
  # ==========================================================
  # 4. Quality control and change metrics
  # ==========================================================
  
  # Exclude species with negligible historical refugia exposure
  if (
    is.na(A_hist) ||
    A_hist <= 1e-6
  ) {
    next
  }
  
  
  # Refugia retention ratio
  retention <-
    A_recent / A_hist
  
  
  # Proportional refugia loss
  loss <-
    1 - retention
  
  
  # Store species-level results
  results[[sp]] <-
    data.table(
      species = sp,
      A_hist = A_hist,
      A_recent = A_recent,
      retention = retention,
      loss = loss
    )
}


# ============================================================
# 5. Export species-level results
# ============================================================

df_mammals <-
  rbindlist(
    results,
    fill = TRUE
  )


fwrite(
  df_mammals,
  file.path(
    out_dir,
    "mammals_exposure_species.csv"
  )
)
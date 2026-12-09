# set the working directory to the folder containing this script when run from RStudio
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  active_document_path <- rstudioapi::getActiveDocumentContext()$path
  if (nzchar(active_document_path)) {
    setwd(dirname(active_document_path))
  }
}

########################################
# Libraries --------------------------------------------------------------------
########################################
library(terra)
library(geodata)
library(paisaje)

# shape file Germany
germany_boundary <- gadm("GADM", country = "DEU", level = 0)
crs(germany_boundary) <- "epsg:4326" # set CRS

# use a projected, metric CRS for aggregation
metric_crs <- "EPSG:3035"
germany_boundary_projected <- terra::project(germany_boundary, metric_crs)

# set focal distances
focal_distances <- c(100, 200, 400, 600, 800, 1000, 2000, 3000, 4000, 5000)

# names of list elements
predictor_names <- c("")

########################################
# PREPARE ENVIRONMENTAL DATA ---------------------------------------------------
########################################

# set up list
environmental_rasters <- list()

worldcover_DEU <- terra::rast("data/worldcover_DEU.tif")

# Create the shared 100 m target grid from WorldCover in the metric CRS.
germany_base_raster_aggregated <- terra::project(
  worldcover_DEU,
  metric_crs,
  res = 100,
  method = "near"
)
germany_base_raster_aggregated <- terra::crop(
  germany_base_raster_aggregated,
  germany_boundary_projected
)
germany_base_raster_aggregated <- terra::mask(
  germany_base_raster_aggregated,
  germany_boundary_projected
)


# ESA WorldCover classes (v200).
class_lookup <- tibble::tribble(
  ~class_code, ~class_name,
  10L, "Tree cover",
  20L, "Shrubland",
  30L, "Grassland",
  40L, "Cropland",
  50L, "Built-up",
  60L, "Bare or sparse vegetation",
  70L, "Snow and ice",
  80L, "Permanent water bodies",
  90L, "Herbaceous wetland",
  95L, "Mangroves",
  100L, "Moss and lichen"
)

# WorldCover: create percent-cover rasters for every ESA class and focal distance.
dir.create("output/enviro_buffer", recursive = TRUE, showWarnings = FALSE)

# Skip shrubland, snow and ice, mangroves, and moss and lichen.
excluded_class_codes <- c(20L,70L, 95L, 100L)
class_indices <- which(!(class_lookup$class_code %in% excluded_class_codes))

for (class_index in class_indices) {
  class_code <- class_lookup$class_code[[class_index]]
  class_name <- class_lookup$class_name[[class_index]]
  output_name <- gsub(
    "[^[:alnum:]_]+",
    "_",
    paste0("worldcover_", class_name)
  )
  output_name <- gsub("^_|_$", "", output_name)

  class_binary <- worldcover_DEU == class_code

  for (distance_index in seq_along(focal_distances)) {
    distance <- focal_distances[[distance_index]]
    aggregation_factor <- as.integer(distance / 10)

    aggregated_raster <- terra::aggregate(
      class_binary,
      fact = aggregation_factor,
      fun = mean,
      na.rm = TRUE,
      expand = TRUE
    ) * 100

    aggregated_raster <- terra::project(
      aggregated_raster,
      germany_base_raster_aggregated,
      method = "average"
    )
    aggregated_raster <- terra::mask(
      aggregated_raster,
      germany_boundary_projected
    )

    terra::writeRaster(
      aggregated_raster,
      file.path(
        "output/enviro_buffer",
        paste0(output_name, "_", distance, ".grd")
      ),
      overwrite = TRUE
    )
  }

  print(class_name)
}

# floodplain
floodplain_raster <- rast("data/EU.tif")
environmental_rasters[[12]] <- !is.na(floodplain_raster)
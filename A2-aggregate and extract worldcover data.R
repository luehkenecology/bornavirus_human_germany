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
excluded_class_codes <- c(20L, 70L, 95L, 100L)
class_indices <- which(!(class_lookup$class_code %in% excluded_class_codes))

# Materialize the shared inputs once so each worker can open independent handles.
base_raster_file <- tempfile(pattern = "worldcover-base-", fileext = ".tif")
boundary_file <- tempfile(pattern = "germany-boundary-", fileext = ".gpkg")
terra::writeRaster(
  germany_base_raster_aggregated,
  base_raster_file,
  overwrite = TRUE
)
terra::writeVector(
  germany_boundary_projected,
  boundary_file,
  overwrite = TRUE
)

process_worldcover_class <- function(
  class_index,
  class_lookup,
  focal_distances,
  worldcover_file,
  base_raster_file,
  boundary_file,
  output_folder
) {
  terra::terraOptions(parallel = FALSE, threads = 1)

  worldcover_raster <- terra::rast(worldcover_file)
  base_raster <- terra::rast(base_raster_file)
  germany_boundary <- terra::vect(boundary_file)
  class_code <- class_lookup$class_code[[class_index]]
  class_name <- class_lookup$class_name[[class_index]]
  output_name <- gsub(
    "[^[:alnum:]_]+",
    "_",
    paste0("worldcover_", class_name)
  )
  output_name <- gsub("^_|_$", "", output_name)

  class_binary <- worldcover_raster == class_code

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
      base_raster,
      method = "average"
    )
    aggregated_raster <- terra::mask(
      aggregated_raster,
      germany_boundary
    )

    terra::writeRaster(
      aggregated_raster,
      file.path(
        output_folder,
        paste0(output_name, "_", distance, ".grd")
      ),
      overwrite = TRUE
    )
  }

  class_name
}

available_cores <- parallel::detectCores(logical = FALSE)
if (is.na(available_cores)) {
  available_cores <- 1L
}
worker_count <- max(
  1L,
  min(4L, available_cores - 1L, length(class_indices))
)

if (worker_count == 1L) {
  processed_classes <- lapply(
    class_indices,
    process_worldcover_class,
    class_lookup = class_lookup,
    focal_distances = focal_distances,
    worldcover_file = "data/worldcover_DEU.tif",
    base_raster_file = base_raster_file,
    boundary_file = boundary_file,
    output_folder = "output/enviro_buffer"
  )
} else {
  workers <- parallel::makeCluster(worker_count)
  processed_classes <- tryCatch(
    parallel::parLapplyLB(
      workers,
      class_indices,
      process_worldcover_class,
      class_lookup = class_lookup,
      focal_distances = focal_distances,
      worldcover_file = "data/worldcover_DEU.tif",
      base_raster_file = base_raster_file,
      boundary_file = boundary_file,
      output_folder = "output/enviro_buffer"
    ),
    finally = parallel::stopCluster(workers)
  )
}
message("Processed: ", paste(unlist(processed_classes), collapse = ", "))

unlink(c(base_raster_file, paste0(base_raster_file, ".aux.xml")))
unlink(c(boundary_file, paste0(boundary_file, ".aux.xml")))
unlink(
  list.files(
    dirname(base_raster_file),
    pattern = paste0("^", basename(base_raster_file)),
    full.names = TRUE
  )
)

# floodplain
floodplain_raster <- rast("data/EU.tif")
environmental_rasters[[12]] <- !is.na(floodplain_raster)
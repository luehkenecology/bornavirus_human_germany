# Set the working directory to this script's folder when run from RStudio.
if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
  active_document_path <- rstudioapi::getActiveDocumentContext()$path
  if (nzchar(active_document_path)) {
    setwd(dirname(active_document_path))
  }
}

# Libraries
library(terra)
library(geodata)
library(paisaje)

dir.create("output", recursive = TRUE, showWarnings = FALSE)

# Download Germany's level-0 administrative boundary.
germany_boundary <- gadm("GADM", country = "DEU", level = 0)
crs(germany_boundary) <- "epsg:4326" # Set the boundary's coordinate reference system.

# Convert the boundary to an sf object for the WorldCover download function.
germany_sf <- sf::st_as_sf(germany_boundary)

# Download the 2020 ESA WorldCover tiles covering Germany.
get_esa_10m(
  aoi_sf = germany_sf,
  year = 2020,
  output_folder = "data/worldcover_2020"
)

# Find the downloaded GeoTIFF tiles and combine them into one raster mosaic.
worldcover_files <- list.files(
  "data/worldcover_2020",
  pattern = "\\.tif$",
  full.names = TRUE
)
worldcover <- terra::mosaic(terra::sprc(worldcover_files))

# Crop the mosaic to Germany's rectangular extent, then mask cells outside its boundary.
worldcover_DEU <- terra::crop(worldcover, germany_boundary)
worldcover_DEU <- terra::mask(worldcover_DEU, germany_boundary)

# Save the Germany-only raster, replacing the output file if it already exists.
terra::writeRaster(
  worldcover_DEU,
  "output/worldcover_DEU.tif",
  overwrite = TRUE
)

# Display the masked raster.
plot(worldcover_DEU)

# Remove objects created by this script and reclaim their memory.
rm(germany_boundary, germany_sf, worldcover_files, worldcover, worldcover_DEU)
gc()

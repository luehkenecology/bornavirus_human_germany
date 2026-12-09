# set the working directory to the folder containing this script ------------------------------------------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

########################################
# Libraries --------------------------------------------------------------------
########################################
library(sp)
library(terra)
library(dplyr)
library(flexsdm)
library(dismo)
library(sf)
library(concaveman)
library(geodata)

########################################
# READ SPECIES DATA ------------------------------------------------------------
########################################
species_data <- read.csv("output/pres_thinned.csv",sep=";",h=T) ### data_tot_model_final.csv
color_palette <- hcl.colors(n= 100, palette = "viridis")

# shape file Germany
germany_boundary <- gadm("GADM", country = "DEU", level = 0)
crs(germany_boundary) <- "epsg:4326" # set CRS

occurrence_buffer_distance <- 50000

# set focal distances
focal_distances <- c(100, 200, 400, 600, 800, 1000, 2000, 3000, 4000, 5000)

# names of list elements
predictor_names <- c("Tree_cover",
                     "Grassland",
                     "Cropland",
                     "Built_up",
                     "Bare_or_sparse_vegetation",
                     "Permanent_water_bodies",
                     "Herbaceous_wetland")

# Path to the predictors (vector of all path)
predictor_paths <- c()
for (predictor_name in predictor_names) {#by pred
  for (focal_distance in focal_distances) {#by scale
    predictor_paths <- c(predictor_paths,as.character(paste("output/enviro_buffer/worldcover_",predictor_name,"_",focal_distance,".grd",sep="")))
  }
}

###load the predictors; list of Rasterstack, by predictors, each stack contains all the focal scale
###all the layer were masked by a dem with NA above 2000m
predictor_rasters <- list()
library(stringr)
for(predictor_index in 1:length(predictor_names)) {#by pred
  
  focal_scale_rasters <- list()
  
  for (distance_index in 1:length(focal_distances)) {#by scale
    focal_scale_rasters[[distance_index]] <- rast(predictor_paths[(predictor_index-1)*length(focal_distances)+distance_index])
    names(focal_scale_rasters[[distance_index]]) <- unlist(str_split(predictor_paths[(predictor_index-1)*length(focal_distances)+distance_index], "/"))[3]
  }    
  
  predictor_rasters[[predictor_index]] <- rast(focal_scale_rasters)
}

environmental_rasters <- rast(predictor_rasters)
predictor_crs <- terra::crs(environmental_rasters)
germany_boundary_projected <- terra::project(germany_boundary, predictor_crs)

presence_points <- species_data %>%
  st_as_sf(coords = c("x", "y"), crs = 4326)

presence_points_projected <- sf::st_transform(presence_points, crs = predictor_crs)
species_data_projected <- species_data
projected_coordinates <- sf::st_coordinates(presence_points_projected)
species_data_projected$x <- projected_coordinates[, 1]
species_data_projected$y <- projected_coordinates[, 2]

# Exclude raster cell centres within 1,000 m of any presence point.
if (terra::is.lonlat(environmental_rasters) ||
    sf::st_crs(presence_points_projected)$units_gdal != "metre") {
  stop("Pseudo-absence sampling requires a projected CRS with metre units.")
}
presence_distance <- terra::distance(
  environmental_rasters[[1]],
  terra::vect(presence_points_projected)
)
pseudoabsence_raster <- terra::ifel(
  presence_distance > 1000,
  environmental_rasters[[1]],
  NA
)

pseudoabsence_samples <- list()

# pseudoabsences
for(pseudoabsence_index in 1:5){
  pseudoabsence_samples[[pseudoabsence_index]] <- sample_pseudoabs(
    data = species_data_projected,
    x = "x",
    y = "y",
    n = 5000, # selecting number of pseudo-absence points
    method = "random",
    rlayer = pseudoabsence_raster
  )
}

presence_environment_data <- presence_env <-
  sdm_extract(
    data = species_data_projected[,1:2],
    x = "x",
    y = "y",
    env_layer = environmental_rasters,
    variables = c(names(environmental_rasters))
  )

absence_environment_data <- list()
for(pseudoabsence_index in 1:5){
  absence_environment_data[[pseudoabsence_index]] <-
    sdm_extract(
      data = pseudoabsence_samples[[pseudoabsence_index]][,-3],
      x = "x",
      y = "y",
      env_layer = environmental_rasters,
      variables = c(names(environmental_rasters))
    )
}

# Modelling -------------------------------------------------

auc_results_by_pseudoabsence <- list()

predictor_layer_names <- names(environmental_rasters)
if (!all(predictor_layer_names %in% names(presence_environment_data)) ||
    any(!vapply(absence_environment_data, function(data) {
      all(predictor_layer_names %in% names(data))
    }, logical(1)))) {
  stop("Extracted environmental data do not match the raster layers; rerun environmental extraction.")
}

evaluate_predictor <- function(job) {
  presence_absence_data <- data.frame(
    var = as.numeric(c(job$presence_values, job$absence_values)),
    pr_ab = c(
      rep(1, length(job$presence_values)),
      rep(0, length(job$absence_values))
    )
  )
  replicate_auc_values <- numeric(10)

  for (replicate_index in seq_along(replicate_auc_values)) {
    fold_assignments <- dismo::kfold(
      presence_absence_data,
      k = 5,
      by = presence_absence_data$pr_ab
    )
    fold_auc_values <- numeric(5)

    for (fold_index in seq_along(fold_auc_values)) {
      test_data <- presence_absence_data[fold_assignments == fold_index, ]
      training_data <- presence_absence_data[fold_assignments != fold_index, ]

      maxent_model <- dismo::maxent(
        x = data.frame(var = training_data[, 1]),
        p = training_data[, 2]
      )
      predicted_values <- predict(
        maxent_model,
        data.frame(var = test_data[, 1])
      )
      evaluation_result <- dismo::evaluate(
        p = predicted_values[test_data$pr_ab == 1],
        a = predicted_values[test_data$pr_ab == 0]
      )

      fold_auc_values[[fold_index]] <- evaluation_result@auc
    }

    replicate_auc_values[[replicate_index]] <- mean(fold_auc_values)
  }

  mean(replicate_auc_values, na.rm = TRUE)
}

model_jobs <- unlist(
  lapply(seq_along(absence_environment_data), function(pseudoabsence_index) {
    if (nrow(presence_environment_data) < 5 ||
        nrow(absence_environment_data[[pseudoabsence_index]]) < 5) {
      stop(
        "At least five presence and five pseudo-absence records with complete ",
        "environmental data are required for five-fold cross-validation."
      )
    }

    lapply(predictor_layer_names, function(predictor_layer) {
      list(
        pseudoabsence_index = pseudoabsence_index,
        predictor_index = match(predictor_layer, predictor_layer_names),
        presence_values = presence_environment_data[[predictor_layer]],
        absence_values = absence_environment_data[[
          pseudoabsence_index
        ]][[predictor_layer]]
      )
    })
  }),
  recursive = FALSE
)

available_cores <- parallel::detectCores(logical = FALSE)
if (is.na(available_cores)) {
  available_cores <- 1L
}
worker_count <- max(
  1L,
  min(4L, available_cores - 1L, length(model_jobs))
)

initialize_maxent_worker <- function(library_paths, java_parameters) {
  tryCatch(
    {
      .libPaths(library_paths)
      if (!is.null(java_parameters)) {
        options(java.parameters = java_parameters)
      }
      suppressPackageStartupMessages(library(dismo))
      details <- capture.output(available <- dismo::maxent(silent = FALSE))
      if (!isTRUE(available)) {
        stop(paste(c("MaxEnt is unavailable.", details), collapse = " "))
      }
      TRUE
    },
    error = function(error) {
      stop(
        "MaxEnt initialization failed on process ", Sys.getpid(), ": ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )
}

library_paths <- .libPaths()
java_parameters <- getOption("java.parameters")

if (worker_count == 1L) {
  initialize_maxent_worker(library_paths, java_parameters)
  set.seed(104729)
  model_auc_values <- lapply(model_jobs, evaluate_predictor)
} else {
  workers <- parallel::makeCluster(worker_count)
  tryCatch(
    {
      parallel::clusterCall(
        workers,
        initialize_maxent_worker,
        library_paths,
        java_parameters
      )
      parallel::clusterSetRNGStream(workers, iseed = 104729)
      model_auc_values <- parallel::parLapplyLB(
        workers,
        model_jobs,
        evaluate_predictor
      )
    },
    finally = parallel::stopCluster(workers)
  )
}

for (pseudoabsence_index in seq_along(absence_environment_data)) {
  job_positions <- vapply(
    model_jobs,
    function(job) job$pseudoabsence_index == pseudoabsence_index,
    logical(1)
  )
  auc_results_by_pseudoabsence[[pseudoabsence_index]] <- unlist(
    model_auc_values[job_positions],
    use.names = FALSE
  )[order(vapply(
    model_jobs[job_positions],
    function(job) job$predictor_index,
    integer(1)
  ))]
}

auc_results_matrix <- do.call(cbind, auc_results_by_pseudoabsence)

auc_summary <- data.frame(var = sub("_[0-9]+\\.grd$", "", sub("^worldcover_", "", names(environmental_rasters))),
                 name = names(environmental_rasters),
                 AUC_mean = rowMeans(auc_results_matrix))

best_predictor_by_group <- auc_summary %>% 
  group_by(var) %>% 
  slice(which.max(AUC_mean))

selected_vars <- best_predictor_by_group$name

saveRDS(selected_vars, file = "output/selected_vars.rda")

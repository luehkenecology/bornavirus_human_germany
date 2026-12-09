# set the working directory to the folder containing this script ------------------------------------------------------------
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

########################################
# Libraries --------------------------------------------------------------------
########################################
library(sp)
library(raster)
library(terra)
library(exactextractr)
library(biomod2)
library(tidyr)
library(dplyr)
library(flexsdm)
library(dismo)
library(fuzzySim)
library(ROCR)
library(sf)
library(concaveman)
library(geodata)

########################################
# READ SPECIES DATA ------------------------------------------------------------
########################################
Species_data <- read.csv("output/pres_thinned.csv",sep=";",h=T) ### data_tot_model_final.csv
clrs <- hcl.colors(n= 100, palette = "viridis")

# shape file Germany
DEU <- gadm("GADM", country = "DEU", level = 0)
crs(DEU) <- "epsg:4326" # set CRS
DEU2 <- gadm("GADM", country = "DEU", level = 1)
crs(DEU2) <- "epsg:4326" # set CRS



# set foc_dist
focal_distances <- c(100, 200, 400, 600, 800, 1000, 2000, 3000, 4000, 5000)

selected_vars <- readRDS(file = "output/selected_vars.rda")

layers_uncut <- lapply(1:(length(selected_vars)), function(x) 
{rast(as.character(paste("output/enviro_buffer/",selected_vars[x],sep="")))
}
)
set3 <- rast(layers_uncut)
predictor_template <- set3[[1]]
predictor_crs <- terra::crs(predictor_template)
DEU_projected <- terra::project(DEU, predictor_crs)

pnts <- Species_data %>%
  st_as_sf(coords = c("x", "y"), crs = 4326) %>%
  st_transform(crs = predictor_crs)

Species_data_projected <- Species_data
projected_coordinates <- st_coordinates(pnts)
Species_data_projected$x <- projected_coordinates[, 1]
Species_data_projected$y <- projected_coordinates[, 2]

polygon <- concaveman(pnts)
#plot(polygon, add = T)

bufferNewPlot <- st_buffer(polygon, 30000)
endemic <- vect(bufferNewPlot)
#plot(endemic, col = "blue", add = T)

ca1000 <- calib_area(
  data = Species_data_projected,
  x = "x",
  y = "y",
  method = c('buffer', width=1000),
  crs = predictor_crs
)

s2 <- sf::st_as_sf(ca1000)
deu_sf <- sf::st_union(sf::st_as_sf(DEU_projected))
og <- sf::st_difference(deu_sf, sf::st_union(s2))
ogvec <- vect(og)

plot(ogvec)

bioclim <- list()
for(i in 1:19){
  bioclim[[i]] <- rast(paste("data/CHELSA_bio",i,"_1981-2010_V.2.1.tif", sep = ""))
}


set1 <- rast(bioclim)

# crop and mask to Germany
set1 <- terra::crop(set1, DEU)
set1 <- terra::mask(set1, DEU)
set1 <- terra::project(set1, predictor_template, method = "average")

# elevation
set2 <- rast('data/srtm_germany_dtm.tif')
set2 <- terra::crop(set2, DEU)
set2 <- terra::mask(set2, DEU)
set2 <- terra::project(set2, predictor_template, method = "average")

env_set <- c(set1, set2, set3)

res_val <- c("bio1", "bio2","bio3","bio4","bio5",
             "bio6", "bio7","bio8","bio9","bio10",
             "bio11", "bio12","bio13","bio14","bio15",
             "bio16", "bio17","bio18","bio19", "elev",
             selected_vars)

names(env_set) <- res_val

oo <- spatSample(ogvec, 10000, method = "random")
#plot(oo)
testis <- terra::extract(env_set, oo)
testis <- testis[stats::complete.cases(testis), , drop = FALSE]

# in the absence of good ecological knowledge, you can e.g. select, among each pair of variables correlated above a given threshold, the one with the smaller VIF:
vars_sel <- corSelect(data = testis[,-1], 
                      var.cols = colnames(testis[,-1]), 
                      cor.thresh = 0.7, 
                      select = "VIF")

vars_sel$selected.vars

dat_p <- gridRecords(rst = env_set, 
pres.coords = Species_data_projected[ , c("x", "y")], absences = F)

  psa_pseudo <- sample_pseudoabs(
    data = Species_data_projected,
    x = "x",
    y = "y",
    n = 10000, 
    method = "random",
    rlayer = env_set,
    #maskval = 1,
    calibarea = ogvec
  )


dat_a <- gridRecords(rst = env_set, 
pres.coords = psa_pseudo[ , c("x", "y")], absences = F)

dat_a$presence <- 0
dat <- bind_rows(dat_p, dat_a)

dat$presence
#write.csv(dat, "output/dat.csv", row.names = FALSE)
dat <- read.csv("output/dat.csv")

library(embarcadero)

mod_bart <- bart(x.train = dat[ , vars_sel$selected.vars], y.train = dat[ , "presence"], keeptrees = TRUE)
invisible(mod_bart$fit$state)
source("https://raw.githubusercontent.com/AMBarbosa/unpackaged/master/predict_bart_df")  # I edited the BART predict function to work with data frames instead of just raster layers

# Limit posterior draws in memory and write raster predictions to disk in blocks.
predict_bart_raster <- function(model, layers, quantiles = numeric()) {
  predict_block <- function(model, data) {
    result <- matrix(NA_real_, nrow = nrow(data), ncol = 1 + length(quantiles))
    if (nrow(data) == 0L) {
      return(result)
    }
    for (start in seq.int(1L, nrow(data), by = 1000L)) {
      rows <- start:min(start + 999L, nrow(data))
      draws <- stats::predict(model, newdata = data[rows, , drop = FALSE], n.threads = 4L)
      result[rows, 1] <- colMeans(draws)
      if (length(quantiles)) {
        result[rows, -1] <- matrixStats::colQuantiles(draws, probs = quantiles)
      }
    }
    result
  }

  prediction <- terra::predict(
    layers, model, fun = predict_block, na.rm = TRUE,
    filename = tempfile(fileext = ".tif")
  )
  names(prediction) <- c("pred", if (length(quantiles)) paste0("q", gsub("\\.", "", quantiles)))
  prediction
}

mod_bart <- bart(x.train = dat[ , vars_sel$selected.vars], y.train = dat[ , "presence"], keeptrees = TRUE)
invisible(mod_bart$fit$state)

# Predict BART model over the environmental raster set and calculate the favorability map
gc()
bart_layers <- env_set[[vars_sel$selected.vars]]
bart_p <- predict_bart_raster(mod_bart, bart_layers)

plot(bart_p)

bart_fav <- Fav(pred = bart_p, sample.preval = prevalence(model = mod_bart))

sample_prev <- prevalence(model = mod_bart)
bart_fav <- terra::app(
  bart_p,
  fun = function(x, prev) fuzzySim::Fav(pred = x, sample.preval = prev, verbosity = 0),
  prev = sample_prev,
  cores = 4,
  filename = "output/bart_fav.tif",
  overwrite = TRUE
)

pdf("figs/bart_fav.pdf")
plot(bart_fav, main = "BART fav", col = clrs, range = c(0, 1))
plot(DEU_projected, add = TRUE, col = "white")
dev.off()

# BART variable selection and final model --------------------------------------

varimp(mod_bart, plots = TRUE)

source("https://raw.githubusercontent.com/AMBarbosa/unpackaged/master/predict_bart_df")  # I edited the BART predict function to work with data frames instead of just raster layers
bart_final_p <- predict_bart_raster(mod_bart, bart_layers, quantiles = c(0.025, 0.975))
bart_final_p

jpeg(file = "figs/fav.jpeg",width = 5, height=5,
     units = 'in', res =2000)
par(mfrow = c(2, 2))  # set 2x2 plots per window
plot(Fav(pred =  bart_final_p[[1]], sample.preval = prevalence(model = mod_bart))
 , main = "Predicted", col = clrs, range = c(0, 1), mar = c(2, 2, 2, 4))
plot(DEU2, add = T)
plot(Fav(pred =  bart_final_p[[2]], sample.preval = prevalence(model = mod_bart)), main = "Lower 95% CI bound", col = clrs, range = c(0, 1), mar = c(2, 2, 2, 4))
plot(DEU, add = T)
plot(Fav(pred =  bart_final_p[[3]], sample.preval = prevalence(model = mod_bart)), main = "Upper 95% CI bound", col = clrs, range = c(0, 1), mar = c(2, 2, 2, 4))
plot(DEU2, add = T)
plot(Fav(pred =  bart_final_p[[3]], sample.preval = prevalence(model = mod_bart)) - Fav(pred =  bart_final_p[[2]], sample.preval = prevalence(model = mod_bart_final)), main = "Uncertainty", col = clrs, range = c(0, 1), mar = c(2, 2, 2, 4))
plot(DEU2, add = T)
dev.off()


spc_col <- "presence"
var_cols <- vars_sel$selected.vars
dat_bart <- dat[complete.cases(dat[, c(spc_col, var_cols)]), ]

# Both diagnostics and stepwise selection use 50 iterations by default.
varimp.diag(x.data = dat_bart[, var_cols, drop = FALSE],
            y.data = dat_bart[[spc_col]])
set.seed(123)
varselect_bart <- variable.step(x.data = dat_bart[, var_cols, drop = FALSE],
                                y.data = dat_bart[[spc_col]])
write.csv(data.frame(variable = varselect_bart),
          "output/variables_selected_BART.csv", row.names = FALSE)

mod_bart_final <- bart(x.train = dat_bart[, varselect_bart, drop = FALSE],
                       y.train = dat_bart[[spc_col]], keeptrees = TRUE)
invisible(mod_bart_final$fit$state)
saveRDS(mod_bart_final, "output/model_BART_final.rds")
summary(mod_bart_final)

dir.create("figs", showWarnings = FALSE, recursive = TRUE)
varimp_bart_final <- varimp(mod_bart_final)
jpeg("figs/varimp.jpeg", width = 5, height = 5, units = "in", res = 300)
varimp(mod_bart_final, plots = TRUE)
dev.off()

# Predictions and credible intervals -------------------------------------------
source("https://raw.githubusercontent.com/AMBarbosa/unpackaged/master/predict_bart_df")  # I edited the BART predict function to work with data frames instead of just raster layers
bart_pred <- predict_bart_df(mod_bart_final, dat, quantiles = c(0.025, 0.975))
bart_pred$uncert <- bart_pred$q0975 - bart_pred$q0025
dat$bart_final_p <- bart_pred$pred
dat$bart_final_p_lower <- bart_pred$q0025
dat$bart_final_p_upper <- bart_pred$q0975
dat$bart_final_p_uncert <- bart_pred$uncert

bart_prevalence <- prevalence(model = mod_bart_final)
dat$bart_final_fav <- Fav(pred = dat$bart_final_p, sample.preval = bart_prevalence)
dat$bart_final_fav_lower <- Fav(pred = dat$bart_final_p_lower, sample.preval = bart_prevalence)
dat$bart_final_fav_upper <- Fav(pred = dat$bart_final_p_upper, sample.preval = bart_prevalence)
dat$bart_final_fav_uncert <- dat$bart_final_fav_upper - dat$bart_final_fav_lower

dat_points <- vect(dat, geom = c("x", "y"), crs = crs(env_set))
plot(dat_points, c("bart_final_p", "bart_final_p_lower", "bart_final_p_upper", "bart_final_p_uncert"),
     cex = 0.1, type = "continuous", col = clrs, range = c(0, 1), legend = FALSE, axes = FALSE)
plot(dat_points, c("bart_final_fav", "bart_final_fav_lower", "bart_final_fav_upper", "bart_final_fav_uncert"),
     cex = 0.1, type = "continuous", col = clrs, range = c(0, 1), legend = FALSE, axes = FALSE)

final_layers <- env_set[[varselect_bart]]
final_stack <- raster::stack(lapply(seq_len(nlyr(final_layers)), function(i) {
  as(final_layers[[i]], "Raster")
}))
names(final_stack) <- names(final_layers)
bart_final_p <- predict_bart_raster(mod_bart_final, final_layers,
                                    quantiles = c(0.025, 0.975))
crs(bart_final_p) <- crs(env_set)
bart_final_fav <- Fav(pred = bart_final_p, sample.preval = bart_prevalence)

jpeg("figs/fav.jpeg", width = 8, height = 8, units = "in", res = 300)
par(mfrow = c(2, 2))
plot(bart_final_fav[[1]], main = "Predicted", col = clrs, range = c(0, 1))
plot(DEU_projected, add = TRUE)
plot(bart_final_fav[[2]], main = "Lower 95% CI bound", col = clrs, range = c(0, 1))
plot(DEU_projected, add = TRUE)
plot(bart_final_fav[[3]], main = "Upper 95% CI bound", col = clrs, range = c(0, 1))
plot(DEU_projected, add = TRUE)
plot(bart_final_fav[[3]] - bart_final_fav[[2]], main = "Uncertainty", col = clrs, range = c(0, 1))
plot(DEU_projected, add = TRUE)
dev.off()

presences <- subset(dat, presence == 1)
absences <- subset(dat, presence == 0)
jpeg("figs/fava.jpeg", width = 5, height = 5, units = "in", res = 300)
plot(bart_final_fav[[1]], main = "Predicted", col = clrs, range = c(0, 1))
points(absences[, c("x", "y")], pch = 21, col = "white")
points(presences[, c("x", "y")], pch = 21, col = "red")
plot(DEU_projected, add = TRUE)
dev.off()

bart_pred_sorted <- bart_pred[order(bart_pred$pred), ]
par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))
plot(bart_pred_sorted$pred, pch = ".")
points(bart_pred_sorted$q0025, pch = ".", col = "darkgrey")
points(bart_pred_sorted$q0975, pch = ".", col = "darkgrey")
plot(dat$bart_final_p, dat$bart_final_p_uncert, pch = 20)
plot(dat$bart_final_fav, dat$bart_final_fav_uncert, pch = 20)

# Partial dependence ------------------------------------------------------------

ranked_variables <- as.character(varimp_bart_final$names[
  order(varimp_bart_final$varimps, decreasing = TRUE)
])
for (i in seq_len(min(2, length(ranked_variables)))) {
  partial_plot <- embarcadero::partial(mod_bart_final, x.vars = ranked_variables[i], trace = FALSE)
  jpeg(paste0("figs/imp", i, ".jpeg"), width = 5, height = 5, units = "in", res = 300)
  print(partial_plot[[1]])
  dev.off()

  predictor_values <- unique(dat_bart[[ranked_variables[i]]])
  if (length(predictor_values) == 2 && !setequal(predictor_values, c(0, 1))) {
    warning("Skipping spatial partial dependence for non-0/1 binary predictor: ", ranked_variables[i])
  } else {
    # spartial already applies pnorm to continuous predictors.
    spatial_partial <- spartial(mod_bart_final, envs = final_stack, x.vars = ranked_variables[i],
                                transform = length(predictor_values) == 2)
    plot(spatial_partial, main = paste("partial prediction:", ranked_variables[i]), col = clrs)
  }
}

if (length(ranked_variables) >= 2) {
  partial_bart_1st2nd <- pd2bart(mod_bart_final, xind = ranked_variables[1:2], pl = FALSE)
  jpeg("figs/imp2_2.jpeg", width = 5, height = 5, units = "in", res = 300)
  plot(partial_bart_1st2nd)
  dev.off()
}

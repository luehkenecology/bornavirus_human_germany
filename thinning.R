##########
# set working directory
##########
RPROJ <- list(PROJHOME = normalizePath(getwd()))
attach(RPROJ)
rm(RPROJ) 
getwd()

# libraries
library(fuzzySim)
library(terra)

Species_data <- read.csv("data/species_data.csv",sep=";",h=T) ### data_tot_model_final.csv


pres_points <- vect(Species_data, geom = c("x", "y"), 
                    keepgeom = TRUE, crs = "epsg:4326")  # because this is the CRS of the GBIF coordinates, as per GBIF website - change as appropriate!

layer_cut <- rast(paste("output/enviro_buffer/","grass","_",1000,".grd",sep=""))

dat <- gridRecords(rst = layer_cut, 
                   pres.coords = pres_points[ , c("x", "y")],
                   abs.coords = pres_points[ , c("x", "y")])

write.table(dat[,2:3], "output/pres_thinned.csv", sep = ";")


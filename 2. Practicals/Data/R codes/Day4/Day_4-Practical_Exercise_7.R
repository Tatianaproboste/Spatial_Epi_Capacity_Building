##Day 4 - Practical Exercise 7

##Hello everyone. Thank you for participating in this workshop.
##Lines that start with a # character represent comments in an R file,
##which means that they are not treated as R code.These lines will all appear
##in pale green text.

##For each of the lines of code in the exercise, you will need to press
##the CTRL and ENTER keys together to execute that line of code.


## ---------------------------------------------------------------------------------------
##
# Getting started with Practical Exercise materials in RStudio
##
## ---------------------------------------------------------------------------------------


## ---------------------------------------------------------------------------------------
# In RStudio, choose Session > Set Working Directory > To Source File Location.
# This allows the relative data paths below to resolve without a personal directory path.


## ---------------------------------------------------------------------------------------
# Load all the required packages for this practical exercise
library(terra)
library(sf)
library(rgbif)
library(dplyr)
library(ggplot2)
library(dplyr)
library(tidyterra)
library(biomod2)


## ---------------------------------------------------------------------------------------
##
# Retrieving input data
##
## ---------------------------------------------------------------------------------------


## ---------------------------------------------------------------------------------------
# Extract extent of Maharashtra state
maharashtra_districts <- st_read("data/Maharashtra_Districts_WGS1984.shp")
maharashtra_extent <- ext(maharashtra_districts)

wkt_polygon <- paste0("POLYGON((",
                      maharashtra_extent[1], " ", maharashtra_extent[3], ", ",
                      maharashtra_extent[2], " ", maharashtra_extent[3], ", ",
                      maharashtra_extent[2], " ", maharashtra_extent[4], ", ",
                      maharashtra_extent[1], " ", maharashtra_extent[4], ", ",
                      maharashtra_extent[1], " ", maharashtra_extent[3], "))")


## ---------------------------------------------------------------------------------------
species_name <- 'Anser indicus'
gbif_data_species <- occ_data(scientificName = species_name,
                              geometry = wkt_polygon,
                              limit = 500,
                              hasCoordinate = TRUE)


## ---------------------------------------------------------------------------------------
head(gbif_data_species$data)


## ---------------------------------------------------------------------------------------
occ_species <- gbif_data_species$data %>%
               dplyr::select(lon = decimalLongitude,
                             lat = decimalLatitude)


## ---------------------------------------------------------------------------------------
occ_species_sf <- st_as_sf(occ_species,
                           coords = c("lon", "lat"),
                           crs = st_crs(maharashtra_districts))


## ---------------------------------------------------------------------------------------
occ_species_maha_sf <- st_filter(occ_species_sf, maharashtra_districts)

ggplot() +
  geom_sf(data = maharashtra_districts) +
  geom_sf(data = occ_species_maha_sf, color = "red") +
  labs(title = paste0("GBIF Occurrence Records for Maharashtra: ", species_name),
       x = "Longitude", y = "Latitude")


## ---------------------------------------------------------------------------------------
saveRDS(occ_species_maha_sf,
        "data/gbif_anser_indicus_maharashtra.rds")


## ---------------------------------------------------------------------------------------
predictors <- rast('data/sdm_inputs.tif')
plot(predictors)

## ---------------------------------------------------------------------------------------
##
# Creating a species distribution model (SDM)
##
## ---------------------------------------------------------------------------------------


#NOTE:Add "_ex4" to the rds filename if you have not created it in Practical Exercise 3
## ---------------------------------------------------------------------------------------
maharashtra_districts <- st_read("data/Maharashtra_Districts_WGS1984.shp")
occ_species_sf <- readRDS("data/gbif_anser_indicus_maharashtra.rds")
predictors <- rast('data/sdm_inputs.tif')


## ---------------------------------------------------------------------------------------
occ_coordinates <- st_coordinates(occ_species_sf)
occ_df <- data.frame(lat = occ_coordinates[,'Y'],
                     lon = occ_coordinates[,'X'],
                     presence = 1)


## ---------------------------------------------------------------------------------------
species_name <- 'Anser indicus'
myBiomodData.r <- BIOMOD_FormatingData(resp.var = occ_df$presence,
                                       expl.var = predictors,
                                       resp.xy = occ_df[, c('lon', 'lat')],
                                       resp.name = species_name,
                                       PA.nb.rep = 1,
                                       PA.nb.absences = 1000,
                                       PA.strategy = 'disk',
                                       filter.raster = TRUE)


## ---------------------------------------------------------------------------------------
myBiomodModelOut <- BIOMOD_Modeling(bm.format = myBiomodData.r,
                                    modeling.id = 'AllModels',
                                    models = c("GBM" , "XGBOOST", "MAXNET", "RF"),
                                    CV.strategy = 'random',
                                    CV.nb.rep = 2,
                                    CV.perc = 0.8,
                                    var.import = 3,
                                    metric.eval = c('TSS','AUCroc'),
                                    seed = 42)


## ---------------------------------------------------------------------------------------
bm_PlotEvalMean(myBiomodModelOut, dataset='calibration')
bm_PlotEvalMean(myBiomodModelOut, dataset='validation')


## ---------------------------------------------------------------------------------------
bm_PlotVarImpBoxplot(bm.out = myBiomodModelOut, group.by = c('expl.var', 'algo', 'algo'))


## ---------------------------------------------------------------------------------------
##
# Creating an ensemble SDM
##
## ---------------------------------------------------------------------------------------


## ---------------------------------------------------------------------------------------
myBiomodEM <- BIOMOD_EnsembleModeling(bm.mod = myBiomodModelOut,
                                      models.chosen = 'all',
                                      em.by = 'all',
                                      em.algo = c('EMmean'),
                                      metric.eval = c('TSS', 'AUCroc'),
                                      var.import = 3,
                                      seed = 42)


## ---------------------------------------------------------------------------------------
get_evaluations(myBiomodEM)


## ---------------------------------------------------------------------------------------
bm_PlotVarImpBoxplot(bm.out = myBiomodEM, group.by = c('algo', 'expl.var', 'merged.by.run'))


## ---------------------------------------------------------------------------------------
myBiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = myBiomodEM,
                                             proj.name = 'CurrentEM',
                                             new.env = predictors,
                                             models.chosen = 'all',
                                             metric.binary = 'all',
                                             metric.filter = 'all')


## ---------------------------------------------------------------------------------------
em_raster <- get_predictions(myBiomodEMProj)

library(ggplot2)
ggplot() +
  geom_spatraster(data = em_raster[[2]]) +
  scale_fill_viridis_c(na.value = NA)+
  geom_sf(data = occ_species_sf, color = "red") +
  labs(title=paste0("SDM Ensemble Model and GBIF occurrence data for ", species_name),
       x = "Longitude", y = "Latitude")



## ---------------------------------------------------------------------------------------
# END OF PRACTICAL EXERCISE 7
## ---------------------------------------------------------------------------------------
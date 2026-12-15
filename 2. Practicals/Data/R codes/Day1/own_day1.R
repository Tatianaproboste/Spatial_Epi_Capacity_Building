# In RStudio, choose Session > Set Working Directory > To Source File Location.
# This allows the relative data paths below to resolve without a personal directory path.

# Install packages
packages_vector <- c("tidyterra",
                     "sf",
                     "raster",
                     "dplyr",
                     "biomod2",
                     "rgbif",
                     "lavaan",
                     "lavaanPlot",
                     "ggplot2",
                     "ggpubr")
install.packages(packages_vector)

# Get the bioclim raster from source (world temp variation)
library(terra)
bioclim_1 <- rast("./data/wc2.1_5m_bio_1.tif")
plot(bioclim_1)

# Get the vector file for India (describes data in terms of areas and coordinates)
library(sf)
sfIndiaStates <- st_read("./data/India_State_Boundary_WGS1984.shp")
plot(sfIndiaStates)

# Crop the world map to area defined by vector file (see what mask does)
cropped_bioclim_1 <- crop(bioclim_1, sfIndiaStates, mask = T)
cropped_bioclim_1.1 <- crop(bioclim_1, sfIndiaStates, mask = F)
plot(cropped_bioclim_1.1)

# Overlay the two plots so you get state boundaries plus climate data
# Geometry means don't fill the areas with colour, just plot boundaries.
# Two lines of code follow each other for an overlay.
plot(cropped_bioclim_1)
plot(sfIndiaStates ["geometry"], add = T)

#Load WAHIS data
wahis_data <- read.csv("data/Outbreaks_India_(WAHIS).csv")

#Filter data to only keep outbreaks of Highly Pathogenic Avian Influenza
library(dplyr)
wahis_aiv <- dplyr::filter(wahis_data, grepl('HPAI', diseaseName))

# Create a feature object (specify which columns to use for 
# point data, and also which map (coordinate reference system, crs) to plot
# the points on))
sp_wahis_aiv <- st_as_sf(wahis_aiv, coords = c("longitude", "latitude"), 
                         crs = st_crs(sfIndiaStates))
# This now means that instead of lat and long columns, you have a point
# defined by those coordinates for each row.

# GGplot to visualise these points, specify which two data to plot
# (the map of India and the new dataframe with coordinates)
library(ggplot2)
ggplot()+
  geom_sf(data = sfIndiaStates) +
  geom_sf(data = sp_wahis_aiv, pch = 4, color = "red")

# Rasterise this point data in the same resolution as bioclim
r_AIV <- rasterize(sp_wahis_aiv, cropped_bioclim_1, fun='sum')
plot(r_AIV)

# However that resolution was too fine, so need to make larger by
# aggregating raster data
r_AIV_aggregated <- aggregate(r_AIV, fact = 10, fun=sum, na.rm=TRUE)
plot(r_AIV_aggregated)
# Name this file
names(r_AIV_aggregated) <- "AIV_cases"

# Now combine this with India states + point data
library(tidyterra)
ggplot()+
  geom_sf(data = sfIndiaStates) +
  geom_spatraster(data = r_AIV_aggregated) +
  scale_fill_viridis_c(na.value = NA) +
  geom_sf(data = sp_wahis_aiv, col = 'red', cex = 0.5, pch = 16)

# Now draw the original climate map alongside this one
bioclim_1_plot <- ggplot() + 
  geom_spatraster(data=cropped_bioclim_1) +
  scale_fill_viridis_c(option = "turbo", na.value = NA)

r_avi_plot <- ggplot() +
  geom_sf(data = sfIndiaStates) +
  geom_spatraster(data = r_AIV_aggregated) +
  scale_fill_viridis_c(na.value = NA)

library(ggpubr)
ggarrange(
  bioclim_1_plot, r_avi_plot,
  align = "v", ncol = 2,
  labels = c("Bioclim1", "AIV cases raster")
) 

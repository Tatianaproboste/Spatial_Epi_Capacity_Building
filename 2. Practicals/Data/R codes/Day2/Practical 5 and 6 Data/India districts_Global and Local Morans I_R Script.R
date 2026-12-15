

#-----------------------------------------------------------#
# Practical 5 - Global Moran's I                            # 
#-----------------------------------------------------------#

#Step 1: Install packages 
install.packages(c("sf", "spdep", "dplyr", "readxl", "ggplot2", "viridis"))

#Step 2: Load libraries
library(sf)    
library(spdep)  
library(dplyr)   
library(readxl)
library(ggplot2)
library(viridis)

# In RStudio, choose Session > Set Working Directory > To Source File Location.
# This allows the data paths below to resolve without a machine-specific directory path.

#Step 3: Load the data file with the outcome/exposure data using the command:
myData <- read_excel("Domestic birds_H5N1_India district level_missing data.xlsx") 

#check the structure (str) of the data file. It shows columns and types
str(myData)

#check the first few rows in the data file.
head(myData) 

#check missingness in the dataset
anyNA(myData)



#Step 4: Load the shapefile  
#st_read() needs the .shp files companions (.dbf, .shx, .prj) in the same folder
India_sf <- st_read("India district shapefile/in_district.shp")

#view data in shapefile
View(India_sf) 

#plot shapefile
plot(India_sf["dtname"])

library(ggplot2)
ggplot(India_sf) +
  geom_sf() +
  theme_minimal()


#Step 5: check geographic identifies
myData$dtname
India_sf$dtname 

nrow(myData)
nrow(India_sf)

any(duplicated(myData$dtname))
any(duplicated(India_sf$dtname))


#Step 6: Join data to shapefile
india_district <- India_sf %>%
  inner_join(myData, by = "dtname")



#Step 7: Check the joined data
View(india_district)

sum(is.na(india_district$totalCases))



#Step 8: Plot the totalCases
ggplot(india_district) +
  geom_sf(aes(fill = totalCases), color = "white", size = 0.2) +
  scale_fill_viridis(option = "plasma", direction = -1, 
                     name = "Total cases of H5N1 (HPAI)",
                     labels = scales::comma) +
  labs(
    title = "Total cases of H5N1 for West Bengal districts") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

#Remove any districts or islands that don't have a value for totalCases
india_district_clean <- india_district |>
  dplyr::filter(!is.na(totalCases))


ggplot(india_district_clean) +
  geom_sf(aes(fill = totalCases), color = "white", size = 0.2) +
  scale_fill_viridis(option = "plasma", direction = -1, 
                     name = "Total cases of H5N1 (HPAI)",
                     labels = scales::comma) +
  labs(
    title = "Total cases of H5N1 for West Bengal districts") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

#optional themes for ggplot2
#theme_void() +
#theme_bw() +


#Step 9: Calculate rate per 100,000 birds
india_district_clean <- india_district_clean %>%
  mutate(
    rate_per_100k = (totalCases / domesticBirdPop) * 100000
  )


#Step 10: Creating spatial neighbours 

#Reproject to planar CRS
#india_district_clean <- st_transform(india_district_clean, 3857)

#Queen contiguity matrix
nb_queen <- poly2nb(india_district_clean, queen = TRUE)   # default is queen contiguity
nb_queen

#Check which states (polygons) have no neighbours
which(card(nb_queen) == 0)
#0

india_district_clean$dtname[card(nb_queen) == 0]
# 0


#Rook contiguity matrix
nb_rook  <- poly2nb(india_district_clean, queen = FALSE)
nb_rook


#Step 11: Get a summary of nb_queen
summary(nb_queen)  


#Plot contiguity 
#Convert sf to sp for plotting
library(sp)
india_sp <- as(india_district_clean, "Spatial")
coords <- coordinates(india_sp)

#Plot polygons + neighbour graph
plot(india_sp, border = "lightgrey")
plot(nb_queen, coords, pch = 19, cex = 0.6, add = TRUE, col = "red")
text(coords, labels = 1:length(nb_queen), cex = 0.8, col = "blue")


#Step 12: Create spatial weights
lw_row <- nb2listw(nb_queen, style = "W")  # row-standardised, sums to 1
summary(lw_row)


#Step 13: Calculate Global Moran's I for your variable of interest
#zero.policy = TRUE: Lets districts with no neightbours get zero weight instead of throwing an error. 
#Confirm that they are real islands first and not a problem in the data.

#Option 1: moran.test() - the standard Global Moran's I test
g_moran <- moran.test(india_district_clean$rate_per_100k, lw_row, zero.policy = TRUE)
g_moran

g_moran[["estimate"]][["Moran I statistic"]] # Moran's I
g_moran[["statistic"]] # z-score
g_moran[["p.value"]] # p-value

#Option 2: moran.mc() - a distribution-free robutness check
set.seed(123)
moran_mc <- moran.mc(india_district_clean$rate_per_100k, lw_row, nsim = 999, zero.policy = TRUE)
moran_mc



#Step 14: Plot the results
#Option 1: moran.test() - the standard Global Moran's I test
plot.new()  # ensure a fresh device
abline(v = g_moran$statistic, col = "red")
moran.plot(india_district_clean$rate_per_100k, lw_row)

#Option 2: moran.mc() - a distribution-free robutness check
plot.new()  # ensure a fresh device
abline(v = moran_mc$statistic, col = "red", lwd = 2)
moran.plot(as.numeric(india_district_clean$rate_per_100k), lw_row)




#-----------------------------------------------------------#
# Practical 6 - Local Moran's I (LISA clustering)           # 
#-----------------------------------------------------------#

#Step 1: Load libraries
library(sf)    
library(spdep)  
library(dplyr)   
library(readxl)
library(ggplot2)
library(viridis)



#Step 2: Run Local Moran's I 
local_moran <- localmoran(india_district_clean$rate_per_100k, lw_row)

head(local_moran)

colnames(local_moran)


#Step 4: Attach results to your spatial data
india_district_clean$Ii   <- local_moran[, "Ii"]
india_district_clean$Z.Ii <- local_moran[, "Z.Ii"]
india_district_clean$p_value <- local_moran[, "Pr(z != E(Ii))"]



#Step 5: Compute the spatial lag

india_district_clean$rate_per_100k_std <- scale(india_district_clean$rate_per_100k)[,1]

india_district_clean$rate_per_100k_lag <- lag.listw(
  lw_row,
  india_district_clean$rate_per_100k_std
)


#Step 6: Classify into LISA Quadrants
india_district_clean$quadrant <- case_when(
  india_district_clean$rate_per_100k_std > 0 & india_district_clean$rate_per_100k_lag > 0 ~ "High-High",
  india_district_clean$rate_per_100k_std < 0 & india_district_clean$rate_per_100k_lag < 0 ~ "Low-Low",
  india_district_clean$rate_per_100k_std > 0 & india_district_clean$rate_per_100k_lag < 0 ~ "High-Low",
  india_district_clean$rate_per_100k_std < 0 & india_district_clean$rate_per_100k_lag > 0 ~ "Low-High"
)



#Step 7: Classify into LISA Quadrants
india_district_clean$quadrant_sig <- ifelse(
  india_district_clean$p_value < 0.05,
  india_district_clean$quadrant,
  "Not significant"
)



table(india_district_clean$quadrant_sig)

#      High-High        Low-High Not significant 
#          1               1              18 

#Instead of using p_value, swap it for the FDR-adjusted p-value:  ​

india_district_clean$p_adj <- p.adjust(india_district_clean$p_value,
                        method = "fdr")

india_district_clean$quadrant_sig <- ifelse(
  india_district_clean$p_adj < 0.05,
  india_district_clean$quadrant,
  "Not significant"
)


#Step 8: Map the LISA Clusters

ggplot(india_district_clean) +
  geom_sf(aes(fill = quadrant_sig), color = "white", size = 0.1) +
  scale_fill_manual(values = c( "High-High" = "#B23A3A", "Low-Low" = "#065A82","High-Low" = "#D98BA5", 
                                "Low-High" = "#8FC7D9", "Not significant" = "#E5E9ED")) +
  theme_void(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right") +
  labs(title = "LISA Cluster Map", fill = "Cluster type")


#Step 9: Export data 
india_district_clean_df <- as.data.frame(india_district_clean)

library(writexl)
write_xlsx(india_district_clean_df, "india_district_clean_LISA clustering.xlsx")



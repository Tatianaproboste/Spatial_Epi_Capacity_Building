
#--------------------------------------------# 
#   Semivariograms - coordinates data    
#   World Bank Spatial Epidemiology Sept 2026
#--------------------------------------------#

# ============================================================
# Step 1: Install packages 
# ============================================================

install.packages(c("sf", "dplyr", "readxl", "ggplot2", "gstat", "gridExtra"))

# ============================================================
# Step 2: Load libraries and set working directory
# ============================================================

library(sf)    
library(dplyr)   
library(readxl)
library(ggplot2)
library(gstat)
library(gridExtra)

# In RStudio, choose Session > Set Working Directory > To Source File Location.
# This allows the data file below to resolve without a personal directory path.

# ============================================================
# Step 3: Load the data file with the outcome/exposure data using the command:
# ============================================================

myData_coords <- read_excel("H5N1_tutorial_coordinates_India_WB.xlsx") 


#check the structure (str) of the data file. It shows columns and types
str(myData_coords)

#check the first few rows in the data file.
head(myData_coords) 

#check missingness in the dataset
any(is.na(myData_coords$totalCases))


# ============================================================
# Step 4: Clean dataframe
# ============================================================

#Drop rows where totalCases is NA
myData_coords <- myData_coords %>%
  filter(!is.na(totalCases))


# ============================================================
# Step 5: Calculate Incidence Proportion (%)
# ============================================================

myData_coords <- myData_coords %>%
  mutate(
    incidence_prop_pct = (totalCases / birds_at_risk) * 100
  )

# ============================================================
# Step 6: Prepare outbreak coordinates
# ============================================================

#Filter the dataset to include only H5N1 outbreaks,
#then convert the latitude and longitude columns into spatial
#point data using the WGS84 coordinate reference system (EPSG:4326)

h5n1 <- myData_coords %>%
  filter(grepl("H5N1", diseaseName)) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

#Convert the coordinates from geographic latitude/longitude
#to a projected coordinate system (Web Mercator, EPSG:3857).
#Projected coordinates are required for distance-based
#spatial analysis such as semivariograms.

h5n1 <- st_transform(h5n1, 3857)


# ============================================================
# Step 7: Plotting data source 
# ============================================================

#Spatial distribution of outbreaks

ggplot(h5n1) +
  geom_sf(aes(color = incidence_prop_pct), size = 2) +
  scale_color_viridis_c() +
  theme_minimal() +
  labs(title = "Spatial Distribution of H5N1 Outbreaks",
       color = "Incidence Proportion (%)")

#Histogram of  Incidence Proportion
ggplot(myData_coords, aes(x = incidence_prop_pct)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white") +
  theme_minimal() +
  labs(title = "Distribution of Incidence Proportion", x = "Incidence Proportion (%)", y = "Count")

# =================================================================================
# Step 8: Calculate maximum distance (cutoff) using projected coordinates (metres)
# =================================================================================

coords <- st_coordinates(h5n1)

x_range <- max(coords[,1]) - min(coords[,1])
y_range <- max(coords[,2]) - min(coords[,2])

maxdist <- min(x_range, y_range) / 2
maxdist   
#[1] 1072101


# ============================================================
# Step 9: Create a geostatistical object (raw cases)
# ============================================================

library(gstat)

g_cases <- gstat(
  id = "cases",
  formula = totalCases ~ 1,
  data = h5n1
)

# ============================================================
# Step 10: Compute the empirical semivariogram and plot (raw cases)
# ============================================================

#This produces distance bins and semivariance values.
v_emp_cases <- variogram(
  g_cases,
  cutoff = maxdist,
    width = maxdist / 10   # 10 bins  (add more bins if you have more coordinates)
)

#Inspect the number of pairs
#dist — distance: The average distance between pairs of outbreak locations within each distance bin.

#gamma — semivariance: This is the semivariance for that distance bin. 
#    It represents how different the totalCases values are between outbreak locations at that particular distance.
#        Low gamma: outbreak locations at that distance tend to have similar case counts
#        High gamma: outbreak locations at that distance tend to have more different case counts
#    This is the value that is plotted on the y-axis of your empirical semivariogram.

#np — number of pairs: np means number of pairs.
#    It tells you how many pairs of outbreak locations were used to calculate the semivariance for that distance bin.

v_emp_cases[, c("dist", "gamma", "np")]

max(v_emp_cases$gamma)
#[1] 21271.85

#Plot the empirical semivariogram
plot(v_emp_cases, main = "Empirical Semivariogram: Raw Total Cases")


# ============================================================
# Step 11: Fit a theoretical semivariogram model (raw cases)
# ============================================================

# The empirical semivariogram (v_emp_cases) shows how the
# observed spatial similarity in totalCases changes with
# distance between locations.

# We now fit several theoretical semivariogram models to the
# empirical semivariogram.

# The candidate models used here are:
#   - Spherical (Sph)
#   - Exponential (Exp)
#   - Gaussian (Gau)
#   - Linear (Lin)
#
# Each model makes a different assumption about how spatial
# dependence changes with distance.

# IMPORTANT:
# We fit each candidate model separately rather than asking
# R to choose one automatically. This allows us to inspect
# the results of each model, including:

#   1. The fitted parameter values
#   2. The sum of squared errors (SSErr)
#   3. Whether the model fitting produced warnings
#   4. Whether the optimisation converged successfully
#   5. Whether the fitted parameters are sensible

# A model should NOT be selected based on SSErr alone.
# A model can have a relatively small SSErr but still have
# problems with convergence or parameter estimation.

# Therefore, model fit, warnings, convergence and the
# biological/spatial interpretation of the model should all
# be considered together.




# The starting values provide initial estimates for the
# parameters that fit.variogram() will optimise.

# psill_start:
#   Starting estimate of the partial sill. This represents
#   the amount of spatially structured variation.
#   It is the difference between the sill and nugget: psill = sill − nugget.

# range_start:
#   Starting estimate of the range, which represents the
#   approximate distance over which spatial correlation
#   occurs.

# nugget_start:
#   Starting estimate of the nugget effect, representing
#   variation occurring at very short distances and/or
#   measurement or sampling error. It is the semivariance 
#   right at distance 0. In theory this should be zero 
#   (a point compared to itself has zero variance), but in 
#   real data it's usually greater than zero because of
#   measurement error, micro-scale variation smaller than 
#   your sampling distance, or just noise.

# These are starting values, NOT the final parameter estimates.
# fit.variogram() will attempt to optimise them for each model.


#Get the starting nugget, psill and range rather than hand picking starting values
nugget_start <- min(v_emp_cases$gamma)
psill_start  <- diff(range(v_emp_cases$gamma))
range_start  <- v_emp_cases$dist[which.max(v_emp_cases$gamma)]

#Report the results
cat("Starting values -> nugget:", nugget_start,
    " psill:", psill_start,
    " range:", range_start, "\n")

#Starting values -> nugget: 15091.29  psill: 6180.553  range: 806161 


#Use the function to fit several candidate models to on empirical semivariogram and report their SSErr side by side
fit_and_compare <- function(v_emp, nugget0, psill0, range0, label = "") {
  models <- list(
    Sph = vgm(psill = psill0, model = "Sph", range = range0, nugget = nugget0),
    Exp = vgm(psill = psill0, model = "Exp", range = range0, nugget = nugget0),
    Gau = vgm(psill = psill0, model = "Gau", range = range0, nugget = nugget0),
    Lin = vgm(psill = psill0, model = "Lin", range = range0, nugget = nugget0)
  )
  
  fits <- lapply(models, function(m) {
    tryCatch(fit.variogram(v_emp, model = m), error = function(e) NA)
  })
  
  sserr <- sapply(fits, function(f) {
    if (is.list(f) || is.data.frame(f)) attr(f, "SSErr") else NA
  })
  
  cat("\n--- Model comparison:", label, "---\n")
  print(data.frame(model = names(sserr), SSErr = unlist(sserr)))
  
  invisible(fits)
}

#Report the results from the function
fits_cases <- fit_and_compare(
  v_emp_cases,
  nugget0 = nugget_start,
  psill0  = psill_start,
  range0  = range_start,
  label   = "Raw Total Cases"
)

#Choose the semivariogram shape (Exp / Sph etc with the lowest SSErr)
v_mod_cases <- fits_cases$Lin   # swap to fits_cases $Sph / $Exp / $Gau / $Lin as needed
v_mod_cases

#If linear is the best fit model, the semivariance continues increasing with distance rather than reaching a clear plateau.


# ============================================================
# Step 12: Plot the model curve
# ============================================================

#If you don't like scientific notation in plots, you can remove using: options(scipen = 999)
#Or turn it on with: options(scipen = 0)

plot(v_emp_cases, v_mod_cases, main = "Linear Model Fit: Raw Total Cases")


#---------------------------------------------------------------------#

## In your own time, transform the raw counts into log transformed data and fit variogram

## Optional diagnostic: Log-transform totalCases 
myData_coords_log <- myData_coords %>%
  mutate(log_totalCases = log1p(totalCases))

h5n1_log <- myData_coords_log %>%
  filter(grepl("H5N1", diseaseName)) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
  st_transform(3857)

g_cases_log <- gstat(id = "log_cases", formula = log_totalCases ~ 1, data = h5n1_log)
v_emp_cases_log <- variogram(g_cases_log, cutoff = maxdist, width = maxdist / 10)
plot(v_emp_cases_log, main = "Empirical Semivariogram: log1p(Total Cases)")

#In your own time: re-run code from the start of Step 11 on the log-transformed data 

#---------------------------------------------------------------------#

# ============================================================
# Step 13: Compare raw vs incidence proportion semivariograms 
# ============================================================

# Geostatistical object for incidence proportion
g_incidence <- gstat(
  id = "incidence",
  formula = incidence_prop_pct ~ 1,
  data = h5n1
)

# Empirical semivariogram for incidence proportion
v_emp_incidence <- variogram(
  g_incidence,
  cutoff = maxdist,
  width  = maxdist / 10
)

v_emp_incidence[, c("dist", "gamma", "np")]


# Side-by-side comparison
library(gridExtra)

p1 <- plot(v_emp_cases,     main = "Semivariogram: Raw Total Cases")
p2 <- plot(v_emp_incidence, main = "Semivariogram: Incidence Proportion (%)")
grid.arrange(p1, p2, ncol = 2)


# ============================================================
# Step 14: Fit models to both and compare 
# ============================================================

nugget_start_inc <- min(v_emp_incidence$gamma)
nugget_start_inc

psill_start_inc  <- diff(range(v_emp_incidence$gamma))
psill_start_inc

range_start_inc  <- v_emp_incidence$dist[which.max(v_emp_incidence$gamma)]
range_start_inc


fits_incidence <- fit_and_compare(
  v_emp_incidence,
  nugget0 = nugget_start_inc,
  psill0  = psill_start_inc,
  range0  = range_start_inc,
  label   = "Incidence Proportion (%)"
)

#Choose the semivariogram shape (Exp / Sph etc with the lowest SSErr)
v_mod_lin <- fits_incidence$Lin
v_mod_lin

v_mod_exp <- fits_incidence$Exp
v_mod_exp

v_mod_sph <- fits_incidence$Sph
v_mod_sph

v_mod_gau <- fits_incidence$Gau
v_mod_gau


# ============================================================
# Step 15: Plot Exp, Sph, Lin side-by-side
# ============================================================

library(gridExtra)
p_exp <- plot(v_emp_incidence, v_mod_exp, main = "Incidence (%) - Exponential Model")
p_sph <- plot(v_emp_incidence, v_mod_sph, main = "Incidence (%) - Spherical Model")
p_gau <- plot(v_emp_incidence, v_mod_gau, main = "Incidence (%) - Gaussian Model")
p_lin <- plot(v_emp_incidence, v_mod_lin, main = "Incidence (%) - Linear Model")

grid.arrange(p_exp, p_sph, p_gau, p_lin, ncol = 2)




#-------------------------------------#
#     HOW TO CHECK THE WARNINGS       #
#-------------------------------------# 

# ============================================================
# Step 1: Fit candidate theoretical semivariogram models
# ============================================================
# ------------------------------------------------------------
# Starting values
# ------------------------------------------------------------

#Already identified above
nugget_start_inc <- min(v_emp_incidence$gamma)
nugget_start_inc

psill_start_inc  <- diff(range(v_emp_incidence$gamma))
psill_start_inc

range_start_inc  <- v_emp_incidence$dist[which.max(v_emp_incidence$gamma)]
range_start_inc



# ============================================================
# Fit the Spherical model
# ============================================================

# The spherical model is commonly used for spatial data.
#
# It increases with distance and reaches the sill at a
# finite range. Beyond the range, observations are treated
# as having little or no additional spatial correlation.
#
# We fit the spherical model separately so that its fit can
# be examined independently of the other candidate models.

fit_sph_inc <- fit.variogram(
  v_emp_cases,
  vgm(
    psill = psill_start_inc,
    model = "Sph",
    range = range_start_inc,
    nugget = nugget_start_inc
  )
)

# View the fitted parameters
fit_sph_inc


# ------------------------------------------------------------
# Check for warnings from the spherical model
# ------------------------------------------------------------

# fit.variogram() can produce warnings if the optimisation
# has difficulty estimating the model parameters.
#
# Warnings are important because they may indicate that the
# fitted parameters should not be interpreted as a reliable
# final solution.
#
# For example, warnings can indicate problems such as:
#   - failure of the optimisation procedure to converge
#   - parameters being pushed towards their boundaries
#   - a singular model
#   - insufficient information in the empirical semivariogram
#     to estimate all parameters reliably
#
# A low SSErr does not automatically make a model acceptable
# if the fitting process produced an important warning.


# ============================================================
# Fit the Exponential model
# ============================================================

# The exponential model describes a gradual increase in
# semivariance with distance.
#
# Unlike the spherical model, it approaches the sill
# asymptotically rather than reaching it at a clearly defined
# finite range.
#
# Again, this model is fitted separately so that its
# parameters and fitting behaviour can be inspected.

fit_exp_inc <- fit.variogram(
  v_emp_cases,
  vgm(
    psill = psill_start_inc,
    model = "Exp",
    range = range_start_inc,
    nugget = nugget_start_inc
  )
)

# View the fitted parameters
fit_exp_inc


# ============================================================
# Fit the Gaussian model
# ============================================================

# The Gaussian model represents a very smooth change in
# spatial similarity with increasing distance.
#
# It can be useful when the spatial process is expected to
# change smoothly across space.
#
# As with the other models, the Gaussian model is fitted
# independently.

fit_gau_inc <- fit.variogram(
  v_emp_cases,
  vgm(
    psill = psill_start_inc,
    model = "Gau",
    range = range_start_inc,
    nugget = nugget_start_inc
  )
)

# View the fitted parameters
fit_gau_inc


# ============================================================
# Fit the Linear model
# ============================================================

# The linear model assumes that semivariance continues to
# increase approximately linearly with distance.
#
# Unlike the spherical, exponential and Gaussian models,
# the linear model does not have the same finite sill/range
# behaviour.
#
# This means that a linear model can sometimes provide a good
# mathematical description of an empirical semivariogram that
# does not show a clear levelling-off within the distances
# represented in the data.
#
# However, this should be interpreted carefully. A linear fit
# may indicate that spatial dependence is still changing
# across the observed distance range rather than demonstrating
# that the underlying process truly has an indefinitely
# increasing semivariance.

fit_lin_inc <- fit.variogram(
  v_emp_cases,
  vgm(
    psill = psill_start_inc,
    model = "Lin",
    range = range_start_inc,
    nugget = nugget_start_inc
  )
)

# View the fitted parameters
fit_lin_inc


# ============================================================
# Step 2: Compare the fitted models
# ============================================================

# First, look at the SSErr for each model.
#
# SSErr = sum of squared errors between the empirical
# semivariogram and the fitted theoretical semivariogram.
#
# A smaller SSErr generally indicates that the theoretical
# model is closer to the empirical semivariogram.
#
# HOWEVER:
# SSErr should not be used on its own to select the final
# model.
#
# Before choosing a model, check:
#
#   - Does the model fitting converge?
#   - Were warnings produced?
#   - Are the estimated parameters sensible?
#   - Does the fitted curve visually represent the empirical
#     semivariogram?
#   - Does the model make sense for the spatial process?
#
# A model with a slightly larger SSErr may be preferable to
# one with a smaller SSErr if the smaller-SSErr model has
# fitting or convergence problems.


# Extract SSErr from each fitted model

SSErr_sph_inc <- attr(fit_sph_inc, "SSErr")
SSErr_exp_inc <- attr(fit_exp_inc, "SSErr")
SSErr_gau_inc <- attr(fit_gau_inc, "SSErr")
SSErr_lin_inc <- attr(fit_lin_inc, "SSErr")


# Display the SSErr values

SSErr_sph_inc
SSErr_exp_inc
SSErr_gau_inc
SSErr_lin_inc


# ============================================================
# Create a simple comparison table
# ============================================================

model_comparison_inc <- data.frame(
  Model = c(
    "Spherical",
    "Exponential",
    "Gaussian",
    "Linear"
  ),
  SSErr = c(
    SSErr_sph_inc,
    SSErr_exp_inc,
    SSErr_gau_inc,
    SSErr_lin_inc
  )
)

model_comparison_inc


# Sort models from smallest to largest SSErr

model_comparison_inc[order(model_comparison_inc$SSErr), ]


# ============================================================
# Step 3: Check for model-fitting problems
# ============================================================

# fit.variogram() stores information about whether the
# optimisation had problems.
#
# One important value is the "singular" attribute.
#
# A singular fit can indicate that the model parameters could
# not be estimated reliably because the optimisation could not
# distinguish between different parameter combinations.
#
# For example, the empirical semivariogram may not contain
# enough information to estimate both the nugget and the
# spatially structured component independently.


attr(fit_sph_inc, "singular")
attr(fit_exp_inc, "singular")
attr(fit_gau_inc, "singular")
attr(fit_lin_inc, "singular")


# ============================================================
# Step 4: Check the fitted parameter values
# ============================================================

# Inspecting the fitted parameters is another important
# diagnostic step.
#
# The output gives:
#
#   model   = theoretical model
#   psill   = estimated partial sill
#   range   = estimated range
#   nugget  = estimated nugget
#
# These estimates should be considered in the context of the
# empirical semivariogram rather than simply accepting them
# because R produced numerical values.


fit_sph_inc
fit_exp_inc
fit_gau_inc
fit_lin_inc


# ============================================================
# Step 5: Plot the fitted models
# ============================================================

# Visual inspection is an important final check.
#
# The fitted theoretical curve should follow the general
# pattern of the empirical semivariogram.
#
# A model with a low SSErr should still be visually inspected.
# For example, a model may achieve a relatively low overall
# SSErr while fitting some important parts of the empirical
# semivariogram poorly.
#
# Plot each fitted model separately.

plot(
  v_emp_incidence,
  fit_sph_inc,
  main = "Spherical model",
  xlab = "Distance",
  ylab = "Semivariance"
)

plot(
  v_emp_incidence,
  fit_exp_inc,
  main = "Exponential model",
  xlab = "Distance",
  ylab = "Semivariance"
)

plot(
  v_emp_incidence,
  fit_gau_inc,
  main = "Gaussian model",
  xlab = "Distance",
  ylab = "Semivariance"
)

plot(
  v_emp_incidence,
  fit_lin_inc,
  main = "Linear model",
  xlab = "Distance",
  ylab = "Semivariance"
)


# ============================================================
# Step 6: Decide which model to use
# ============================================================

# The final model should be selected by considering several
# pieces of evidence together.
#
# 1. SSErr
#    A lower SSErr indicates a closer numerical fit to the
#    empirical semivariogram.
#
# 2. Convergence / singularity
#    A model with fitting or convergence problems should be
#    treated cautiously, even if its SSErr is low.
#
# 3. Parameter estimates
#    Check whether the estimated nugget, sill and range are
#    sensible and interpretable.
#
# 4. Visual fit
#    Examine whether the fitted curve follows the empirical
#    semivariogram, particularly the overall trend and the
#    part of the curve that is most important for interpreting
#    spatial dependence.
#
# 5. Spatial interpretation
#    Consider whether the shape of the model makes sense for
#    the spatial pattern represented by the data.
#
# Therefore, do NOT simply choose:
#
#     "The model with the smallest SSErr."
#
# Instead, use SSErr as one part of the model-selection
# process and confirm that the selected model fitted properly
# and provides a sensible representation of the observed
# spatial dependence.








# ========================================================================
# Supplementary information: the different shapes in the variogram model
# ========================================================================

vgm()
show.vgms(par.strip.text = list(cex = 0.75))



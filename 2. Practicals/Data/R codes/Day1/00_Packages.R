# 1. Standard CRAN Packages
cran_pkgs <- c(
  # Foundations, Data Wrangling and visualization
  "tidyverse", "ggpubr", "ggplot2", "tidyr","lubridate",
  
  # Spatial packages
  "terra", "tidyterra", "sf", "raster"
  
  # Network analysis
  "igraph", "sna", "outbreaks","epicontacts", 
  
  # Species Distribution Models
  "rgbif", "biomod2",
  
  # latent variable analysis
  "lavaan", "lavaanPlot", "Performance"
 
)

# Install missing CRAN packages
missing_cran <- cran_pkgs[!(cran_pkgs %in% installed.packages()[, "Package"])]
if (length(missing_cran) > 0) {
  message("Installing missing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran)
}


# 2.  Verification Check
message("\n--- Installation Verification ---")
all_pkgs <- c(cran_pkgs)
installed <- all_pkgs %in% installed.packages()[, "Package"]

if (all(installed)) {
  message("✅ All workshop packages are successfully installed!")
} else {
  warning("⚠️ The following packages failed to install: ", 
          paste(all_pkgs[!installed], collapse = ", "))
}

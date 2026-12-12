# =============================================================================
# Build the dataset shipped with this repository: data/jja_europe_subset.RData
#
# The original data (ERA5, Europe, 1418 sites on a regular 1-degree grid,
# June-July-August 1960-2024) are two monthly rasters that are not included in
# the repository:
#   monthly_max_raster.tif   monthly maximum of 2 m temperature (K)
#   monthly_mean_raster.tif  monthly mean of volumetric soil water, layer 1
#
# The shipped dataset is a deterministic spatial subsample of them:
#   * every site of the regular 2-degree sub-grid (every second grid cell in
#     longitude and in latitude), i.e. 362 of the 1418 sites;
#   * the full seasonal series (65 JJA seasons) of both attributes, unchanged:
#     JJA maximum of temperature (degrees Celsius) and JJA mean of soil moisture.
#
# Thinning the grid, instead of simulating data or sampling sites at random,
# keeps the observed values, hence the real marginal distributions, the real
# dependence between temperature and soil moisture at each site and the real
# spatial dependence between sites, with an even coverage of the whole domain.
#
# Usage, from the repository root (requires the package terra):
#   Rscript data-raw/make_subset.R path/to/monthly_max_raster.tif path/to/monthly_mean_raster.tif
# =============================================================================

source("R/utils.R")

args <- commandArgs(trailingOnly = TRUE)
temp_file <- if (length(args) >= 1) args[1] else "data-raw/monthly_max_raster.tif"
soil_file <- if (length(args) >= 2) args[2] else "data-raw/monthly_mean_raster.tif"

tmp  <- read_temperature(temp_file)
soil <- read_soil(soil_file)
stopifnot(identical(tmp$Coord, soil$Coord))
Coord_full <- tmp$Coord

stride <- 2
keep <- round(Coord_full$Longitude - min(Coord_full$Longitude)) %% stride == 0 &
        round(Coord_full$Latitude  - min(Coord_full$Latitude))  %% stride == 0

site_index <- which(keep)                  # positions of the sites in the full data
Coord <- Coord_full[site_index, ]
rownames(Coord) <- NULL

subset_seas <- function(seas) {
  out <- seas[, c(1, site_index + 1)]
  colnames(out) <- c("Year", paste0("s", seq_along(site_index)))
  out
}
temperature <- subset_seas(tmp$seas)       # JJA maxima, degrees Celsius
soil        <- subset_seas(soil$seas)      # JJA means, m3/m3

dir.create("data", showWarnings = FALSE)
save(temperature, soil, Coord, site_index, file = "data/jja_europe_subset.RData")

cat("Saved data/jja_europe_subset.RData:", length(site_index), "sites x",
    nrow(temperature), "years\n")

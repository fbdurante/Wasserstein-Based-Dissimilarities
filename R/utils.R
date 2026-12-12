# =============================================================================
# Helpers shared by the analysis scripts in analysis/
# (data preparation, prototype clustering, maps and plots)
#
# Benevento, Castrovilli, Durante, Gallo, Salvadori (2026)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(sf)
  library(viridis)
})


# -----------------------------------------------------------------------------
# Data
# -----------------------------------------------------------------------------

# Read a monthly raster (June, July, August of 1960-2024; layers named
# "XYYYY.MM") and compute one seasonal summary per year and grid cell.
# Only cells with data in every layer (land) are kept.
#
# Returns a list with
#   seas  : data.frame, one row per year; column 1 = Year, columns s1..sL = sites
#   Coord : data.frame with Longitude and Latitude of the L sites
read_seasonal <- function(file, FUN, offset = 0) {
  r  <- terra::rast(file)
  df <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)

  Coord <- data.frame(Longitude = df$x, Latitude = df$y)
  X     <- as.matrix(df[, -(1:2)]) + offset          # sites x months
  year  <- substr(colnames(X), 2, 5)

  S <- apply(X, 1, function(x) tapply(x, year, FUN))  # years x sites
  seas <- data.frame(Year = rownames(S), S, row.names = NULL)
  colnames(seas) <- c("Year", paste0("s", seq_len(ncol(S))))

  list(seas = seas, Coord = Coord)
}

# Data shipped with the repository: a 2-degree spatial subsample of the
# original data (362 sites, 65 JJA seasons; see data/README.md and
# data-raw/make_subset.R).
data_file <- "data/jja_europe_subset.RData"

load_subset <- function(file = data_file) {
  env <- new.env()
  load(file, envir = env)
  env
}

# JJA maxima of temperature (in degrees Celsius).
# By default from the shipped dataset; give `file` (the original monthly
# raster) to compute them from the full data.
read_temperature <- function(file = NULL) {
  if (is.null(file)) {
    d <- load_subset()
    return(list(seas = d$temperature, Coord = d$Coord))
  }
  read_seasonal(file, FUN = max, offset = -273.15)
}

# JJA means of volumetric soil water (layer 1, 0-7 cm); same conventions.
read_soil <- function(file = NULL) {
  if (is.null(file)) {
    d <- load_subset()
    return(list(seas = d$soil, Coord = d$Coord))
  }
  read_seasonal(file, FUN = mean)
}

# Remove the local (temporal) mean of every series and, if scale = TRUE,
# divide by its standard deviation.
standardize <- function(seas, scale = FALSE) {
  seas[, -1] <- scale(seas[, -1], center = TRUE, scale = scale)
  seas
}


# -----------------------------------------------------------------------------
# Dissimilarity matrices: load the stored one or compute and store it
# -----------------------------------------------------------------------------
# `compute` is a function with no arguments returning the matrix.
get_delta <- function(name, compute, recompute = FALSE, dir = "results") {
  file <- file.path(dir, paste0(name, ".RData"))
  if (!recompute && file.exists(file)) {
    env <- new.env()
    load(file, envir = env)
    return(get(name, envir = env))
  }
  message("Computing ", name, " (this can take a long time) ...")
  assign(name, compute())
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  save(list = name, file = file)
  get(name)
}


# -----------------------------------------------------------------------------
# Hierarchical clustering with prototypes (minimax linkage, Bien & Tibshirani
# 2011), cut at the `q` quantile of the merge heights.
# -----------------------------------------------------------------------------
cluster_protoclust <- function(Delta, q = 0.99) {
  pc  <- protoclust::protoclust(as.dist(Delta))
  h   <- unname(quantile(pc$height, q))
  cut <- protoclust::protocut(pc, h = h)
  list(tree = pc, h = h, cl = cut$cl, protos = cut$protos,
       K = length(unique(cut$cl)))
}


# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------
europe_map <- function() {
  rnaturalearth::ne_countries(scale = 50, continent = "Europe",
                              returnclass = "sf")
}

# Map of the partition: every point of a fine grid takes the cluster of the
# nearest site; the sea is masked and prototypes are shown in red.
plot_cluster_map <- function(cl, protos, Coord, grid_res = 0.05,
                             title = paste("Clustering with K =",
                                           length(unique(cl)))) {
  europe <- europe_map()

  xlim <- c(min(Coord$Longitude) - 0.5, max(Coord$Longitude) + 1)
  ylim <- c(min(Coord$Latitude)  - 0.5, max(Coord$Latitude)  + 1)

  grid <- expand.grid(x = seq(xlim[1] + grid_res / 2, xlim[2], by = grid_res),
                      y = seq(ylim[1] + grid_res / 2, ylim[2], by = grid_res))

  bbox_polygon <- st_as_sfc(st_bbox(
    c(xmin = xlim[1], xmax = xlim[2], ymin = 0, ymax = ylim[2]),
    crs = st_crs(europe)))
  sea <- st_difference(bbox_polygon, st_union(europe))

  nn <- FNN::get.knnx(data  = Coord[, c("Longitude", "Latitude")],
                      query = grid[, c("x", "y")], k = 1)
  grid$Cluster <- factor(cl[nn$nn.index[, 1]])

  df_proto <- data.frame(Longitude = Coord$Longitude[protos],
                         Latitude  = Coord$Latitude[protos])

  ggplot() +
    geom_tile(data = grid, aes(x = x, y = y, fill = Cluster),
              width = grid_res, height = grid_res) +
    geom_sf(data = sea, fill = "white", color = NA) +
    geom_sf(data = europe, fill = NA, color = "black", linewidth = 0.3) +
    geom_point(data = df_proto, aes(x = Longitude, y = Latitude),
               shape = 21, fill = "red", color = "black",
               size = 3, stroke = 0.8) +
    scale_fill_viridis_d(option = "plasma") +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_minimal() +
    labs(title = title, x = "Longitude", y = "Latitude", fill = "Cluster")
}

# One panel per cluster: members in blue, other sites in grey, prototype in red.
plot_cluster_panels <- function(cl, protos, Coord,
                                title = "Cluster distribution and prototypes") {
  df_points <- data.frame(Coord, Cluster = factor(cl), ID = seq_along(cl))

  df_plot <- lapply(protos, function(pid) {
    k <- df_points$Cluster[pid]
    df_points %>%
      mutate(FocusCluster = (Cluster == k),
             IsProto      = (ID == pid),
             Panel        = paste("Cluster", k))
  }) %>% bind_rows()

  df_plot$Panel <- factor(df_plot$Panel,
                          levels = paste("Cluster", sort(unique(cl))))

  ggplot(df_plot, aes(Longitude, Latitude)) +
    geom_point(data = subset(df_plot, !FocusCluster), color = "grey80", size = 0.8) +
    geom_point(data = subset(df_plot,  FocusCluster), color = "steelblue", size = 1.2) +
    geom_point(data = subset(df_plot,  IsProto), color = "red", size = 3) +
    facet_wrap(~ Panel) +
    theme_minimal() +
    labs(title = title, x = "Longitude", y = "Latitude")
}

# Time series of all sites in each cluster (grey) with the prototype (red).
plot_cluster_series <- function(seas, cl, protos, ylab, title) {
  snames <- colnames(seas)[-1]

  df_ts <- data.frame(time = seq_len(nrow(seas)), seas[, snames]) |>
    pivot_longer(-time, names_to = "site", values_to = "value")
  df_ts$site_id  <- match(df_ts$site, snames)
  df_ts$Cluster  <- factor(cl[df_ts$site_id])
  df_ts$is_proto <- df_ts$site_id %in% protos

  ggplot() +
    geom_line(data = filter(df_ts, !is_proto),
              aes(time, value, group = site), color = "grey70", alpha = 0.4) +
    geom_line(data = filter(df_ts, is_proto),
              aes(time, value, group = site), color = "red", linewidth = 0.7) +
    facet_wrap(~ Cluster,
               labeller = labeller(Cluster = function(x) paste("Cluster", x))) +
    coord_cartesian(ylim = range(df_ts$value, na.rm = TRUE)) +
    theme_minimal() +
    labs(title = title, subtitle = "Grey = sites | Red = prototype",
         x = "Time", y = ylab)
}

# Show a ggplot and save it to figures/ as PDF
save_fig <- function(plot, file, width = 7, height = 7, dir = "figures") {
  print(plot)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(dir, file), plot, width = width, height = height)
  invisible(plot)
}

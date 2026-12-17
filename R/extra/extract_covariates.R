# Packages
library(sf)
library(stars)
library(here)
library(ggplot2)
library(magick)
library(dplyr)
library(units)
library(tidyr)

# Ad-hoc functions
trim_from_path <- function(path) {
  path |> 
    image_read() |> 
    image_trim(fuzz = 0.01) |> 
    image_write(path = path)
}
ggsave_and_trim <- function(
    plot, 
    name, 
    basedir = here("outputs", "paper_figures", "extra"), 
    ...
) {
  path <- paste0(file.path(basedir, name), ".png")
  ggsave(
    filename = path, 
    plot = plot, 
    ...
  )
  trim_from_path(path)
}

# Altitude form eudem.tif
d1_meta <- readRDS("data/D1_trimmed/D1_metadata.rds")
stations <- st_geometry(d1_meta$df_centraline)
altitude_nord <- read_stars(here("data", "eudem_cut_nord.tif"))
stations2 <- st_transform(stations, st_crs(altitude_nord))
stations2 <- st_extract(altitude_nord, at = stations2)

nord_boundaries <- st_read(here("data", "nord_italia.gpkg")) |> 
  st_transform(crs = st_crs(altitude_nord))

# Altitude and pop dens from smoothed altitude
X <- read.csv("data/D1_trimmed/X.csv")
stations2$alt_smooth_m <- 300 * (10 ^ X$V2 - 1) - 10

joint_altitude <- stations2 |> 
  pivot_longer(cols = -geometry) |> 
  mutate(type = if_else(grepl("smooth", name), "Smoothed", "Raw")) |> 
  ggplot() + 
    geom_sf(aes(col = value), size = 2.5) + 
    geom_sf(data = nord_boundaries |> st_union() |> st_boundary()) + 
    theme_light() + 
    facet_wrap(vars(type)) + 
    scale_color_viridis_c() + 
    theme(
      legend.position = "right", 
      legend.title = element_text(size = 17, vjust = 0.8), 
      legend.text = element_text(size = 14), 
      axis.text = element_text(size = 13), 
      legend.key.height = unit(2.5, "lines"), 
      strip.text = element_text(size = 15, colour = "black", face = "bold")
    ) + 
  labs(
    col = "Altitude (m):"
  )

ggsave_and_trim(
  joint_altitude, 
  "joint_altitude", 
  width = 13, 
  height = 6
)

# Pop dens from raw ISTAT data
popolazione_nord_path <- here("data", c(
  "R01_21.zip", 
  "R02_21.zip",
  "R03_21.zip",
  "R04_21.zip",
  "R05_21.zip",
  "R06_21.zip",
  "R07_21.zip",
  "R08_21.zip"
  )
)
popdens_data <- do.call(rbind, lapply(
  popolazione_nord_path,
  \(x) {
    st_read(paste0("/vsizip/", x, "/SHP/")) |>
      group_by(PRO_COM) |>
      summarise(POP21 = sum(POP21))
  }
))

popdens_data <- mutate(
  popdens_data,
  area = st_area(popdens_data) |> set_units(km2) |> drop_units(),
  densPOP21 = POP21 / area
)

idx_comuni <- st_intersects(stations, popdens_data) |> unlist() |> unique()
popdens_data <- popdens_data[idx_comuni, ]

# Altitude and pop dens from smoothed altitude
stations2$densPOP21 <- (100 * X$V1) ^ 2

stations3 <- select(stations2, densPOP21)

popdens_data <- rbind(popdens_data |> select(densPOP21), stations3 |> st_transform(32632))

popdens_data <- popdens_data |> 
  mutate(
    type = if_else(st_geometry_type(popdens_data) == "POINT", "Smoothed", "Raw"), 
    size = if_else(type == "Smoothed", 2.5, NA_real_)
  )

joint_popdens <- ggplot(popdens_data) + 
  geom_sf(aes(fill = densPOP21, col = densPOP21, size = size)) + 
  geom_sf(data = nord_boundaries |> st_union() |> st_boundary()) + 
  theme_light() + 
  scale_fill_viridis_c(transform = "sqrt", breaks = c(1000, 3000, 6000)) + 
  scale_colour_viridis_c(transform = "sqrt", breaks = c(1000, 3000, 6000)) + 
  facet_wrap(vars(type)) + 
  scale_size_identity() + 
  theme(
    legend.position = "right", 
    legend.title = element_text(size = 17, vjust = 0.8), 
    legend.text = element_text(size = 14), 
    axis.text = element_text(size = 13), 
    legend.key.height = unit(2.5, "lines"), 
    strip.text = element_text(size = 15, colour = "black", face = "bold")
  ) + 
  labs(
    fill = "Pop. Dens. \n(1/km2)", 
    col = "Pop. Dens. \n(1/km2)"
  )

ggsave_and_trim(
  joint_popdens, 
  "joint_popdens", 
  width = 13, 
  height = 6
)


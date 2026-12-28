# 3D Volume Overlap Between Species and Fisheries

On a map, a species’ range and a fishery can cover the same place even
though the gear never reaches the depths the species uses. This article
measures how much water they share, for three sharks and three made-up
fishing gears in the waters of Bangladesh. The share of a species’ range
that a gear overlaps can be much smaller in 3D than on the map, and
sometimes larger.

We generated the fishery polygons and depth ranges for this article,
because the real fishing grounds are still unpublished. We will update
the article with the real polygons at a later date, subject to the
publication of the manuscript on the fishing grounds by Haque et al.

## Overview

1.  **Load the inputs**: the study area, seafloor, species ranges and
    depth limits, and create the made-up gears
2.  **Build** a 3D range (a `SpatEnvelope`) for each species and gear
    with
    [`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md),
    cut off at the seafloor
3.  **Intersect** each species-gear pair with
    [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
    **summarise** the overlap with
    [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
    and compare it with the overlap on the map
4.  **Map** the number of gears overlapping each species, the number of
    species overlapping each gear, and individual pairs with a depth
    profile

## Get the data

The input files are too large to come with the package, and IUCN doesn’t
allow its range polygons to be shared again, so the code isn’t run when
this page is built. The output and figures shown are from a run on 28
December 2026.

| Input | Where to get it |
|----|----|
| Species ranges | Range polygons for the class Chondrichthyes (sharks, rays and chimaeras), requested as a GeoPackage with the advanced search on the [IUCN Red List website](https://www.iucnredlist.org/search) (free account) |
| Depth limits | IUCN Red List API, with a free [API key](https://api.iucnredlist.org/) (optional) |
| Seafloor depth | The global GEBCO 2025 sub-ice grid, in netCDF format, from [GEBCO](https://www.gebco.net/data-products/gridded-bathymetry-data) |
| Study area | World EEZ v12, as a shapefile, from [Marine Regions](https://www.marineregions.org/downloads.php) |

A newer release of any of these can give different numbers. [Data
sources](#data-sources) describes the files used here.

Without an API key, you can enter the depth limits by hand (Step 1b). If
you have a key, save it in your `.Renviron` file as `IUCN_REDLIST_KEY`,
then restart R.

``` r

library(ocean3d)
library(ggplot2)
library(tidyterra)

# Change these three paths to where you saved the files.
iucn_file <- "data/iucn_redlist/spatial_data.gpkg"
gebco_file <- "data/GEBCO_2025_sub_ice.nc"
eez_shp <- "data/World_EEZ_v12_20231025/eez_v12.shp"

# The figures are saved in this folder.
dir.create("figures", showWarnings = FALSE)

# Some range polygons aren't valid on a sphere, so sf uses flat geometry here.
sf::sf_use_s2(FALSE)
```

## Step 1: Load the inputs

### 1a: Study area and seafloor

The study area is the exclusive economic zone (EEZ) of Bangladesh. The
study grid covers it with 2 km cells in an equal-area projection.

``` r

eez <- sf::st_read(
  eez_shp,
  query = "SELECT GEONAME FROM eez_v12 WHERE TERRITORY1 = 'Bangladesh'",
  quiet = TRUE
)
sea_crs <- "+proj=laea +lat_0=20 +lon_0=90 +datum=WGS84 +units=m"
study_area <- sf::st_geometry(sf::st_transform(eez, sea_crs))

study_grid <- terra::rast(terra::ext(terra::vect(study_area)),
                          resolution = 2000, crs = sea_crs)

# Crop the global grid before projecting it. The extra 0.1 degrees keep the
# edges of the study grid covered.
bathy <- load_gebco_bathymetry(gebco_file) |>
  terra::crop(terra::ext(terra::vect(eez)) + 0.1) |>
  terra::project(study_grid)

# GEBCO elevations are negative below sea level. Depths are positive.
seafloor <- terra::clamp(-bathy, lower = 0)
```

### 1b: Species ranges and depth limits

The three species use different depths:

- **Spadenose Shark** (*Scoliodon laticaudus*), a coastal shark
- **Whale Shark** (*Rhincodon typus*), a wide-ranging shark
- **Pygmy Ribbontail Catshark** (*Eridacnis radcliffei*), a small shark
  of the outer shelf and slope

``` r

species_names <- c(
  "Scoliodon laticaudus", # Spadenose Shark
  "Rhincodon typus",      # Whale Shark
  "Eridacnis radcliffei"  # Pygmy Ribbontail Catshark
)

# Read only these species, where they are extant (presence 1), native or
# reintroduced (origin 1 and 2), and resident or seasonal (seasonal 1 to 3).
# The layer is called "exported" and its polygons are in "geom". Then clip them
# to the study area. st_set_agr() stops a warning from st_intersection().
ranges <- sf::st_read(
  iucn_file,
  query = paste0(
    "SELECT sci_name AS name, geom FROM exported WHERE sci_name IN (",
    paste0("'", species_names, "'", collapse = ", "),
    ") AND presence = 1 AND origin IN (1, 2) AND seasonal IN (1, 2, 3)"
  ),
  wkt_filter = sf::st_as_text(sf::st_as_sfc(sf::st_bbox(eez))),
  quiet = TRUE
) |>
  sf::st_make_valid() |>
  sf::st_crop(sf::st_bbox(eez)) |>
  sf::st_transform(sea_crs) |>
  # Join the polygons of each species into one row. The file has two rows
  # for Eridacnis radcliffei, and Step 3 needs one area per species.
  dplyr::group_by(name) |>
  dplyr::summarise() |>
  sf::st_set_agr("constant") |>
  sf::st_intersection(study_area)

# The depth limits from the species' Red List assessments
assessments <- fetch_species_assessments(
  api_key = Sys.getenv("IUCN_REDLIST_KEY"),
  species_names = species_names
)
depth_limits <- data.frame(
  name = assessments$scientific_name,
  depth_min = assessments$upper_depth_limit,
  depth_max = assessments$lower_depth_limit
)

# Add the depth limits to the polygons, matched by species name
species <- merge(ranges, depth_limits, by = "name") |>
  sf::st_set_agr("constant")
sf::st_drop_geometry(species)
```

    #>                   name depth_min depth_max
    #> 1 Eridacnis radcliffei        71       766
    #> 2      Rhincodon typus         0      1928
    #> 3 Scoliodon laticaudus        10        75

`species` has one row per species. To follow along without an API key,
leave out `assessments` and enter the depth limits by hand:

``` r

depth_limits <- data.frame(
  name = c("Scoliodon laticaudus", "Rhincodon typus", "Eridacnis radcliffei"),
  depth_min = c(10, 0, 71),
  depth_max = c(75, 1928, 766)
)
```

If an assessment has no depth limits,
[`fill_missing_depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/fill_missing_depths.md)
fills them with the mean of the other species of the same genus in the
table. Fetch the assessments of those species too: with no depth limits
from the genus, the filled value is `NaN`.

### 1c: Example fisheries

Here are some example fisheries. We’ve invented their shapes and depth
ranges to demonstrate this workflow.

``` r

# Coordinates are in metres from the centre of the projection.
# Gear A is an ellipse, drawn as points around its edge that end at the start.
angle <- seq(0, 2 * pi, length.out = 100)
angle[100] <- 0
ellipse_edge <- cbind(35000 + 85000 * cos(angle), 20000 + 150000 * sin(angle))
gear_a_shape <- sf::st_sfc(sf::st_polygon(list(ellipse_edge)), crs = sea_crs)

# Gears B and C are rectangles
gear_b_shape <- sf::st_as_sfc(sf::st_bbox(
  c(xmin = -20000, xmax = 130000, ymin = 95000, ymax = 145000), crs = sea_crs
))
gear_c_shape <- sf::st_as_sfc(sf::st_bbox(
  c(xmin = -60000, xmax = 120000, ymin = 5000, ymax = 70000), crs = sea_crs
))

# Clip the shapes to the study area and put them in one table
gear_shapes <- c(gear_a_shape, gear_b_shape, gear_c_shape) |>
  sf::st_intersection(study_area)
gears <- sf::st_sf(
  name = c("Gear A", "Gear B", "Gear C"),
  depth_min = c(0, 0, 90),
  depth_max = c(30, 65, 600),
  geometry = gear_shapes
) |>
  sf::st_set_agr("constant")
sf::st_drop_geometry(gears)
```

    #>     name depth_min depth_max
    #> 1 Gear A         0        30
    #> 2 Gear B         0        65
    #> 3 Gear C        90       600

Figure 1 maps the inputs. The colours and `map_layers` set here are used
again for the maps in Step 4.

``` r

land <- terra::ifel(bathy >= 0, 1, NA) |>
  terra::as.polygons() |>
  sf::st_as_sf()
contours <- terra::as.contour(terra::mask(seafloor, terra::vect(study_area)),
                              levels = c(50, 200, 1000)) |>
  sf::st_as_sf()

col_species <- "#257de0"
col_gear <- "#f47230"
col_shared <- "#00b894"

# Land, the outline of the study area and a caption, added to each map
map_layers <- list(
  geom_sf(data = land, fill = "grey85", colour = NA),
  geom_sf(data = study_area, fill = NA, colour = "grey40", linewidth = 0.2),
  coord_sf(ylim = c(-240, 320) * 1000, expand = FALSE),
  labs(caption = "The gears are made up. These maps are not findings."),
  theme_void(),
  theme(
    strip.text = element_text(size = 10, margin = margin(4, 0, 4, 0)),
    panel.spacing = unit(10, "pt"),
    panel.border = element_rect(colour = "grey70", fill = NA),
    legend.position = "bottom",
    plot.margin = margin(4, 4, 4, 4)
  )
)

fig1 <- ggplot() +
  geom_sf(data = species, aes(fill = "Species range (IUCN)"),
          colour = NA, alpha = 0.7) +
  geom_sf(data = gears, aes(fill = "Made-up gear footprint"),
          colour = NA, alpha = 0.7) +
  geom_sf(data = contours, colour = "grey30", linewidth = 0.2) +
  facet_wrap(~factor(name, levels = c(species_names, gears$name))) +
  scale_fill_manual(values = c("Species range (IUCN)" = col_species,
                               "Made-up gear footprint" = col_gear),
                    breaks = c("Species range (IUCN)",
                               "Made-up gear footprint"),
                    name = NULL) +
  map_layers

ggsave("figures/inputs.png", fig1, width = 7, height = 8, dpi = 170,
       bg = "white")
fig1
```

![Six maps of the waters of Bangladesh: three shark ranges and three
made-up gear footprints](bangladesh-overlap/inputs.png)

**Figure 1.** The IUCN ranges of three sharks within the EEZ of
Bangladesh (blue), and the footprints of three made-up gears (orange).
Land is grey. The lines are the 50, 200 and 1000 m depth contours. Range
polygons: IUCN SSC Shark Specialist Group, The IUCN Red List of
Threatened Species, version 2026-2, <https://www.iucnredlist.org> (see
[Data sources](#data-sources)).

## Step 2: Build the 3D ranges

[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
turns a polygon and its depth limits into a `SpatEnvelope`: a raster
with the shallowest and deepest depth in each cell. We start with the
Spadenose Shark:

``` r

spadenose <- species[species$name == "Scoliodon laticaudus", ]

spadenose_env <- vect_to_envelope(
  polygon = spadenose,
  template = study_grid,
  depth_min = spadenose$depth_min,
  depth_max = list(spadenose$depth_max, seafloor)
)
```

- `polygon` is the species’ range on the map.
- `template` is the grid to put the range on.
- `depth_min` is the shallowest depth of the species.
- `depth_max` is a list of two limits: the deepest depth of the species,
  and the seafloor. The shallower one is used in each cell, so the range
  stops at the seafloor. Cells where the seafloor is shallower than
  `depth_min` are dropped.

The other two species and the three gears work the same way:

``` r

whale_shark <- species[species$name == "Rhincodon typus", ]
whale_shark_env <- vect_to_envelope(
  polygon = whale_shark,
  template = study_grid,
  depth_min = whale_shark$depth_min,
  depth_max = list(whale_shark$depth_max, seafloor)
)

catshark <- species[species$name == "Eridacnis radcliffei", ]
catshark_env <- vect_to_envelope(
  polygon = catshark,
  template = study_grid,
  depth_min = catshark$depth_min,
  depth_max = list(catshark$depth_max, seafloor)
)

gear_a <- gears[gears$name == "Gear A", ]
gear_a_env <- vect_to_envelope(
  polygon = gear_a,
  template = study_grid,
  depth_min = gear_a$depth_min,
  depth_max = list(gear_a$depth_max, seafloor)
)

gear_b <- gears[gears$name == "Gear B", ]
gear_b_env <- vect_to_envelope(
  polygon = gear_b,
  template = study_grid,
  depth_min = gear_b$depth_min,
  depth_max = list(gear_b$depth_max, seafloor)
)

gear_c <- gears[gears$name == "Gear C", ]
gear_c_env <- vect_to_envelope(
  polygon = gear_c,
  template = study_grid,
  depth_min = gear_c$depth_min,
  depth_max = list(gear_c$depth_max, seafloor)
)
```

The IUCN depth limits of the Pygmy Ribbontail Catshark start at 71 m, so
the part of its polygon where the seafloor is shallower than that is
dropped:

``` r

# Areas in km²
polygon_area <- as.numeric(sf::st_area(catshark)) / 1e6
envelope_area <- terra::expanse(catshark_env[["depth_min"]], unit = "km")$area

round(c(polygon = polygon_area, envelope = envelope_area))
```

    #>  polygon envelope
    #>    36891    24187

## Step 3: Intersect and summarise the overlap

We compare two shares of a species’ range in the study area:

- **2D share**: how much of its area on the map the gear covers,
  ignoring depth
- **3D share**: how much of its volume the gear overlaps

### 3a: One pair

We start with the Whale Shark and the made-up Gear A. The 2D share comes
from the two polygons:

``` r

shared_polygon <- sf::st_intersection(whale_shark, gear_a)

shared_area <- as.numeric(sf::st_area(shared_polygon))
species_area <- as.numeric(sf::st_area(whale_shark))

round(100 * shared_area / species_area, 1)
```

    #> [1] 37.1

The 3D share comes from the two envelopes.
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
returns the depths that both use in each cell, and
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
measures them in km³:

``` r

shared_env <- intersect_3d(whale_shark_env, gear_a_env)

shared_volume <- volume(shared_env)
species_volume <- volume(whale_shark_env)

round(100 * shared_volume / species_volume, 1)
```

    #> [1] 1.6

### 3b: All pairs

Now we repeat this for every pair and save the shares in a table. The
lists let us look up an envelope by its name.

``` r

species_envs <- list(
  "Scoliodon laticaudus" = spadenose_env,
  "Rhincodon typus" = whale_shark_env,
  "Eridacnis radcliffei" = catshark_env
)
gear_envs <- list(
  "Gear A" = gear_a_env,
  "Gear B" = gear_b_env,
  "Gear C" = gear_c_env
)

# One row per pair, to fill in
overlap <- data.frame(
  species = rep(names(species_envs), each = length(gear_envs)),
  gear = rep(names(gear_envs), times = length(species_envs)),
  percent_2d = NA,
  percent_3d = NA
)

for (i in seq_len(nrow(overlap))) {
  species_name <- overlap$species[i]
  gear_name <- overlap$gear[i]

  # 2D share, from the polygons. sum() gives 0 if they don't overlap.
  species_polygon <- species[species$name == species_name, ]
  gear_polygon <- gears[gears$name == gear_name, ]
  shared_polygon <- sf::st_intersection(species_polygon, gear_polygon)
  shared_area <- sum(as.numeric(sf::st_area(shared_polygon)))
  species_area <- as.numeric(sf::st_area(species_polygon))
  overlap$percent_2d[i] <- round(100 * shared_area / species_area, 1)

  # 3D share, from the envelopes
  species_env <- species_envs[[species_name]]
  shared_env <- intersect_3d(species_env, gear_envs[[gear_name]])
  overlap$percent_3d[i] <- round(100 * volume(shared_env) / volume(species_env),
                                 1)
}
overlap
```

    #>                species   gear percent_2d percent_3d
    #> 1 Scoliodon laticaudus Gear A       25.1       22.0
    #> 2 Scoliodon laticaudus Gear B       19.6       29.4
    #> 3 Scoliodon laticaudus Gear C        1.7        0.0
    #> 4      Rhincodon typus Gear A       37.1        1.6
    #> 5      Rhincodon typus Gear B        6.9        0.5
    #> 6      Rhincodon typus Gear C       10.8        2.5
    #> 7 Eridacnis radcliffei Gear A       43.6        0.0
    #> 8 Eridacnis radcliffei Gear B        9.7        0.0
    #> 9 Eridacnis radcliffei Gear C       26.9       47.5

These percentages describe made-up gears, so they are not results for
these species.

The two shares can be close or very different:

- **Large on the map, small in 3D.** The made-up Gear A covers 37% of
  the Whale Shark’s area but overlaps 2% of its volume, because the gear
  works in the top 30 m and the species’ depth limit is 1928 m. If the
  gear were real, the deeper water would be a **depth refuge** from it.
- **On the map only.** The made-up Gear A covers 44% of the Pygmy
  Ribbontail Catshark’s area, but the species’ depth range starts at 71
  m, so they share no water.
- **Similar in both.** The made-up Gear A covers 25% of the Spadenose
  Shark’s area and overlaps 22% of its volume. This doesn’t mean the
  gear would reach most of the water in the cells they share: it would
  reach less than half. The shares are close because about half of the
  species’ area is shallower than its 10 m upper limit, so it adds area
  but no volume.

A difference between the shares is not always caused by the gear’s depth
range. It also depends on how deep the shared cells are compared with
the rest of the species’ range:

- **The 3D share can be the larger one.** The made-up Gear C covers 27%
  of the Pygmy Ribbontail Catshark’s area and overlaps 48% of its
  volume. It covers deep cells on the slope, which hold much of the
  water in the species’ range.
- **A small 3D share isn’t always a refuge.** The made-up Gear B covers
  7% of the Whale Shark’s area and overlaps less than 1% of its volume,
  although it would reach most of the water in the cells they share.
  Those cells are shallow, so they hold little of the water in the
  species’ range.

Depth profiles like those in Figure 5 show which case applies to a pair.

## Step 4: Map the overlap

### 4a: Number of gears overlapping each species

[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
returns `TRUE` in cells where two ranges share depth and `FALSE` where
they don’t. R counts `TRUE` as 1 and `FALSE` as 0, so adding up the
results for the three gears gives the number that overlap the species in
each cell.

``` r

spadenose_count <- intersects_3d(spadenose_env, gear_a_env) +
  intersects_3d(spadenose_env, gear_b_env) +
  intersects_3d(spadenose_env, gear_c_env)

whale_shark_count <- intersects_3d(whale_shark_env, gear_a_env) +
  intersects_3d(whale_shark_env, gear_b_env) +
  intersects_3d(whale_shark_env, gear_c_env)

catshark_count <- intersects_3d(catshark_env, gear_a_env) +
  intersects_3d(catshark_env, gear_b_env) +
  intersects_3d(catshark_env, gear_c_env)

# Keep only the cells where the species is present. volume(per_cell = TRUE)
# gives a raster that is NA in the other cells.
spadenose_count <- terra::mask(spadenose_count,
                               volume(spadenose_env, per_cell = TRUE))
whale_shark_count <- terra::mask(whale_shark_count,
                                 volume(whale_shark_env, per_cell = TRUE))
catshark_count <- terra::mask(catshark_count,
                              volume(catshark_env, per_cell = TRUE))

# One layer per species, with the counts as categories for the legend
gears_per_species <- c(spadenose_count, whale_shark_count, catshark_count)
names(gears_per_species) <- species_names
gears_per_species <- terra::as.factor(gears_per_species)

# One colour per count. Add colours if you have more than three gears.
count_colours <- c("0" = "#d9e8fb", "1" = "#8fbdf2", "2" = "#257de0",
                   "3" = "#0f3f7d")

fig2 <- ggplot() +
  geom_spatraster(data = gears_per_species, maxcell = Inf) +
  facet_wrap(~lyr) +
  scale_fill_manual(values = count_colours, name = "Number of made-up gears",
                    na.translate = FALSE) +
  map_layers
ggsave("figures/gears-per-species.png", fig2, width = 7, height = 4.4,
       dpi = 170, bg = "white")
fig2
```

![Three maps, one per shark, coloured by the number of made-up gears
sharing depth with it](bangladesh-overlap/gears-per-species.png)

**Figure 2.** Number of made-up gears sharing depth with each species.
Cells with 0 are in the species’ range, but either no gear is there or
the gear and the species are at different depths.

### 4b: Number of species overlapping each gear

Here we add up the three species for each gear.

``` r

gear_a_count <- intersects_3d(spadenose_env, gear_a_env) +
  intersects_3d(whale_shark_env, gear_a_env) +
  intersects_3d(catshark_env, gear_a_env)

gear_b_count <- intersects_3d(spadenose_env, gear_b_env) +
  intersects_3d(whale_shark_env, gear_b_env) +
  intersects_3d(catshark_env, gear_b_env)

gear_c_count <- intersects_3d(spadenose_env, gear_c_env) +
  intersects_3d(whale_shark_env, gear_c_env) +
  intersects_3d(catshark_env, gear_c_env)

# Keep only the cells where the gear is present
gear_a_count <- terra::mask(gear_a_count, volume(gear_a_env, per_cell = TRUE))
gear_b_count <- terra::mask(gear_b_count, volume(gear_b_env, per_cell = TRUE))
gear_c_count <- terra::mask(gear_c_count, volume(gear_c_env, per_cell = TRUE))

species_per_gear <- c(gear_a_count, gear_b_count, gear_c_count)
names(species_per_gear) <- c("Gear A", "Gear B", "Gear C")
species_per_gear <- terra::as.factor(species_per_gear)

fig3 <- ggplot() +
  geom_spatraster(data = species_per_gear, maxcell = Inf) +
  facet_wrap(~lyr) +
  scale_fill_manual(values = count_colours, name = "Number of species",
                    na.translate = FALSE) +
  map_layers
ggsave("figures/species-per-gear.png", fig3, width = 7, height = 4.4,
       dpi = 170, bg = "white")
fig3
```

![Three maps, one per made-up gear, coloured by the number of sharks
sharing depth with it](bangladesh-overlap/species-per-gear.png)

**Figure 3.** Number of the three species sharing depth with each
made-up gear.

### 4c: Individual pairs with a depth profile

These maps show where a species and a gear are present and where they
share depth, for three of the pairs. The dashed line marks the depth
profile in Figure 5.

``` r

categories <- c("Species only", "Made-up gear only", "Both, no shared depth",
                "Shared depth")
category_colours <- c(
  "Species only" = col_species,
  "Made-up gear only" = col_gear,
  "Both, no shared depth" = "#8e5bb5",
  "Shared depth" = col_shared
)

# A map of the four categories for one species and one gear
map_pair <- function(species_env, gear_env) {
  shared_env <- intersect_3d(species_env, gear_env)

  # TRUE in cells where each is present
  has_species <- !is.na(volume(species_env, per_cell = TRUE))
  has_gear <- !is.na(volume(gear_env, per_cell = TRUE))
  has_shared <- !is.na(volume(shared_env, per_cell = TRUE))

  # Number the cells in the order of `categories`. Later lines replace earlier
  # ones. Cells with neither stay NA.
  pair_map <- terra::ifel(has_species, 1, NA)
  pair_map[has_gear] <- 2
  pair_map[has_species & has_gear] <- 3
  pair_map[has_shared] <- 4
  levels(pair_map) <- data.frame(id = 1:4, category = categories)
  pair_map
}

pair_names <- c("Rhincodon typus\nand Gear A",
                "Eridacnis radcliffei\nand Gear A",
                "Eridacnis radcliffei\nand Gear C")

pair_maps <- c(map_pair(whale_shark_env, gear_a_env),
               map_pair(catshark_env, gear_a_env),
               map_pair(catshark_env, gear_c_env))
names(pair_maps) <- pair_names

# The profile runs north to south, 60 km east of the centre
profile_x <- 60000

fig4 <- ggplot() +
  geom_spatraster(data = pair_maps, maxcell = Inf) +
  facet_wrap(~lyr) +
  scale_fill_manual(values = category_colours, name = NULL,
                    na.translate = FALSE) +
  geom_vline(xintercept = profile_x, linetype = "dashed", linewidth = 0.4) +
  map_layers
ggsave("figures/pair-maps.png", fig4, width = 7, height = 4.6, dpi = 170,
       bg = "white")
fig4
```

![Three maps of a shark and a made-up gear, showing where they share
depth](bangladesh-overlap/pair-maps.png)

**Figure 4.** Where each species and made-up gear are present, and where
they share depth. *Eridacnis radcliffei* and Gear A overlap on the map
but share no depth. The dashed line marks the profiles in Figure 5.

Figure 5 shows the same three pairs from the side, along the dashed
line. At each point on the line, we read the shallowest and deepest
depth of the species, the gear and the water they share, and draw them
above the seafloor.

``` r

# Points along the dashed line, one per row of the study grid
profile_y <- terra::yFromRow(study_grid, seq_len(nrow(study_grid)))
profile_points <- cbind(profile_x, profile_y)
y_km <- profile_y / 1000

# The depth range of an envelope at each point, for one part of the plot
get_profile <- function(envelope, category, pair_name) {
  depths <- terra::extract(envelope, profile_points)
  data.frame(
    y_km = y_km,
    top = depths$depth_min,
    bottom = depths$depth_max,
    category = category,
    pair = pair_name
  )
}

# For each pair, the species first, then the gear, then the depth they share
profiles <- rbind(
  get_profile(whale_shark_env, "Species only", pair_names[1]),
  get_profile(gear_a_env, "Made-up gear only", pair_names[1]),
  get_profile(intersect_3d(whale_shark_env, gear_a_env), "Shared depth",
              pair_names[1]),
  get_profile(catshark_env, "Species only", pair_names[2]),
  get_profile(gear_a_env, "Made-up gear only", pair_names[2]),
  get_profile(intersect_3d(catshark_env, gear_a_env), "Shared depth",
              pair_names[2]),
  get_profile(catshark_env, "Species only", pair_names[3]),
  get_profile(gear_c_env, "Made-up gear only", pair_names[3]),
  get_profile(intersect_3d(catshark_env, gear_c_env), "Shared depth",
              pair_names[3])
)
profiles <- profiles[!is.na(profiles$top), ]
profiles$pair <- factor(profiles$pair, levels = pair_names)
profiles$category <- factor(profiles$category, levels = categories)

seafloor_line <- data.frame(y_km = y_km,
                            depth = terra::extract(seafloor,
                                                   profile_points)[, 1])

fig5 <- ggplot() +
  geom_ribbon(data = seafloor_line, fill = "grey85",
              aes(x = y_km, ymin = depth, ymax = 2500)) +
  geom_rect(data = profiles,
            aes(xmin = y_km - 1, xmax = y_km + 1, ymin = top, ymax = bottom,
                fill = category)) +
  facet_wrap(~pair) +
  scale_fill_manual(values = category_colours, name = NULL) +
  scale_x_reverse(expand = c(0, 0)) +
  scale_y_reverse(expand = c(0, 0)) +
  coord_cartesian(xlim = c(200, -60), ylim = c(600, 0)) +
  labs(x = "Distance north of 20°N (km), coast on the left", y = "Depth (m)",
       caption = "The gears are made up. These profiles are not findings.") +
  theme_minimal() +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        strip.text = element_text(size = 10),
        panel.spacing = unit(24, "pt"),
        plot.margin = margin(4, 14, 4, 4))
ggsave("figures/pair-profiles.png", fig5, width = 7, height = 5, dpi = 170,
       bg = "white")
fig5
```

![Three depth profiles of a shark and a made-up gear above the
seafloor](bangladesh-overlap/pair-profiles.png)

**Figure 5.** Depth profiles along the dashed line in Figure 4, for two
real species ranges and made-up gears. The seafloor is grey. The
profiles stop at 600 m, but the Whale Shark’s range goes down to 1928 m.

## Data sources

- **Range polygons:** IUCN SSC Shark Specialist Group, compiled in 2020
  (*Scoliodon laticaudus*), 2025 (*Rhincodon typus*) and 2018
  (*Eridacnis radcliffei*). The IUCN Red List of Threatened Species,
  version 2026-2. <https://www.iucnredlist.org>. Downloaded in December
  2026.
- **Depth limits:** the species’ assessments in the IUCN Red List of
  Threatened Species, version 2026-2, accessed on 28 December 2026:
  - Dulvy, N.K., Simpfendorfer, C., Akhilesh, K.V. et al. 2021.
    *Scoliodon laticaudus* (errata version published in 2022).
    <https://www.iucnredlist.org/species/169234201/210944208>
  - Pierce, S.J., Rohner, C.A., Perry, C.T. et al. 2025. *Rhincodon
    typus*.
    <https://dx.doi.org/10.2305/IUCN.UK.2025-2.RLTS.T19488A126673248.EN>
  - Pollom, R., Ebert, D.A. & Jabado, R.W. 2019. *Eridacnis radcliffei*.
    <https://dx.doi.org/10.2305/IUCN.UK.2019-3.RLTS.T161468A140358808.EN>
- **Seafloor depth:** GEBCO Compilation Group (2025). GEBCO 2025 Grid,
  sub-ice version.
  <https://doi.org/10.5285/37c52e96-24ea-67ce-e063-7086abc05f29>
- **Study area:** Flanders Marine Institute (2023). Maritime Boundaries
  Geodatabase: Maritime Boundaries and Exclusive Economic Zones (200NM),
  version 12. <https://doi.org/10.14284/632>
- **Fisheries:** made up for this article.

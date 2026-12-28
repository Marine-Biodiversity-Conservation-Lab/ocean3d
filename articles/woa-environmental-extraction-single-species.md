# Extracting 3D Temperature Data for a Single Species

This article summarises World Ocean Atlas (WOA) temperature across the
3D habitat of one shark, the Banded Wobbegong (*Orectolobus halei*): the
water inside its geographic range, between its upper and lower depth
limits and above the seafloor. WOA gives temperature on a grid, at fixed
depth levels. A grid cell counts as habitat if the range polygon touches
it, and a level counts wherever the slab of water it stands for reaches
into that depth range. So the habitat can extend a little past the edge
of the range, and a little below the lower limit or the seafloor.

New to ocean3d? Start with [Getting started with
ocean3d](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md).

## Overview

The water in this species’ 3D habitat averages 17.8 °C over the year,
and ranges from 11.6 °C to 24.9 °C. The article shows how to get that
row of statistics (mean, standard deviation, minimum, maximum, range and
the number of values), the mean at each depth level, and two figures
that map temperature through the habitat. The workflow has five steps:

1.  **Get the species’ depth limits** from the IUCN Red List API, or
    enter them by hand
2.  **Load the species’ range polygon**
3.  **Read WOA temperature and seafloor depth** for the area around the
    range
4.  **Build the species’ envelope** (the 3D habitat described above) and
    keep the temperatures inside it
5.  **Summarise** temperature across the envelope

Steps 4 and 5 use the package’s three analysis steps: build
([`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)),
intersect
([`mask()`](https://rspatial.github.io/terra/reference/mask.html)) and
summarise
([`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)).

## Get the data

The article uses real data from three providers. The files are too large
to come with the package, so the code isn’t run when this page is built.
The output and figures shown are from a run on 28 December 2026.

| Input | Where to get it | Size |
|----|----|----|
| Depth limits | IUCN Red List API, with a free [API key](https://api.iucnredlist.org/) (optional) | Fetched in Step 1 |
| Range polygons | Range data for the class Chondrichthyes, requested as a GeoPackage with the advanced search on the [IUCN Red List website](https://www.iucnredlist.org/search) (free account) | 0.8 GB unzipped |
| Seafloor depth | The global GEBCO 2026 sub-ice grid, in netCDF format, from [GEBCO](https://www.gebco.net/data-products/gridded-bathymetry-data) | 4.4 GB zipped, 7.5 GB unzipped |
| Temperature | WOA 2023, downloaded by [`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md) in Step 3 | 1.1 GB |

The class Chondrichthyes is the sharks, rays and chimaeras. A GeoPackage
is a single map file ending in `.gpkg`. You can use the ready-made
“Sharks, rays and chimaeras” shapefile from the [IUCN spatial data
page](https://www.iucnredlist.org/resources/spatial-data-download)
instead: in Setup, set `iucn_file` to the path of its `.shp` file.

IUCN updates the range polygons from time to time, and a different
release can give different results. The GeoPackage doesn’t name its
release, so note the release and the date when you download it. [Data
sources](#data-sources) describes the file used here.

The API key is optional: Step 1 also gives the depth limits to enter by
hand. If you have a key, save it in your `.Renviron` file, which
`usethis::edit_r_environ()` opens, then restart R:

    IUCN_REDLIST_KEY="your_iucn_api_key_here"

Unzip the range polygons and the GEBCO grid, and set the paths to them
in the next chunk. After that, you only need to change the code if you
have no API key (Step 1). Once all the files were downloaded, the code
took about a minute on a laptop.

## Setup

``` r

# install.packages(c("dplyr", "sf", "stringr", "terra", "ggplot2", "tidyr",
#                    "tidyterra", "gganimate", "gifski", "patchwork"))
library(ocean3d)
library(dplyr)
library(sf)
library(stringr)
library(terra)
library(ggplot2)
library(tidyr)
library(tidyterra)
library(gganimate)
library(patchwork)

# The single example species.
sp_name <- "Orectolobus halei"

# Change these two paths to where you saved the files.
iucn_file <- "data/spatial_data.gpkg"
gebco_file <- "data/GEBCO_2026_sub_ice.nc"

# Figures 1 and 2 are saved in this folder.
dir.create("figures", showWarnings = FALSE)
```

## Step 1: Fetch depth limits for the example species

[`fetch_species_assessments()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/fetch_species_assessments.md)
gets the species’ latest Red List assessment, which includes its depth
limits in metres and its ID in the IUCN range file.

``` r

assessment <- fetch_species_assessments(
  api_key = Sys.getenv("IUCN_REDLIST_KEY"),
  species_names = sp_name
)
sp_id <- assessment$sis_id
sp_depths <- data.frame(
  upper_depth = assessment$upper_depth_limit,
  lower_depth = assessment$lower_depth_limit
)
sp_depths
```

    #>   upper_depth lower_depth
    #> 1           0         195

The limits, 0 to 195 m, come from the species’ 2026 assessment (Grant et
al. 2026, see [Data sources](#data-sources)). To follow along without an
API key, run this instead of the code above:

``` r

sp_depths <- data.frame(upper_depth = 0, lower_depth = 195)
sp_id <- 161709
```

Some assessments have no depth limits.
[`fill_missing_depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/fill_missing_depths.md)
fills them with the mean of other species in the same genus, so fetch
those species too.

## Step 2: Load the species range polygon

The range file holds the ranges of all the sharks, rays and chimaeras
that IUCN has mapped. The code reads only this species, and only the
parts of its range where it is extant, native or reintroduced, and
resident or seasonal.

``` r

layer_name <- sf::st_layers(iucn_file)$name[1]

# Read in just Orectolobus halei
sp_range <- sf::st_read(
  iucn_file,
  query = str_glue(
    "SELECT * FROM \"{layer_name}\" ",
    "WHERE id_no = {sp_id} ",
    "AND presence IN (1) AND origin IN (1, 2) AND seasonal IN (1, 2, 3)"
  ),
  quiet = TRUE
)
```

## Step 3: Read WOA temperature and seafloor depth

[`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md)
saves the file in a cache folder, so it downloads only once. Run it in
the R console the first time: you’re asked for permission to write
there, and type `y` to agree. To use another folder, pass `output_dir`.

``` r

# Annual mean temperature (0.25 deg) is both the environmental raster and the
# canonical study grid.
t_annual_path <- woa_download("temperature", period = "annual",
                              resolution = "0.25")
# Describe the objectively analyzed mean, `t_an`, without reading it.
t_annual <- as_proxy(t_annual_path, var = "t_an")

# Crop to the species range (plus a ~1 degree margin) before reading. WOA
# ships globally, and only the cropped cells are read from the file; the
# bathymetry projection, envelope construction and per-depth masking also
# cost in proportion to grid size. A circumglobal range reads the whole grid.
range_ext <- terra::intersect(
  terra::ext(terra::vect(sp_range)) + 1,
  terra::ext(-180, 180, -90, 90)
)

# Read the cropped area as a SpatVoxel, with WOA's own depth bounds.
t_annual <- as_voxel(terra::crop(t_annual, range_ext))

# Derive the study grid from the cropped raster so the envelope and the voxel
# stay on the same grid.
study_grid <- t_annual[[1]]
```

``` r

# Bathymetry -> positive depth, aligned to the study grid.
# Project before negating: negating first forces an eager pass over the full
# global 15 arc-second grid, which terra otherwise avoids by reading only the
# window the target grid needs.
bathy <- load_gebco_bathymetry(gebco_file)
seafloor <- (terra::project(bathy, study_grid) * -1) |>
  terra::clamp(lower = 0)
```

## Step 4: Build the envelope and keep the temperatures inside it

[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
builds the depth range for each cell. The seafloor is passed as a second
maximum depth, and in each cell the shallower of the two is used, so the
envelope stops at the seafloor where that is shallower than the species’
lower limit.
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) then
keeps each WOA level whose slab of water reaches into that range.

``` r

range_rast <- vect_to_envelope(
  polygon = sp_range,
  template = study_grid,
  depth_min = sp_depths$upper_depth,
  depth_max = list(sp_depths$lower_depth, seafloor)
)

# Mask temperature to the cells + depths the species actually occupies.
# mask() is depth-aware for an envelope: it puts the range on the temperature
# stack's own depth levels and masks layer by layer. The grid is already
# scoped to the range, and cells outside the polygon are NA, so no further
# cropping is needed.
masked <- mask(t_annual, range_rast)
```

## Step 5: Summarise temperature across the envelope

[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
summarises every temperature value left in `masked`, across all its
cells and depth levels at once. Each value is weighted by the volume of
water it stands for: deep depth levels are thicker than those near the
surface, and cells get smaller towards the poles. `n` is the number of
values in each row. A second call with `by = "depth"` gives the mean at
each depth level. Figure 2 shows three of those levels.

``` r

temp_summary <- summarise_3d(
  masked, statistic = c("mean", "sd", "min", "max")
) |>
  mutate(range = max - min, .after = max) |>
  mutate(scientific_name = sp_name, .before = 1)
temp_summary

# The mean and the number of values (`n`) at each depth level. WOA goes down
# to 5500 m, so keep only the levels with values in the envelope.
temp_by_depth <- summarise_3d(masked, statistic = "mean", by = "depth") |>
  filter(n > 0)
temp_by_depth
```

    #>     scientific_name time     mean       sd     min      max    range     n
    #> 1 Orectolobus halei <NA> 17.80956 2.810824 11.5603 24.89569 13.33539 14208
    #>
    #>    time depth     mean   n
    #> 1  <NA>     0 18.71700 952
    #> 2  <NA>     5 18.68158 946
    #> 3  <NA>    10 18.63286 932
    #> ...
    #> 21 <NA>   100 17.19101 314
    #> 22 <NA>   125 16.99623 206
    #> 23 <NA>   150 16.49770 165
    #> 24 <NA>   175 15.86965 137
    #> 25 <NA>   200 15.22647 128

`time` is `NA` because a WOA file is a long-term average, not one date.

## Figure 1: Animated GIF across all depths

Each frame is one depth level, from the shallowest to the deepest level
the species occupies. The colour scale is the same in every frame, so
colours can be compared between depths.

``` r

# Each layer's depth, looked up by layer name: depths() reads them from the
# voxel.
layer_depth <- stats::setNames(depths(masked), names(masked))
long_df <- terra::as.data.frame(masked, xy = TRUE, na.rm = FALSE) |>
  pivot_longer(cols = -c(x, y), names_to = "layer", values_to = "value") |>
  mutate(depth = unname(layer_depth[layer])) |>
  filter(!is.na(value))

# Lock the legend to the global min/max so colour mapping is identical per
# frame.
v_limits <- range(long_df$value, na.rm = TRUE)

# Factor with numerically-sorted levels so frames play 0 m -> deepest.
long_df$depth <- factor(long_df$depth, levels = sort(unique(long_df$depth)))

p_anim <- ggplot(long_df, aes(x = x, y = y, fill = value)) +
  geom_raster() +
  geom_sf(data = sp_range, fill = NA, colour = "black",
          linewidth = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_c(name = "Temp (°C)", limits = v_limits,
                       option = "turbo",
                       na.value = "transparent") +
  coord_sf() +
  labs(subtitle = paste0(sp_name, " — depth: {current_frame} m")) +
  theme_minimal() +
  theme(
    plot.subtitle = element_text(face = "italic"),
    axis.title = element_blank(),
    axis.text = element_blank(),
    panel.grid.major = element_blank()
  ) +
  transition_manual(depth)

anim <- animate(
  p_anim,
  nframes = nlevels(long_df$depth),
  fps = 4, width = 700, height = 400,
  renderer = gifski_renderer()
)

anim_save("figures/single_species_depth_animation.gif", anim)
anim
```

![](woa-single-species/depth-animation.gif)

**Figure 1.** Annual mean sea temperature (World Ocean Atlas) in the
habitat of the Banded Wobbegong (*Orectolobus halei*). Each frame maps
one depth, from the shallowest to the deepest level in the envelope (the
species’ depth limits, cut off at the seafloor). The black outline is
the IUCN range polygon. Colour extends past it because every grid cell
that the polygon touches is included. The colour scale is the same in
every frame, so colours can be compared between depths.

## Figure 2: Three-panel static figure (shallowest / halfway / deepest)

We pick three of the depth levels in the envelope: the shallowest, the
one closest to halfway, and the deepest.

``` r

occupied_depths <- temp_by_depth$depth
halfway_target <- mean(range(occupied_depths))
halfway_depth <- occupied_depths[
  which.min(abs(occupied_depths - halfway_target))
]
panel_depths <- c(min(occupied_depths), halfway_depth, max(occupied_depths))
panel_depths
```

    #> [1]   0 100 200

Each panel maps the temperatures inside the envelope at one of these
depths, the same values that Step 5 summarises. The three panels share
one colour scale, so they can be compared.

``` r

panel_layers <- masked[[match(panel_depths, depths(masked))]]

# Shared colour limits across the three panels. Without explicit `limits` each
# panel rescales to its own range, so the warm surface and the cold deepest
# layer would render in the same colours and the panels would not be
# comparable.
fill_limits <- range(terra::values(panel_layers), na.rm = TRUE)

panels <- lapply(seq_along(panel_depths), function(i) {
  ggplot() +
    geom_spatraster(data = panel_layers[[i]]) +
    geom_sf(data = sp_range, fill = NA, colour = "black", linewidth = 0.3) +
    scale_fill_viridis_c(name = "Temp (°C)", na.value = "transparent",
                         option = "turbo", limits = fill_limits) +
    coord_sf() +
    # Fold the panel letter into the subtitle rather than using patchwork's
    # tag_levels, which renders the tag on its own line above this text.
    labs(subtitle = paste0(LETTERS[i], ". Depth: ", panel_depths[i], " m")) +
    theme_minimal() +
    theme(axis.title = element_blank())
})

fig2 <- (panels[[1]] / panels[[2]] / panels[[3]]) +
  plot_annotation(
    title = sp_name,
    theme = theme(plot.title = element_text(face = "italic"))
  ) +
  plot_layout(guides = "collect")

ggsave("figures/single_species_three_panel.png", fig2,
       width = 6, height = 8, dpi = 300)
fig2
```

![](woa-single-species/three-panel.png)

**Figure 2.** Annual mean sea temperature (World Ocean Atlas) in the
habitat of the Banded Wobbegong (*Orectolobus halei*) at three depths:
**(A)** the shallowest level in the species’ envelope, **(B)** the level
nearest halfway, and **(C)** the deepest level. The black outline is the
IUCN range polygon. In A, the white areas inside it are cells near the
coast that WOA has no value for. In B and C, they are mostly where the
seafloor is shallower than that level. Colour extends past the outline
because every grid cell that the polygon touches is included; in C, most
of the coloured cells have their centre outside it. All panels share one
colour scale, so temperatures can be compared between depths.

## Summary

The water within the Banded Wobbegong’s range and depth limits averages
17.8 °C over the year, and ranges from 11.6 °C to 24.9 °C. The warmest
water is at the northern ends of the range, on both the west and east
coasts of Australia (Figure 2).

The mean falls from 18.7 °C at the surface to 15.2 °C at 200 m, but
these two means cover different areas. The habitat shrinks from 952 grid
cells at the surface to 128 at 200 m, because most of the range lies
over shallower seafloor. In the 128 cells that reach 200 m, the surface
mean is 19.8 °C, so the water does get colder with depth in the same
places.

The 200 m values come mostly from the edge of the range: only 5 of the
128 cells have their centre inside the range polygon. The others are
included because the polygon touches them, so the 200 m mean mostly
describes water just outside the mapped range.

In `temp_summary`, `min` and `max` are the coldest and warmest single
values, and `range` is the difference between them. A small `n` means a
small or shallow habitat, where each grid cell has more influence on the
mean.

These are long-term annual means on a 0.25° grid. They don’t show
seasonal extremes or conditions close to shore, and they describe the
water available to the species, not where it spends its time.

The same steps work for any shark, ray or chimaera with a range polygon
and depth limits. Change `sp_name` and, if you enter the depth limits by
hand, `sp_depths` and `sp_id` too. For several species, run all of Steps
1 to 5 for each one, because every step uses that species’ own data,
then bind the rows of `temp_summary`.

## Data sources

- **Depth limits:** Grant, M.I., Huveneers, C. & Armstrong, A.O. 2026.
  *Orectolobus halei*. The IUCN Red List of Threatened Species 2026:
  e.T161709A124531644.
  <https://dx.doi.org/10.83278/IUCN.UK.2026-2.RLTS.T161709A124531644>.
  Accessed on 28 December 2026.
- **Range polygon:** IUCN SSC Shark Specialist Group 2025. *Orectolobus
  halei*. The IUCN Red List of Threatened Species. Version 2026-2.
  <https://www.iucnredlist.org>. Downloaded in December 2026. This
  species’ polygon was compiled in 2025.
- **Temperature:** NOAA World Ocean Atlas 2023, annual mean at 0.25°
  (`woa23_decav_t00_04.nc`, variable `t_an`).
- **Seafloor depth:** GEBCO Bathymetric Compilation Group 2026. The
  GEBCO 2026 Grid, sub-ice version.
  <https://doi.org/10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa>.

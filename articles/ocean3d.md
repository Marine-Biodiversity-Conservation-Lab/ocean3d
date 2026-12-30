# Part 1: Getting started with ocean3d

Marine species live in three dimensions, but their ranges are usually
drawn as two-dimensional maps. Depth matters: two species can share the
same map and live at entirely different depths, in water of very
different temperatures.

`ocean3d` is an R package for spatial analysis that includes depth. This
tutorial teaches the basics by answering one question:

**What water temperatures occur within a species’ 3D range, from the
surface down to its maximum depth?**

You don’t need to download anything. The species, the seafloor and the
temperatures are all made up, and created in the code as we go.

## The three steps of an analysis

An analysis in `ocean3d` has three steps:

1.  **Build:** turn your data into 3D objects. Here, these are the ocean
    temperatures and the species’ 3D range.
2.  **Intersect:** find where the objects meet. Here, we keep the
    temperatures inside the 3D range.
3.  **Summarise:** turn the result into numbers, such as the mean
    temperature.

Building takes the most work, so it fills Steps 1 to 3 of this tutorial.
Step 4 is the intersection, and Step 5 the summary.

We use **range** for the area on a map, and **3D range** for that area
with its depths.

Figure 1 shows the data we need: a map of the species’ range, its depth
range, the depth of the seafloor, and temperature at several depths.

![](figures/Figure1_conceptual3Ddistribution.png)

*Figure 1. Overview of the tutorial. (A) A species’ range on a map. (B)
The 3D range seen from the side, limited by the species’ depth range and
the seafloor. (C) The data we need, and the goal: the temperatures
inside the 3D range. The drawing is an illustration: its depths differ
between panels, and from the tutorial’s made-up data.*

### Two kinds of 3D object

Both kinds of object divide the map into a grid of cells. They differ in
how they store depth:

| Object | What it stores | Used here for |
|----|----|----|
| `SpatEnvelope` | A depth range for each cell, in two layers: `depth_min` and `depth_max` | The species’ 3D range |
| `SpatVoxel` | A value for each cell at several depths, with one layer per depth level | Ocean temperature |

We call them an **envelope** and a **voxel** for short. Here, “voxel”
means the whole stack of layers, not a single 3D cell. An envelope suits
a species for which you know the shallowest and deepest limits, but not
how it uses the depths between them. A voxel suits ocean data, which
usually comes as values at a set of depths. A 3D range can also be
stored as a voxel, as in Figure 2B.

![](figures/Comparison_SpatEnvelope_SpatVoxel.png)

*Figure 2. The same 3D range stored in two ways. (A) An envelope has a
minimum and maximum depth in each cell. (B) A voxel has a layer for each
of five depth levels; red cells are inside the 3D range at that level.
The drawing is an illustration: its range and seafloor differ from the
ones in this tutorial.*

## Installing `ocean3d`

Install `ocean3d` from GitHub. You only need to do this once:

``` r

# If you don't have the remotes package, first run this line without the #:
# install.packages("remotes")
remotes::install_github("Marine-Biodiversity-Conservation-Lab/ocean3d")
```

Then load it at the start of each R session:

``` r

library(ocean3d)
```

`ocean3d` works together with `terra`, an R package for maps and grids
that is installed with it. In this tutorial, `terra::` in front of a
function shows that it comes from `terra`. If you run
[`library(terra)`](https://rspatial.org/) first, you can leave the
prefix out, as many of our articles do.

## Step 1 (build): Create the study area and seafloor

### 1.1. Create a grid

We start with an empty grid of 20 × 20 cells. Each cell covers one
degree of longitude and one degree of latitude.

``` r

grid <- terra::rast(
  nrows = 20, ncols = 20,
  xmin = 0, xmax = 20, ymin = 0, ymax = 20,
  crs = "EPSG:4326"  # longitude and latitude in degrees
)

grid
#> class       : SpatRaster
#> size        : 20, 20, 1  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 20, 0, 20  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
```

The output gives the size of the grid (20 rows, 20 columns and 1 layer),
the size of each cell (`resolution`) and the area it covers (`extent`).
`SpatRaster` is `terra`’s name for a grid.

The seafloor, the temperatures and the 3D range will all use this grid.
`ocean3d` compares objects cell by cell, and stops with an error if
their grids differ.

### 1.2. Add the seafloor

A species can’t live below the seafloor, so we need to know how deep the
seafloor is in each cell. This is called **bathymetry**. Our made-up
seafloor slopes from 20 m deep in the north to 900 m in the south.

In `ocean3d`, depths are positive and increase downwards: 200 m below
the surface is `200`, not `-200`.

``` r

# One depth for each of the 20 rows of the grid, from north to south.
row_depths <- seq(20, 900, length.out = 20)

# Give all 20 cells in a row the same depth.
seafloor <- terra::rast(grid)
terra::values(seafloor) <- rep(row_depths, each = 20)

terra::plot(seafloor, main = "Seafloor depth (m)",
            xlab = "Longitude", ylab = "Latitude")
```

![](ocean3d_files/figure-html/seafloor-1.png)

Each cell stands for a column of water, from the surface down to the
seafloor (Figure 3).

![](figures/Bathymetry_Example.png)

*Figure 3. What a grid cell stands for. (A) The made-up seafloor on the
20 × 20 grid, with one cell highlighted (drawn larger than it is). (B)
The water in that cell, from the surface (0 m) down to the seafloor at
about 700 m.*

**With real data:**
[`load_gebco_bathymetry()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/load_gebco_bathymetry.md)
loads seafloor data from GEBCO, a global map of the ocean floor. Put it
on the same grid as your ocean data with
[`terra::project()`](https://rspatial.github.io/terra/reference/project.html).
GEBCO gives heights, which are negative below sea level, so also change
their sign to get depths.

## Step 2 (build): Create the ocean temperatures

### 2.1. Make a temperature layer for each depth

Ocean data often comes as a stack of maps, one for each of a fixed set
of depths, called **depth levels**. We use five, further apart in deep
water, as they often are in real ocean data.

``` r

standard_depths <- c(0, 50, 100, 200, 500)
```

Our made-up temperature falls by 0.4 °C for each degree of latitude to
the north, and by 0.03 °C for each metre of depth.

``` r

# The latitude of each cell.
lat <- terra::init(grid, "y")

# Temperature at the surface.
surface <- 26 - 0.4 * lat

# Temperature at each of the five depth levels, from shallow to deep.
temperature_layers <- c(
  surface,
  surface - 0.03 * 50,
  surface - 0.03 * 100,
  surface - 0.03 * 200,
  surface - 0.03 * 500
)

terra::plot(
  temperature_layers,
  main = paste("Temperature (°C) at", standard_depths, "m"),
  col = hcl.colors(100, "YlOrRd", rev = TRUE),
  range = range(terra::minmax(temperature_layers)),
  xlab = "Longitude", ylab = "Latitude",
  mar = c(4, 4, 2, 5)  # space around each map, for its labels
)
```

![](ocean3d_files/figure-html/synthetic-temperature-1.png)

### 2.2. Turn the layers into a voxel

So far, these are five separate maps.
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
combines them into a `SpatVoxel`, which stores the depth of each layer.

``` r

t_annual <- as_voxel(
  temperature_layers,
  depths = standard_depths,
  varname = "t_an"
)

names(t_annual)
#> [1] "t_an_depth=0"   "t_an_depth=50"  "t_an_depth=100" "t_an_depth=200"
#> [5] "t_an_depth=500"
```

We use the name `t_an` because the World Ocean Atlas, a widely used set
of ocean data, uses it for its average temperatures. Each layer’s name
also gives its depth.
[`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
returns the depths as numbers:

``` r

depths(t_annual)
#> [1]   0  50 100 200 500
```

This is the voxel, with each layer drawn at its depth:

![](figures/Temperature_3D.png)

*The made-up temperatures at the five depth levels. Darker red is
warmer. The drawing labels depths with negative numbers: -200 is the 200
m level.*

**With real data:** ocean data usually comes in netCDF files, which end
in `.nc`. [Reading ocean data from a netCDF
file](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md)
shows how to read only the part you need.

## Step 3 (build): Create the species’ 3D range

### 3.1. Draw the range on the map

A range on a map is stored as a **polygon**: an outline made of corner
points. The polygon of our made-up species is a rectangle:

``` r

# The corners of the rectangle, as longitude and latitude.
poly <- terra::vect("POLYGON ((4 2, 16 2, 16 18, 4 18, 4 2))",
                    crs = "EPSG:4326")

terra::plot(seafloor, main = "The species' range over the seafloor (m)",
            xlab = "Longitude", ylab = "Latitude", mar = c(4, 4, 2, 5))
terra::lines(poly, col = "red", lwd = 3)
```

![](ocean3d_files/figure-html/species-polygon-1.png)

### 3.2. Add the depth range and seafloor

The species lives from the surface (0 m) down to 600 m.
[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
combines the rectangle, these depth limits and the seafloor into an
envelope:

``` r

range_env <- vect_to_envelope(
  polygon = poly,                  # the range on the map
  template = grid,                 # the grid to use
  depth_min = 0,                   # the shallowest limit
  depth_max = list(600, seafloor)  # the deepest limits
)

range_env
#> class       : SpatEnvelope
#> depth (m)   : 0 to 600
#> cells       : 192 of 400 occupied
#> size        : 20, 20, 2  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 20, 0, 20  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> names       : depth_min,  depth_max
#> min values  :         0, 112.631579
#> max values  :         0,        600
```

We gave two deepest limits: the species’ own (600 m) and the seafloor.
In each cell,
[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
uses the shallower of the two. Where the seafloor is at 200 m, the 3D
range ends at 200 m. Where it is at 800 m, the 3D range ends at 600 m.

We can see this by plotting the two layers of the envelope:

``` r

terra::plot(range_env,
            main = c("Minimum depth (m)", "Maximum depth (m)"),
            xlab = "Longitude", ylab = "Latitude",
            mar = c(4, 4, 2, 5))
```

![](ocean3d_files/figure-html/envelope-plot-1.png)

The minimum depth is 0 m everywhere. The maximum depth follows the
seafloor in the north, and stays at 600 m in the south, where the
seafloor is deeper.

The envelope shows where the species *could* live. It doesn’t show where
it has been seen, or how many there are.

**With real data:** the IUCN Red List has [range
maps](https://www.iucnredlist.org/resources/spatial-data-download) for
many species, which
[`terra::vect()`](https://rspatial.github.io/terra/reference/vect.html)
can read. One file can hold many species, so first keep only the rows
for yours:
[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
combines all the polygons you give it.
[`fetch_species_assessments()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/fetch_species_assessments.md)
gets the depth limits; it needs an API key, a free personal code from
the [IUCN Red List API](https://api.iucnredlist.org/). As the
`template`, use one layer of your ocean data, such as `t_annual[[1]]`
(the first layer), so that both have the same grid.

## Step 4 (intersect): Keep the temperatures inside the 3D range

### 4.1. Mask the temperatures

[`terra::mask()`](https://rspatial.github.io/terra/reference/mask.html)
keeps the values inside a shape and sets all others to `NA`, R’s code
for a missing value. Given a voxel and an envelope, it checks each cell
at each depth level:

``` r

in_range <- terra::mask(t_annual, range_env)

in_range
#> class       : SpatVoxel
#> depth (m)   : 0, 50, 100, 200, 500 (5 levels)
#> depth edges : none
#> time        : none
#> size        : 20, 20, 5  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 20, 0, 20  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> varname     : t_an
#> names       : t_an_depth=0, t_an_depth=50, t_an_depth=100, t_an_depth=200, t_an_depth=500
#> min values  :           19,          17.5,             16,           13.4,            6.4
#> max values  :           25,          23.5,             22,             19,             10
```

The result is still a voxel, with the same five layers. To look at one
layer, pick it by name. Here is the surface:

``` r

terra::plot(in_range[["t_an_depth=0"]],
            main = "Surface temperature within the range (°C)",
            xlab = "Longitude", ylab = "Latitude", mar = c(4, 4, 2, 5))
terra::lines(poly, col = "red", lwd = 2)
```

![](ocean3d_files/figure-html/surface-plot-1.png)

### 4.2. Which cells and depth levels count as inside?

A 3D range rarely lines up exactly with the grid and the depth levels,
so `ocean3d` follows two rules:

- **Cells:** every cell that the polygon reaches into counts, even if
  the polygon covers only a corner of it. The whole cell is used, so the
  result can extend a little past the edge of the range. Our rectangle
  follows the cell edges, so here they match exactly.
- **Depth levels:** each level stands for a **slab** of water around it,
  not only the water at that exact depth. A level counts in a cell if
  the 3D range reaches into any part of its slab.

For `t_annual`, the slabs meet halfway between neighbouring levels:

| Depth level | Slab of water it stands for |
|-------------|-----------------------------|
| 0 m         | 0 to 25 m                   |
| 50 m        | 25 to 75 m                  |
| 100 m       | 75 to 150 m                 |
| 200 m       | 150 to 350 m                |
| 500 m       | 350 to 500 m                |

The last slab stops at the deepest level, so water below 500 m isn’t
included in the results, even though the species lives down to 600 m.

To see the second rule at work, look at one cell in the north:

``` r

one_cell <- cbind(10.5, 16.5)  # longitude and latitude

terra::extract(range_env, one_cell)
#>   depth_min depth_max
#> 1         0  158.9474
```

The 3D range ends at the seafloor here, at about 159 m. These are the
temperatures that
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) kept in
the same cell:

``` r

terra::extract(in_range, one_cell)
#>   t_an_depth=0 t_an_depth=50 t_an_depth=100 t_an_depth=200 t_an_depth=500
#> 1         19.4          17.9           16.4           13.4             NA
```

The 200 m level is kept, although the seafloor is shallower than 200 m.
Its slab starts at 150 m, so the 3D range reaches 9 m into it. The 500 m
level is `NA`, because its slab starts at 350 m. Figure 4 shows this
cell:

![The slabs of the five depth levels beside the 3D range in one cell,
from 0 to 159 m. The range reaches 9 m into the slab of the 200 m level,
so the 0, 50, 100 and 200 m levels count. The 500 m level
doesn't.](ocean3d_files/figure-html/one-cell-plot-1.png)

*Figure 4. The slab of each depth level, beside the depth range in this
cell (orange). Dots mark the depth levels. A level counts if its slab is
blue. The range ends at the dashed line, just inside the slab of the 200
m level, so that level counts.*

[Understanding depth
levels](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/depth-levels.md)
explains this in more detail, including data files that give their own
slabs.

### 4.3. See the 3D range at each depth level

[`mask()`](https://rspatial.github.io/terra/reference/mask.html) applied
these rules for us. To see which cells count at each level, put the 3D
range itself on the same depth levels with
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md).
This is the conversion in Figure 2:

``` r

occ <- envelope_to_voxel(range_env, depths = depths(t_annual))
```

Each cell in `occ` is `1` if it counts as inside the 3D range at that
level, and `NA` if it doesn’t.

``` r

terra::plot(
  occ, nc = 3, legend = FALSE, col = "steelblue",
  main = paste("3D range at", depths(occ), "m"),
  xlab = "Longitude", ylab = "Latitude",
  mar = c(4, 4, 2, 1)
)
```

![](ocean3d_files/figure-html/occupancy-plot-1.png)

The 3D range shrinks at 200 m and again at 500 m, because the seafloor
in the north is too shallow for those levels.

## Step 5 (summarise): Describe the temperatures

### 5.1. Summarise the whole 3D range

[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
calculates statistics from all the values left in the voxel, across all
cells and depth levels:

``` r

summarise_3d(in_range, statistic = c("mean", "sd", "min", "max"))
#>   time     mean       sd min max   n
#> 1 <NA> 15.78675 4.702854 6.4  25 876
```

This answers our question: the water in the species’ 3D range averages
about 15.8 °C, with values from 6.4 °C to 25 °C. This is an estimate
from five depth levels, from the surface to 500 m. The species also
lives between 500 m and 600 m, where we have no temperatures.

The columns are:

- `time`: the date of the data. It is `NA` because our data has no date.
- `mean`, `sd`, `min` and `max`: the mean, standard deviation, lowest
  and highest temperature.
- `n`: the number of values used. Each cell counts once for each depth
  level that has a value.

The mean and standard deviation are **weighted by volume**: a value that
stands for more water counts for more. The 200 m level stands for a slab
200 m thick, and the surface level for one of only 25 m. The whole slab
counts, even where the 3D range reaches only part of it. Without
weights, the many values from the thin, warm slabs near the surface
would raise the mean to 17.9 °C:

``` r

summarise_3d(in_range, statistic = "mean", weighting = "equal")
#>   time     mean   n
#> 1 <NA> 17.93151 876
```

### 5.2. Summarise each depth level

With `by = "depth"`,
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
gives one row for each depth level:

``` r

by_depth <- summarise_3d(in_range, statistic = c("mean", "min", "max"),
                         by = "depth")
by_depth
#>   time depth      mean  min  max   n
#> 1 <NA>     0 22.025526 19.0 25.0 192
#> 2 <NA>    50 20.525526 17.5 23.5 192
#> 3 <NA>   100 19.025526 16.0 22.0 192
#> 4 <NA>   200 16.221274 13.4 19.0 180
#> 5 <NA>   500  8.206891  6.4 10.0 120
```

We can plot the mean at each level, with the surface at the top:

``` r

plot(
  by_depth$mean, by_depth$depth,
  type = "b", pch = 19,
  ylim = c(500, 0),  # reversed, so that depth increases downwards
  xlab = "Mean temperature (°C)", ylab = "Depth (m)",
  main = "Temperature within the species' 3D range"
)
```

![](ocean3d_files/figure-html/profile-plot-1.png)

The mean falls from 22 °C at the surface to 8.2 °C at 500 m. Check `n`
before comparing levels: here it falls from 192 cells to 120, so the
levels cover different areas. The cells missing at 200 m and 500 m are
in the north, where the water is cooler, so the means there are higher
than they would be over the whole rectangle.

## Summary

These are the lines that do the analysis, once the data is ready:

``` r

# Build the species' 3D range.
range_env <- vect_to_envelope(poly, grid, depth_min = 0,
                              depth_max = list(600, seafloor))

# Intersect: keep the temperatures inside it.
in_range <- terra::mask(t_annual, range_env)

# Summarise them.
summarise_3d(in_range, statistic = c("mean", "sd", "min", "max"))
#>   time     mean       sd min max   n
#> 1 <NA> 15.78675 4.702854 6.4  25 876
```

The water in the 3D range averages about 15.8 °C, estimated from five
depth levels from the surface to 500 m.

To use your own data, replace the made-up polygon, depth limits,
seafloor and temperatures, and put the seafloor on the same grid as the
temperatures. The three steps stay the same.

## Next steps

**Learn more about how the package works**

This was Part 1 of five tutorials. The others all build on it. We
suggest reading them in this order, but you can skip to the one you
need.

- [Part 2: Understanding depth
  levels](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/depth-levels.md):
  the rule for depth levels from Step 4.2 in detail, and how to change
  where the slabs start and end. You can go on to Part 3 without it.
- [Part 3: Reading ocean data from a netCDF
  file](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md):
  how to use temperatures from a file instead of made-up ones.
- [Part 4: Finding the depths where conditions are
  suitable](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/suitable-depths.md):
  the opposite question, such as where the water is above 20 °C.
- [Part 5: Environmental values inside points, buffers, tracks and
  areas](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/workflow-values-in-shapes.md):
  the same three steps for tag detections, tracks and protected areas.

The [function
reference](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/)
describes every function, including
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
for the space that two 3D ranges share, and
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
for its size in km³.

**See the steps used with real data**

These articles also use other R packages, such as dplyr for tables, sf
for maps and ggplot2 for figures.

- [Extracting 3D Temperature Data for a Single
  Species](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/woa-environmental-extraction-single-species.html):
  this tutorial’s analysis, with an IUCN range map and World Ocean Atlas
  temperatures.
- [Depth-Stratified Fishing Effort from Global Fishing
  Watch](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/gfw-fishing-effort-3d.html):
  fishing effort by gear and depth, and its overlap with a species’ 3D
  range.
- [3D Volume Overlap Between Species and
  Fisheries](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/bangladesh-fisheries-3d-overlap.html):
  how much of a species’ 3D range is shared with fisheries, for real
  shark ranges and made-up fisheries.

## Feedback and contributing

ocean3d is new and under active development, so feedback from first-time
users is especially valuable. If something in this vignette was unclear,
a function did not behave as you expected, or there is functionality you
wish existed, please open an issue on [GitHub
Issues](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues).
A small reproducible example makes bugs much quicker to fix.

Contributions are welcome, from fixing a typo to adding a new workflow.
If you have written code for 3D marine analyses that others could reuse,
adding it to ocean3d broadens its impact. See the [contributing
guide](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/blob/main/CONTRIBUTING.md)
for how to get set up, and the [good first
issues](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/labels/good%20first%20issue)
for places to start. Please note that ocean3d is released with a
[Contributor Code of
Conduct](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/blob/main/CODE_OF_CONDUCT.md);
by contributing, you agree to abide by its terms.

### Contact us

- Jay Matsushiba - <jay.matsushiba@gmail.com>
- David Ruiz-García - <davidrg496@gmail.com>

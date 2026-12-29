# Part 4: Finding the depths where conditions are suitable

[Getting started with
ocean3d](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md)
finds the temperatures inside a species’ 3D range. This tutorial turns
the question around: **at which depths of the 3D range is the water
above 20 °C?**

The answer is an envelope: a minimum and maximum depth for each cell of
the map. At the end, we use it to find how much of a fishery overlaps
this warm part of the 3D range.

## Make the data

We use the made-up temperatures, seafloor and species from “Getting
started”. This code repeats its Steps 1 to 4, with one addition: the
slabs.

Each depth level stands for a slab of water, as “Getting started”
explains. For example, the 50 m level stands for the water from 25 to 75
m. Here, we store the top and bottom of each slab in the voxel with
`depth_bounds`. A voxel read from a file with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
already has them ([Reading ocean data from a netCDF
file](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md)).

``` r

library(ocean3d)

# The grid and the seafloor, from 20 m deep in the north to 900 m in the south.
grid <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                    ymin = 0, ymax = 20, crs = "EPSG:4326")
seafloor <- terra::rast(grid)
terra::values(seafloor) <- rep(seq(20, 900, length.out = 20), each = 20)

# The slab of water that each depth level stands for.
slabs <- cbind(
  top    = c(0, 25, 75, 150, 350),
  bottom = c(25, 75, 150, 350, 500)
)

# Temperatures at five depth levels, as a voxel.
surface <- 26 - 0.4 * terra::init(grid, "y")
temperature <- as_voxel(
  c(surface, surface - 1.5, surface - 3, surface - 6, surface - 15),
  depths = c(0, 50, 100, 200, 500),
  varname = "temp",
  depth_bounds = slabs
)

# The species' 3D range, and the temperatures inside it.
poly <- terra::vect("POLYGON ((4 2, 16 2, 16 18, 4 18, 4 2))",
                    crs = "EPSG:4326")
range_env <- vect_to_envelope(poly, grid, depth_min = 0,
                              depth_max = list(600, seafloor))
in_range <- terra::mask(temperature, range_env)
```

## Find the warm depths

Say that the species breeds only in water above 20 °C. We write this
condition as a small function, which
[`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md)
applies to every temperature `x`:

``` r

warm <- voxel_to_envelope(in_range, fun = function(x) x > 20)
warm
#> class       : SpatEnvelope
#> depth (m)   : 0 to 150
#> cells       : 156 of 400 occupied
#> size        : 20, 20, 2  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 20, 0, 20  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> names       : depth_min, depth_max
#> min values  :         0,        25
#> max values  :         0,       150
```

In each cell, `depth_min` is the top of the shallowest slab above 20 °C,
and `depth_max` the bottom of the deepest. Cells outside the 3D range,
or with no warm level, are `NA`.

Here, `depth_min` is 0 m in every cell with a warm level: the warm water
always starts at the surface. So we only map `depth_max`:

``` r

terra::plot(warm[["depth_max"]],
            main = "How deep the warm water goes",
            plg = list(title = "Depth (m)"),
            xlab = "Longitude", ylab = "Latitude",
            ext = terra::ext(grid), mar = c(4, 4, 2, 6))
terra::lines(poly, col = "red", lwd = 2)
```

![](suitable-depths_files/figure-html/warm-plot-1.png)

*The bottom of the deepest slab above 20 °C in each cell. The red
outline is the species’ range; inside it, white cells have no level
above 20 °C.*

Warm water reaches deeper in the south, where the made-up temperatures
are higher. In the far north of the range, even the surface is no warmer
than 20 °C.

To see where these numbers come from, look at one cell:

``` r

one_cell <- cbind(10.5, 8.5)  # longitude and latitude

cell_temp <- unlist(terra::extract(in_range, one_cell))
cell_temp
#>   temp_depth=0  temp_depth=50 temp_depth=100 temp_depth=200 temp_depth=500 
#>           22.6           21.1           19.6           16.6            7.6
```

``` r

plot(
  cell_temp, depths(in_range),
  pch = 19, col = ifelse(cell_temp > 20, "red", "grey50"),
  ylim = c(500, 0),  # reversed, so that depth increases downwards
  xlab = "Temperature (°C)", ylab = "Depth (m)",
  main = "Temperature in one cell"
)
abline(v = 20, lty = 2)  # the 20 °C limit
```

![](suitable-depths_files/figure-html/one-cell-plot-1.png)

*The made-up temperatures in one cell. Red points are above 20 °C
(dashed line).*

The levels at 0 m and 50 m are warm. The slab of the 50 m level ends at
75 m, so the envelope goes from 0 to 75 m here:

``` r

terra::extract(warm, one_cell)
#>   depth_min depth_max
#> 1         0        75
```

[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
gives the volume of the warm water in the 3D range, about 169,000 km³:

``` r

volume(warm)
#> [1] 168591.2
```

Two things to check with your own data:

- **Slabs:** unlike
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html) and
  [`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md),
  [`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md)
  doesn’t work out slabs that your voxel doesn’t store. The envelope
  would then stop at the depth level itself (50 m instead of 75 m in the
  cell above), and the volume would be too small. Add the slabs first,
  with `as_voxel(your_voxel, depth_bounds = slabs)`.
- **Seafloor:** a slab can reach below the seafloor. It doesn’t here,
  but `intersect_3d(warm, range_env)` cuts the envelope off at the
  seafloor.

## Watch out for gaps

An envelope has only one depth range per cell, so it can’t store a gap.
Here is one cell where a cold layer lies between two warm ones:

``` r

column <- terra::rast(nrows = 1, ncols = 1, nlyrs = 3,
                      vals = c(22, 18, 21))
gap <- as_voxel(column, depths = c(0, 100, 200), varname = "temp")

terra::values(voxel_to_envelope(gap, fun = function(x) x > 20))
#>      depth_min depth_max
#> [1,]         0       200
```

This small voxel doesn’t store slabs, so the envelope goes from the 0 m
level to the 200 m level, although the water at 100 m is only 18 °C. If
gaps matter, use
[`occupied()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/occupied.md)
with the same condition. It returns a voxel with `1` at each warm level,
and `NA` at the others:

``` r

terra::values(occupied(gap, fun = function(x) x > 20))
#>      presence_depth=0 presence_depth=100 presence_depth=200
#> [1,]                1                 NA                  1
```

## Use the result: how much of a fishery overlaps the warm part of the 3D range?

A made-up fishery uses nets from the surface down to 100 m, or to the
seafloor:

``` r

fishing_area <- terra::vect("POLYGON ((10 6, 19 6, 19 14, 10 14, 10 6))",
                            crs = "EPSG:4326")
fishery <- vect_to_envelope(fishing_area, grid, depth_min = 0,
                            depth_max = list(100, seafloor))
```

[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
finds the water that the fishery shares with the warm part of the
species’ 3D range:

``` r

shared <- intersect_3d(fishery, warm)

volume(shared) / volume(fishery)
#> [1] 0.3969986
```

About 40% of the fished water is in the warm part of the 3D range. The
rest is outside the species’ range, or no warmer than 20 °C.

``` r

terra::plot(shared[["depth_max"]],
            main = "Deepest shared water (m)",
            xlab = "Longitude", ylab = "Latitude",
            ext = terra::ext(grid), mar = c(4, 4, 2, 5))
terra::lines(poly, col = "red", lwd = 2)
terra::lines(fishing_area, col = "blue", lwd = 2)
```

![](suitable-depths_files/figure-html/shared-plot-1.png)

*The water shared by the made-up fishery (blue outline) and the warm
part of the species’ 3D range (red outline). It reaches from the surface
to 25 m in the north, and to 100 m, the depth of the nets, in the
south.*

## Next steps

- [Part 5: Environmental values inside points, buffers, tracks and
  areas](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/workflow-values-in-shapes.md):
  the build, intersect and summarise steps from Part 1, for tag
  detections, tracks and protected areas.
- [3D Volume Overlap Between Species and
  Fisheries](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/bangladesh-fisheries-3d-overlap.html):
  overlaps between real shark ranges and made-up fisheries.

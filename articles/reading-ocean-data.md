# Part 3: Reading ocean data from a netCDF file

In [Getting started with
ocean3d](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md),
we made the ocean temperatures in R. Real ocean data usually comes in
**netCDF files**, which end in `.nc`. A netCDF file can hold several
variables, such as temperature and salinity, at many places, depths and
dates.

These files can be too large to read whole. This tutorial shows how to
read only the part you need, as a voxel, and how that voxel differs from
one made in R.

## Make a small file

You don’t need to download anything. We make a file with the same
made-up temperatures as in “Getting started”, for January, and 1 °C
warmer for July. It also holds a second variable, salinity.

Run this code, but don’t worry about its details: with real data, you
already have the file.

``` r

library(ocean3d)

lon <- seq(0.5, 19.5, by = 1)
lat <- seq(0.5, 19.5, by = 1)
depth <- c(0, 50, 100, 200, 500)
day <- c(0, 182)  # days since 15 January 2020

# One row for each combination of place, depth and date.
cells <- expand.grid(lon = lon, lat = lat, depth = depth, day = day)
temperature <- 26 - 0.4 * cells$lat - 0.03 * cells$depth + (cells$day == 182)
salinity <- rep(35, nrow(cells))

# Describe the file's dimensions and variables.
dims <- list(
  ncdf4::ncdim_def("lon", "degrees_east", lon),
  ncdf4::ncdim_def("lat", "degrees_north", lat),
  ncdf4::ncdim_def("depth", "m", depth),
  ncdf4::ncdim_def("time", "days since 2020-01-15", day)
)
temp_var <- ncdf4::ncvar_def("temp", "degrees_C", dims)
salt_var <- ncdf4::ncvar_def("salt", "1", dims)

# Write the values to a temporary file.
nc_path <- file.path(tempdir(), "ocean.nc")
nc <- ncdf4::nc_create(nc_path, list(temp_var, salt_var))
ncdf4::ncvar_put(nc, temp_var, temperature)
ncdf4::ncvar_put(nc, salt_var, salinity)
ncdf4::nc_close(nc)
```

## Describe the file with a proxy

[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
returns a **proxy**: a description of one variable in the file, without
its values. Our file has two variables, so giving only the path stops
with an error that lists them:

``` r

as_proxy(nc_path)
#> Error:
#> ! Automatic variable detection requires exactly one data variable in each netCDF file (coordinate and bounds variables are ignored).
#> File: ocean.nc
#> Data variables found: temp, salt.
#> Please specify `var` manually.
```

Name the variable you want with `var`:

``` r

temp_proxy <- as_proxy(nc_path, var = "temp")
temp_proxy
#> class      : SpatProxy
#> source     : ocean.nc
#> variable   : temp (degrees_C)
#> dimensions : 20 x 20 x 5 x 2 (lon x lat x depth x time)
#> lon        : 0.5 to 19.5, 20 cells, edges inferred
#> lat        : 0.5 to 19.5, 20 cells, edges inferred
#> depth      : 0 to 500 m, 5 levels, shallow first, edges inferred
#> time       : 2020-01-15 to 2020-07-15, 2 steps, standard calendar, no bounds
#> crs        : EPSG:4326
```

Check this before you go on:

- `variable`: the name, and the units in brackets.
- `lon` and `lat`: the area the file covers, as the centres of the first
  and last cells.
- `depth`: the shallowest and deepest levels.
- `time`: the first and last dates, and the number of dates (`steps`).

`edges inferred` means that the file gives only the centre of each cell,
or the depth of each level, so
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
works out where they start and end. For depth, this can change your
results, as we show below. You can ignore the other details.

## Read the part you need

First, cut the proxy down to your study area with
[`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html).
This still doesn’t read any temperatures:

``` r

# West, east, south and north edges, in degrees: the species' range in "Getting
# started", plus one degree on each side.
study_area <- terra::ext(3, 17, 1, 19)

small_proxy <- terra::crop(temp_proxy, study_area)
```

Then read one date with
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md).
If the file has no data for that date, you get the nearest one, even if
it is years away, so check `time` in the output:

``` r

january <- as_voxel(small_proxy, time = "2020-01-15")
january
#> class       : SpatVoxel
#> depth (m)   : 0, 50, 100, 200, 500 (5 levels)
#> depth edges : from depth_bounds
#> time        : 2020-01-15 00:00:00 UTC
#> size        : 18, 14, 5  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 3, 17, 1, 19  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source(s)   : memory
#> varname     : temp
#> names       : temp_depth=0, temp_depth=50, temp_depth=100, temp_depth=200, temp_depth=500
#> min values  :         18.6,          17.1,           15.6,           12.6,            3.6
#> max values  :         25.4,          23.9,           22.4,           19.4,           10.4
#> unit        : degrees_C
```

The result is a voxel, with one layer for each depth level.

Files of long-term averages, such as those from the World Ocean Atlas,
have a single time step without a date. Leave `time` out for those.

## Check how much water each level stands for

Each depth level stands for a slab of water. A voxel read from a file
stores the top (`lower`) and bottom (`upper`) of each slab, called its
**depth edges**. That is what `depth edges : from depth_bounds` means in
the output above. To see them:

``` r

depth_bounds(january)
#>   depth lower upper
#> 1     0     0    25
#> 2    50    25    75
#> 3   100    75   150
#> 4   200   150   350
#> 5   500   350   650
```

If the file gives the edges,
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
uses those. Ours doesn’t, so
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
puts them halfway between neighbouring levels. The first slab starts at
the surface, and the last one reaches as far below the deepest level as
above it: 150 m each way, so from 350 m to 650 m.

The voxel in “Getting started” doesn’t store depth edges, so `ocean3d`
works out the slabs when it needs them. The last slab then stops at the
deepest level, 500 m. The other slabs are the same.

## Use the voxel with a 3D range

From here, the steps are the same as in “Getting started”. We use the
same species, which lives in a rectangle, down to 600 m or the seafloor:

``` r

poly <- terra::vect("POLYGON ((4 2, 16 2, 16 18, 4 18, 4 2))",
                    crs = "EPSG:4326")

seafloor <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                        ymin = 0, ymax = 20, crs = "EPSG:4326")
terra::values(seafloor) <- rep(seq(20, 900, length.out = 20), each = 20)
```

The seafloor covers a larger area than the voxel, so we put it on the
voxel’s grid. `january[[1]]` is the voxel’s first layer:

``` r

seafloor <- terra::project(seafloor, january[[1]])

range_env <- vect_to_envelope(poly, january[[1]], depth_min = 0,
                              depth_max = list(600, seafloor))
```

Now keep the temperatures inside the 3D range, and summarise them:

``` r

in_range <- terra::mask(january, range_env)

summarise_3d(in_range, statistic = c("mean", "min", "max"))
#>         time     mean min max   n
#> 1 2020-01-15 14.42577 6.4  25 876
```

The mean is 14.4 °C, but “Getting started” gives 15.8 °C for the same
temperatures and the same species. Only the last slab differs. It is 300
m thick here and 150 m there, and
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
weights each value by its volume of water, so the cold 500 m level
counts for twice as much. The minimum and maximum are the same, because
they don’t use weights.

Neither mean is exact. The species lives down to 600 m, but the slabs
stop at 500 m in “Getting started” and at 650 m here. The true mean of
these made-up temperatures is about 15.3 °C. Before you compare results
from different datasets, check their depth edges with
[`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md).

If you use
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
as in Step 4.3 of “Getting started”, give it these edges too:
`depth_bounds = depth_bounds(january)`. Without them, it works out its
own slabs, which can differ from the file’s.

## Next steps

- [Part 4: Finding the depths where conditions are
  suitable](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/suitable-depths.md):
  where the water is above 20 °C, for example, and how much of a fishery
  is there.
- [Working with World Ocean Atlas
  data](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/working-with-woa.html):
  the same steps with real files, from the download onwards.

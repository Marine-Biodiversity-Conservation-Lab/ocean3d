# A gridded dataset described but not loaded

A `SpatProxy` describes one variable of a netCDF file without reading
its values: where the data are, how they are stored, and each axis in a
fixed form. In terra, "proxy" means the same thing: a `SpatVectorProxy`
describes vector data on disk. Build one with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md).

## Usage

``` r
# S4 method for class 'SpatProxy'
crop(x, y, ...)

# S4 method for class 'SpatProxy'
crs(x, proj = FALSE, describe = FALSE, parse = FALSE)

# S4 method for class 'SpatProxy'
ext(x, ...)

# S3 method for class 'SpatProxy'
time(x, format = "", ...)

# S4 method for class 'SpatProxy'
time(x, format = "", ...)

# S4 method for class 'SpatProxy'
show(object)
```

## Arguments

- x:

  A `SpatProxy`.

- y:

  For `crop()`: the area to keep, as a
  [terra::SpatExtent](https://rspatial.github.io/terra/reference/SpatExtent-class.html)
  or anything with an extent
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html),
  an sf object, or a
  [SpatVector3D](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVector3D-class.md)
  such as a buffer from
  [`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md)).
  The result keeps the cells whose longitude and latitude ranges overlap
  the area's extent, still without reading values, so
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  then reads only those cells from the file. A polygon is cut to its
  extent; to keep only the cells inside it, mask the voxel with it
  afterwards. An area in another CRS is projected first, and on a
  longitude-latitude grid an extent in the other longitude convention (0
  to 360 or -180 to 180) finds its cells too. An area that crosses the
  edge of the grid's longitudes (the antimeridian on a -180 to 180 grid,
  or 0 degrees on a 0 to 360 grid) is read from both ends of the grid:
  the cropped grid runs on across the edge, for example from 179 to 181
  degrees, so
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  gives one voxel and
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html) with
  the same shape keeps the right cells. A
  [SpatVector3D](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVector3D-class.md)
  across the antimeridian has such an extent (see its `ext()`). A
  `SpatVector3D` with no features has no extent, so `crop()` stops.

- ...:

  Not used.

- proj, describe, parse:

  For `crs()`: as in
  [`terra::crs()`](https://rspatial.github.io/terra/reference/crs.html).

- format:

  For [`time()`](https://rdrr.io/r/stats/time.html): ignored, with a
  warning if set. [`time()`](https://rdrr.io/r/stats/time.html) gives
  full date-times; convert them with
  [`as.Date()`](https://rdrr.io/r/base/as.Date.html) or
  [`format()`](https://rdrr.io/r/base/format.html).

- object:

  A `SpatProxy`.

## Value

`crs()`: the proxy's coordinate reference system, as WKT (Well-Known
Text) by default, or in the form chosen with `proj`, `describe` or
`parse`, as
[`terra::crs()`](https://rspatial.github.io/terra/reference/crs.html)
gives for a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html).
A proxy without a CRS gives `""`.

`ext()`: the grid's horizontal extent as a
[terra::SpatExtent](https://rspatial.github.io/terra/reference/SpatExtent-class.html),
from the outer cell edges, without reading values. When
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
and
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
can read the grid, it matches the extent of the data they read. An axis
with one cell and no bounds has no known width, so the extent has none
along it, as for a point or a line. After `crop()` across the end of the
grid's longitude range, the longitudes continue past it, so the extent
can run past 180 degrees (for example 179 to 181).

[`time()`](https://rdrr.io/r/stats/time.html): the date-time of each
time step, as a `POSIXct` in UTC, in time order, without reading values.
They match the times
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
and
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
set on the steps they read, to the second: terra drops fractions of a
second, which [`time()`](https://rdrr.io/r/stats/time.html) keeps. For a
voxel wrapped with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
they are the voxel's own times in UTC, with a date as midnight. A
one-step climatology, such as a World Ocean Atlas period, and a proxy
without a time axis give one `NA`, as
[`terra::time()`](https://rspatial.github.io/terra/reference/time.html)
gives `NA` for a `SpatRaster` without dates. It is a `POSIXct` in UTC,
so it combines with other proxies' dates.
[`time()`](https://rdrr.io/r/stats/time.html) also works as
[`stats::time()`](https://rdrr.io/r/stats/time.html), so it gives these
dates when terra isn't attached.

## Details

A `SpatProxy` is the core data object of ocean3d (SPEC.md, "Data
model").
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
reads one time step of it into memory as a
[SpatVoxel](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVoxel-class.md),
with the proxy's depths, depth edges, CRS and date.

Like a
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
a proxy has `crs()`, `ext()` and
[`time()`](https://rdrr.io/r/stats/time.html) methods, which describe it
without reading its values.
[`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
and
[`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)
give its depth levels and their edges.

## Slots

- `source`:

  A list with `type` and where the data are: for `"netcdf"`, `path`, the
  full path of the file (a path rather than an open connection, so the
  object can be saved with
  [`base::saveRDS()`](https://rdrr.io/r/base/readRDS.html)); for
  `"series"`, `path`, the files in time order, and `steps`, the number
  of time steps in each; for `"voxel"`, `voxel`, the
  [SpatVoxel](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVoxel-class.md)
  in memory.

- `variable`:

  A list: `name`, `units`, `long_name`, `dims` (the variable's dimension
  names in ncdf4 order), `dim_lengths`, `axis_dims` (the dimension of
  each axis), `singleton_dims` (other dimensions of length 1) and
  `chunksizes` (`NULL` for unchunked storage).

- `axes`:

  A list with one element per axis, `NULL` for an axis the variable
  doesn't have. `lon`, `lat` and `depth` hold `dim`, `centres` and cell
  edges `lower` and `upper`, in storage order, and `edges`: where the
  edges come from (`"bounds"`, `"inferred"`, or `"none"` for a single
  cell without bounds). `depth` is in metres positive down and also has
  `storage` (`"shallow_first"` or `"deep_first"`). `time` holds `dim`,
  `cftime` (a CFtime object, with the file's bounds attached when it has
  them) and `edges` (`"bounds"` or `"none"`). A one-step climatology,
  such as a World Ocean Atlas period, has `climatology = TRUE`, its
  `units` and no `cftime`.

- `crs`:

  The coordinate reference system, as text: an `EPSG:` code for a file
  without a grid mapping, or WKT (Well-Known Text) from the file's grid
  mapping or from a voxel. Read it with `crs()`.

## Slots are internal

The slots are described here for people working on the package, and can
change without notice. In your own code, use `crs()`, `ext()`,
[`time()`](https://rdrr.io/r/stats/time.html),
[`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
and
[`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)
instead of reading slots with `@`.

## See also

[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)

## Examples

``` r
p <- as_proxy(system.file("extdata", "example_3d.nc", package = "ocean3d"))
p
#> class      : SpatProxy
#> source     : example_3d.nc
#> variable   : temp (degrees_C)
#> dimensions : 2 x 2 x 3 x 3 (lon x lat x depth x time)
#> lon        : 0 to 1, 2 cells, edges inferred
#> lat        : 40 to 41, 2 cells, edges inferred
#> depth      : 0 to 100 m, 3 levels, shallow first, edges inferred
#> time       : 2020-01-01 to 2020-01-06, 3 steps, standard calendar, no bounds
#> crs        : EPSG:4326

# The CRS, area and time steps, without reading any values.
terra::crs(p, describe = TRUE)
#>     name authority code  area             extent
#> 1 WGS 84      EPSG 4326 World -180, 180, -90, 90
terra::ext(p)
#> SpatExtent : -0.5, 1.5, 39.5, 41.5 (xmin, xmax, ymin, ymax)
terra::time(p)
#> [1] "2020-01-01 UTC" "2020-01-03 UTC" "2020-01-06 UTC"

# crop() keeps an area, here one cell, still without reading values.
terra::ext(terra::crop(p, terra::ext(-0.5, 0.5, 39.5, 40.5)))
#> SpatExtent : -0.5, 0.5, 39.5, 40.5 (xmin, xmax, ymin, ymax)
```

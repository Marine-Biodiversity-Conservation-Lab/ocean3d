# Changelog

## ocean3d (development version)

### Breaking changes

`create_study_raster()` is removed
([\#196](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/196)),
since
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
already builds an empty grid from an extent. To get the same grid,
project the layer to the grid’s CRS and pass its extent to
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html).
The extent must be in the grid’s CRS:
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
doesn’t project it.

``` r

# Before
grid <- create_study_raster(list(area), res = 1000, crs = laea)
# Now: `area` is a SpatVector or SpatRaster. Convert an sf or sfc object
# with terra::vect() first.
grid <- area |>
  terra::project(laea) |>
  terra::ext() |>
  terra::rast(res = 1000, crs = laea)
```

The old defaults were `res = 0.01` and `crs = "EPSG:4326"`. Pass them to
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
if you relied on them: without `res`, it makes a 10 x 10 grid.

For several layers, combine their projected extents first.
[`terra::union()`](https://rspatial.github.io/terra/reference/union.html)
takes two extents at a time, so use
[`Reduce()`](https://rdrr.io/r/base/funprog.html):

``` r

grid <- layers |>
  lapply(function(x) terra::ext(terra::project(x, crs))) |>
  Reduce(f = terra::union) |>
  terra::rast(res = res, crs = crs)
```

Pass the extent, not the vector. Given an extent,
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
adjusts the cell size slightly so whole cells cover the area, as
`create_study_raster()` did. Given a vector, it keeps the cell size
exact and moves the eastern and northern edges to fit whole cells, so
the grid can stop short of the area or run past it.

[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
now stops with an error when a variable’s `grid_mapping` attribute can’t
be read
([\#137](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/137)).
Before, it recorded EPSG:4326 without a warning. It stops when:

- `grid_mapping` names a variable the file doesn’t have. A common way to
  get such a file is to save one variable with xarray
  (`ds[["temp"]].to_netcdf()`), which keeps `grid_mapping = "crs"` but
  drops the `crs` variable.
- `grid_mapping` uses the extended form of the CF (Climate and Forecast)
  conventions, such as `"crs: lat lon"`, which isn’t supported.

[`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md),
[`extract_to_buffer()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_buffer.md)
and
[`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md)
call
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
on each netCDF file, so they stop on the same files. To read such a
file, set `grid_mapping` to the name of the mapping variable (for
example with NCO’s `ncatted`), or delete it if the grid is plain WGS84
longitude and latitude. For a remote file such as an OPeNDAP URL,
download a copy first (for example with `nccopy <url> local.nc` or
`curl`) and fix that.

In grouped netCDF-4 files, the names in `bounds`, `coordinates` and
`grid_mapping` now resolve from the variable’s own group up to the root,
and absolute paths such as `bounds = "/lon_bnds"` are read. A bounds
variable in the coordinate’s own group is now used before a root
variable of the same name; before, the root one was.

[`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md)
is now a shortcut for
[`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md),
[`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
and
[`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html)
([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).
With the new `horizontal_radius_km` and `depth_radius_m`, it gives the
mean in a buffer around each sample, with
[`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md),
[`crop()`](https://rspatial.github.io/terra/reference/crop.html),
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
(or [`rast()`](https://rspatial.github.io/terra/reference/rast.html)),
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) and
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md).
It samples the tracks as
[`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
does and returns two data frames: `samples`, one row per sample with its
value, and `summary`, one row per track with each statistic and `n`, the
number of samples with a value. What changes:

- **Smaller output.** `settings` is gone. `samples` keeps `track_id`,
  `sample_id`, the position, depth and date, `distance_km`,
  `support_km`, `support_seconds`, `is_interpolated` and the value; the
  vertex table’s other columns, `source_row`, the segment columns and
  the `_match_info` records are gone. `summary` keeps `track_id`, the
  statistics and `n`; the coverage, status and count columns are gone.
  To see which time step and depth level each sample was matched to,
  call
  [`extract()`](https://rspatial.github.io/terra/reference/extract.html)
  on `as_proxy(nc)` with the samples from
  [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md).
  Longitudes in `samples` run from -180 to 180, also at the vertices.
- **Samples without a value are left out of the summaries.** Before,
  they stayed in the summary’s denominator, and a track with a smaller
  share of samples with a value than `min_valid_fraction` got `NA`. Now
  the summaries use the samples with a value, and `n` counts them. One
  warning counts the samples that get `NA`, by reason.
- **Weights.** A track whose samples all have zero weight, such as a
  stationary track with distance weights, now gets equal weights instead
  of `NA`. Duration weights without a date at every vertex are now an
  error.
- **Depth and time are always interpolated** between vertices, as
  [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
  does.
- **Arguments removed or renamed.** What to do instead:
  - `statistics`: renamed `statistic`, as in
    [`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md),
    one or more of `"mean"`, `"sd"`, `"min"` and `"max"`. `"se"` has no
    replacement: neighbouring samples are usually correlated, so a
    standard error that treats them as independent is too small; use
    `"sd"` and `n`. `statistics = NULL` is gone; the summary is always
    returned.
  - `min_valid_fraction`: filter on `n`, or compare it with the number
    of samples of each track.
  - `interpolate_depth` and `interpolate_time`: no longer needed.
  - `time_step_seconds`: use `time_step` with `time_unit = "seconds"`.
  - `sampling = "cells"`: no replacement yet; one sample per grid cell
    is planned for
    [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
    ([\#189](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/189)).
    Use a `spacing_km` smaller than the cells.
  - `land_mask`, `marine_values`, `mask_type`, `mask_domain`,
    `land_policy` and `mask_step_km`: no replacement yet; checking
    whether segments cross land is planned for
    [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
    ([\#189](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/189)).
    Check the samples against a land polygon before summarising them.
  - `max_segment_km` and `max_gap_hours`: check the vertex table before
    the call, and split long gaps into separate tracks with `track_col`.
  - `method = "all"`: call once per method. `method` takes `"nearest"`,
    `"bottom"` and `"surface"` as before, and the new `"nearest_level"`
    (the nearest level, even if it has no value).
  - `time_resolution` and `custom_time_interval`: each sample is matched
    to the nearest time step, or with `time_match = "exact"` to the step
    equal to its time, as in
    [`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md):
    a date by its UTC day, a date-time as an instant.
  - `quiet`, `time_report`, `spatial_report`, `depth_report` and
    `verbose`: no longer needed, because the function prints no reports.
  - `spatial_match` and `max_distance_km`: a sample off the grid gets
    `NA`.
  - `...`: `time_match`, `max_time_diff` and the dimension arguments
    (`lon_dim`, `lat_dim`, `depth_dim`, `time_dim`) are now named
    arguments.
- **One variable on one grid.** `var` is one name, `output_col` one
  column name, and `nc` one file, a series of files on one grid, an open
  connection or a `SpatProxy`. For several variables, call it once per
  variable; a table of files (`file_col`) and files on different grids
  are no longer read together.

[`extract_to_buffer()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_buffer.md)
is now a shortcut for
[`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md),
[`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md),
[`crop()`](https://rspatial.github.io/terra/reference/crop.html),
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
(or [`rast()`](https://rspatial.github.io/terra/reference/rast.html) for
a variable without depth),
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) and
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).
It returns `data` with the statistic, named after the variable or
`output_col`, and a new `<output>_n` column with the number of values it
is built on. What changes:

- **Whole cells, levels and steps.** A cell the circle touches, a level
  whose slab of water overlaps the depth window, and a time step inside
  the window count in full, weighted by the volume of the cell and level
  (its area for a variable without depth). Before, each counted with the
  share of it inside the buffer, so means near the buffer’s edges shift.
- **Time windows pool their steps.** Every value of every step inside
  the window goes into one statistic, each with its own weight; before,
  each step was weighted by the share of its time interval inside the
  window. Windows are in days, hours, minutes or seconds; `"months"` and
  `"years"` are gone.
- **No depth window.** `method` still picks one level per cell, now with
  the point rules of
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html):
  `"nearest"` (the default, the level nearest the observation’s depth
  that has a value), `"bottom"` or `"surface"` as before, and the new
  `"nearest_level"` (the nearest level, even if it has no value). Each
  cell counts by its area, not by the share of it inside the circle.
- **Arguments removed.** What to do instead:
  - `statistic = "se"`: no replacement. Values in neighbouring cells,
    levels and days are usually correlated, so a standard error that
    treats them as independent is too small; use `"sd"` and
    `<output>_n`.
  - `statistic = "most_similar"` with `target_col`,
    `max_target_difference` and `target_ties`: no replacement yet.
  - `min_valid_fraction`: filter on `<output>_n` to drop summaries built
    on too few values.
  - `lon_cell_radius`, `lat_cell_radius` and `depth_layer_radius`: give
    a radius in km and a depth window in m.
  - `infer_bounds`: cell and depth edges are read from the file’s
    bounds, or placed halfway between centres, as in
    [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md).
  - `spatial_match` and `max_distance_km`: an observation off the grid
    gets `NA`.
  - `time_resolution`: a date without a time is matched by UTC day, a
    date-time by its exact time. On data with several time steps on one
    day, a date alone is now an error: give date-times, or a time window
    of whole days to pool the steps.
  - `return_match_info`:
    [`extract()`](https://rspatial.github.io/terra/reference/extract.html)
    of a `SpatProxy` at the observations gives the time step and level
    each is matched to (`time_step` and `depth_level`). To see the cells
    a buffer takes, write out the steps, as in the buffer article.
  - `id_col`: `data` comes back with all its columns, so join on your
    own ID column.
  - `quiet`: no longer needed, because the function prints no summaries.
  - `file_col`: see the next point.
- **One variable on one grid.** `var` is one name, and `nc` one file, a
  series of files on one grid, an open connection, a `SpatProxy` or a
  `SpatVoxel`. For several variables, call it once per variable; files
  on different grids, or a table of files, are no longer read together.
- Observations that can’t be placed (off the grid, no date on data with
  several time steps, no depth or a negative one where one is needed, or
  no time step in the window or within `max_time_diff`) get `NA`, as
  before, and an `<output>_n` of 0. One warning counts them by reason,
  in place of the report that printed one line per row.

[`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md)
is now a shortcut for
[`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md),
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
and
[`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html)
([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)),
which reads each time step once for all the points at that time. It
keeps table, `sf`, matrix, list and direct input, the `"2d"`,
`"surface"`, `"bottom"` and `"nearest"` methods with their meanings,
`time_match`, `max_time_diff`, the column and dimension arguments and
the output column’s name, and `nc` can now also be a `SpatProxy` from
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md).
On the same file it gives the same values as before, except for a point
exactly on the edge between two cells, which now takes the cell east or
south of the edge. What changes for callers:

- `extract2d()`, `extract3d_surface()`, `extract3d_bottom()` and
  `extract3d_nearest()` are removed. Use
  `extract_to_point(x, nc, method = "2d")`, `method = "surface"`,
  `method = "bottom"` or `method = "nearest"`.
- `extract3d_all()` and `method = "all"` are removed: call
  [`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md)
  once per method.
- `nc` is one file, several files of a series on one grid, or an open
  connection. A table of files (`file_col`) and files on different grids
  are no longer accepted: call once per grid.
- `spatial_match = "nearest"` and `max_distance_km` are removed. A point
  takes the cell that contains it and is `NA` off the grid. For a point
  just off the grid or near the coast, move it first, or summarise the
  values around it with
  [`extract_to_buffer()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_buffer.md).
- `time_resolution` and `custom_time_interval` are removed. A date is
  matched by its UTC day and a date-time as an instant; to match by day,
  give dates. Monthly and yearly label matching is no longer offered:
  for monthly files, the default nearest matching with `max_time_diff`
  of about 31 days takes the nearest monthly step, and `NA` when there
  is none.
- `spatial_report`, `depth_report`, `time_report`, `return_match_info`
  and `verbose` are removed. To see the time step and depth level each
  point took, call
  [`extract()`](https://rspatial.github.io/terra/reference/extract.html)
  on `as_proxy(nc)` with
  [`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md)
  points; it returns them as `time_step` and `depth_level`.
- An output column that already exists in `data` is now an error rather
  than being replaced.
- An observation with a missing date still gives `NA`, now with a
  warning; it used to give none. Text date-times without a time zone are
  read as UTC without the warning they used to give.
- Coordinates that aren’t numeric, such as those of a matrix with a date
  column, are now an error. They used to give `NA` for every
  observation.

[`extract_to_area()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_area.md)
is now a shortcut for
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
[`crop()`](https://rspatial.github.io/terra/reference/crop.html),
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md),
[`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).
It used to return only the layers between the levels nearest to
`min_depth` and `max_depth`. Now it returns every layer, with values
outside the area and the depth band set to `NA`, as
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) does. A
level has values when the band overlaps the depth range of water the
level represents by more than an edge. Those ranges come from the
voxel’s depth edges when it has them (see
[`?depth_bounds`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)),
and otherwise from the new `bounds` argument. On levels 0, 50, 100, 500
and 1000 m:

- A 40-600 m band has values on the 50, 100 and 500 m levels, as before,
  but returns all five layers, with the 0 and 1000 m layers `NA`.
- A 25-75 m band has values on 50 m only; before, the 0 and 50 m layers
  were returned.
- A band that overlaps no level, such as 50-50 m or one below the
  deepest level, gives a warning and no values; before, it returned the
  nearest layer.
- A band whose top is deeper than its bottom is now an error.
- Every cell the area touches is kept, also at its edges; before, cells
  cut by the area’s edge could be lost.

Without `min_depth` and `max_depth`, every level of the area’s cells has
values, as before. Code that counted or named the returned layers should
select the levels with values, for example
`out[[terra::global(out, "notNA")[, 1] > 0]]`. An `area` without a CRS
is now an error; set its CRS first.

[`extract_to_area()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_area.md)
now also takes a `SpatProxy`, and reads only the cells under the area
for the time step given in the new `time` argument; a time window
returns a list of voxels. It also works on voxels whose longitudes run
from 0 to 360.

[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
between `SpatVector3D` polygons and a `SpatVoxel` now put the polygons
on the voxel’s levels with
[`vector3d_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vector3d_to_voxel.md),
one level at a time, instead of as an envelope that was then placed on
the levels
([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).
Results differ only where two polygons cover one cell with a gap between
their depth ranges: the levels in the gap used to count as covered and
now don’t, so an overlap or a mask no longer includes the water between
two depth bands. This holds whether or not the voxel has depth edges.
Between polygons and a `SpatEnvelope`, nothing changes: the polygons
still become an envelope, which fills that gap, because an envelope
holds one depth range per cell. To get the old result with a voxel,
convert the polygons first, for example
`intersect_3d(vector3d_to_envelope(polygons, voxel), voxel, bounds = bounds)`,
and the same for
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html).
`mask(voxel, polygons)` gains a `bounds` argument, as
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
and
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
have, for a voxel without depth edges.

`calc_volume_overlap()` is removed
([\#150](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/150)).
It returned a nine-layer `SpatRaster` that the other 3D functions could
only use as a flat 2D layer, not as the 3D space it described. Intersect
with
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
then measure with
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
which has a new `per_cell` argument: `volume(x, per_cell = TRUE)`
returns a one-layer `SpatRaster` named `volume` with the volume of each
cell in km³, `NA` where `x` is absent. Each layer of the old stack maps
to:

| `calc_volume_overlap(a, b)` layer | Now |
|----|----|
| `depth_min_a`, `depth_max_a` | `a` itself (envelope), or `voxel_to_envelope(a)` (voxel) |
| `depth_min_overlap`, `depth_max_overlap` | `ov <- intersect_3d(a, b)` |
| `volume_a`, `volume_b` | `volume(a, per_cell = TRUE)`, `volume(b, per_cell = TRUE)` |
| `volume_overlap` | `volume(ov, per_cell = TRUE)` |
| `0` where both are present but share no depth | `both <- !is.na(volume(a, per_cell = TRUE)) & !is.na(volume(b, per_cell = TRUE))`, then `terra::ifel(both & is.na(vol_ov), 0, vol_ov)` with `vol_ov <- volume(ov, per_cell = TRUE)` |
| totals | `volume(a)`, `volume(b)`, `volume(ov)` |

Other changes to callers:

- With an envelope and a voxel, `calc_volume_overlap()` reported the
  volume of the envelope after placing it on the voxel’s depth levels.
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  of the envelope uses its own depth limits. To compare it with the
  overlap on the same levels, use
  `volume(envelope_to_voxel(a, depths(b), bounds = bounds, depth_bounds = depth_bounds(b)), bounds = bounds)`.
- Cells with nothing in them are now `NA` everywhere. The old
  `volume_overlap` layer was the one place that used `0`, for cells
  where both domains are present but share no depth; build that `0` from
  the inputs as in the table.
- [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  of a domain with no cells now totals `0`, not `NA`.
- `per_cell` is the second argument of
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
  so a positional `volume(v, "top")` is now an error. Name it:
  `volume(v, bounds = "top")`.
- Pass the same `bounds` to
  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md);
  otherwise the overlap and the input volumes are measured on different
  slabs and don’t add up.

A `SpatVoxel` now stores each layer’s depth in terra’s own per-layer
field,
[`terra::depth()`](https://rspatial.github.io/terra/reference/depth.html),
instead of in its layer names
([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)).
Before, the depth was read from names like `temp_depth=100`, so renaming
a layer broke the voxel. Now the package never reads depths from layer
names:

- Renaming a layer doesn’t change its depth.
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  still names layers `{varname}_depth={value}` when it sets the depths,
  as labels.
- [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  takes the depths from `depths`, or else from the raster’s
  [`terra::depth()`](https://rspatial.github.io/terra/reference/depth.html),
  which terra also sets when it reads a netCDF file. A raster with
  neither is an error, even if its layers are named
  `{variable}_depth={value}`. Before, such names were read as depths.
- [`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
  reads
  [`terra::depth()`](https://rspatial.github.io/terra/reference/depth.html),
  and is an error for a raster without depths. It no longer takes a
  character vector of layer names. To label a per-layer summary such as
  `terra::global(v, ...)`, use `depths(v)`: the summary has one row per
  layer, in layer order.
- Selecting layers (`v[[2:3]]`, `v$name`,
  [`subset()`](https://rspatial.github.io/terra/reference/subset.html))
  and replacing one with `[[<-` keep each layer’s depth through later
  operations. Without the `SpatVoxel` methods for these, terra would
  reset the depths to 0, for example in `v[[2:3]] * 2` or a crop of
  `v[[3]]`.
- [`c()`](https://rdrr.io/r/base/c.html) of voxels keeps each layer’s
  depth. When the layers don’t make a valid voxel, for example two
  layers at the same depth, it returns a plain `SpatRaster`; before, it
  returned an invalid `SpatVoxel`.
- A few terra operations, such as
  [`app()`](https://rspatial.github.io/terra/reference/app.html), drop
  the depths and return a plain `SpatRaster`; the package’s functions
  then stop with an error. Set the depths again with
  `as_voxel(x, depths = ...)`.

Code that set a voxel’s depth through its layer names, or read depths
back from names, should pass `depths` to
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
or set
[`terra::depth()`](https://rspatial.github.io/terra/reference/depth.html),
and read them with
[`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md).
[`terra::writeCDF()`](https://rspatial.github.io/terra/reference/writeCDF.html)
and `saveRDS(terra::wrap(v))` keep the depths. GeoTIFF doesn’t, so a
voxel read back from GeoTIFF needs `depths`. All three return a plain
`SpatRaster`, so re-wrap with
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
after reading.

`woa_load_nc()` is removed
([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)).
It loaded one field of a World Ocean Atlas file as a plain `SpatRaster`.
Read a WOA file like any other netCDF file: describe the field with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
naming its variable (`{code}_{field}`, such as `t_an`; leave out `var`
to list the file’s variables), crop it to your area with
[`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html),
and read it with
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md):

``` r

temp <- as_proxy(woa_download("temperature"), var = "t_an")
v <- as_voxel(terra::crop(temp, study_area))
```

Only the cropped cells are read from the file. The voxel carries WOA’s
own depth bounds, its CRS (EPSG:4326) and no date, since a WOA file is a
climatology for one period. Because it has depth bounds, the `bounds`
argument of
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) and the
other 3D functions doesn’t apply to it. WOA’s bounds are halfway between
its standard levels, so results with the default `bounds = "midpoint"`
don’t change; `bounds = "top"` no longer does anything.
[`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md)’s
help page lists the variable and field codes, and the new article
“Working with World Ocean Atlas data” shows how to read each variable
and statistical field, monthly and seasonal files included.

[`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md)
no longer accepts `"density"`
([\#217](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/217)).
NOAA’s World Ocean Atlas 2023 archive has no density files, so the
download always failed. `woa_download("density")` now stops with an
“Unknown variable” error that lists the variables you can download.
Remove `"density"` from your calls.

`bounds` now defaults to `"midpoint"` instead of `"top"` in
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
([\#138](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/138)).
The slab of water each depth level stands for now runs halfway to the
neighbouring levels. This matches World Ocean Atlas levels and is closer
than `"top"` to Copernicus Marine layers. Under the old default each
level was the top of its slab and the deepest level had no volume.
Results change for voxels that don’t carry their own depth edges (see
`depth_bounds` under New features):

- [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  gives different volumes. For example, levels at 0, 100 and 300 m now
  stand for 0-50, 50-200 and 200-300 m rather than 0-100, 100-300 and
  none.
- [`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
  can place an envelope on different levels, and so can
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html),
  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  when they combine an envelope with a voxel. An envelope from 60 to 70
  m on levels at 0, 100 and 200 m now occupies the 100 m level rather
  than the 0 m one.

Pass `bounds = "top"` to keep the old results.

Point extraction
([`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md),
`extract2d()`, `extract3d_*()`) now checks the grid’s coordinates
instead of assuming one layout
([\#74](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/74)).
Some calls that used to return a value now return `NA` or stop with an
error:

- By default (`spatial_match = "within"`), a point must lie inside a
  grid cell. Points outside the grid, which used to get the value of the
  nearest edge cell, now return `NA`. This includes observations near a
  single-station file that are not at the station itself. Use
  `spatial_match = "nearest"` with `max_distance_km` to accept nearby
  cells.
- Observation depths must be metres, positive downward. Negative depths
  (heights) now stop with an error; convert them, and km or cm depths,
  before extraction.
- Depth coordinates are converted to metres from their units, and the
  `positive` attribute sets their direction. Surface, bottom and nearest
  are chosen by physical depth, whether the coordinate is stored shallow
  to deep or deep to shallow. The depth coordinate must have length
  units, including for `extract3d_surface()` and `extract3d_bottom()`;
  files without them stop with an error. A file with a single depth
  level can be read with `extract2d()`.
- With several files, a temporal tie between sources keeps input order
  under `"within"` matching, and goes to the closer cell centre under
  `"nearest"` matching.

Point, track and buffer extraction now check cell bounds the same way,
and stop with an error when they are bad
([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)):

- Each cell must have a positive width, contain its centre and not
  overlap another cell, and a `bounds` attribute must name a usable
  bounds variable. This applies to longitude and latitude bounds
  everywhere, and to depth and time bounds in buffer extraction.
  Horizontal buffers also reject longitude cells that overlap after
  wrapping around 360°. The error names the file.
- Point and track extraction used to warn and infer longitude and
  latitude edges from the centres. They don’t read time bounds.
- To read a file that now fails, fix its bounds, or remove the
  coordinate’s `bounds` attribute so edges are inferred from the centres
  (for example with NCO: `ncatted -a bounds,lon,d,, file.nc`).

Point and track extraction, and buffer extraction without a depth window
(`depth_radius_m = 0`), used to accept a netCDF depth coordinate stored
out of order (for example 50, 0, 100 m), and rejected only duplicate
depths. They now stop with an error naming the coordinate and the file
unless the depths run shallow to deep or deep to shallow
([\#147](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/147)).
Sort such files along the depth dimension before extraction. The error
for longitude or latitude stored out of order, which already stopped
extraction, now names the coordinate and the file too.

With `return_match_info = TRUE`, the `bounds` entry of the
`<output>_match_info` column from
[`extract_to_buffer()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_buffer.md)
used to label longitude and latitude edges inferred from the centres
`"inferred_regular"` or `"inferred_irregular"`. Both now read
`"inferred_midpoints"`, the label depth and time already use, so the
entry no longer says whether the spacing is regular
([\#147](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/147)).
Code that checks for the old labels should check for
`"inferred_midpoints"`.

[`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
now stops with an error when the envelope would have no cells: no cell
the polygons cover has `depth_max` deeper than `depth_min`. It used to
warn and return an empty envelope, so code that loops over polygons and
drops empty results has to handle the error instead. The message says
how many cells have the limits swapped (or a seafloor above
`depth_min`), equal, or missing
([\#114](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/114)).

[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
and
[`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)
now stop with an error when given a `SpatEnvelope` or `SpatVoxel` whose
layers no longer match its class, for example after a terra operation
changed them
([\#97](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/97)).
They used to use such an object without checking it.
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
could then return a wrong voxel, such as an empty one for an envelope
whose two layers had been swapped.
[`occupied()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/occupied.md),
[`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md),
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
already rejected such objects. Rebuild the object with
[`as_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_envelope.md)
or
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
first.

[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
now stops with an error when `depths` repeats a depth, as
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
does
([\#97](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/97)).
It used to drop the repeats silently. Pass each depth once, for example
with `unique(depths)`.

[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
on a `SpatProxy` now reads the step nearest to a date or date-time in
`time`, as
[`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md)
does
([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).
It used to require an exact match and stop otherwise. For the old
behaviour, pass `time_match = "exact"`; to cap the gap of a nearest
match, pass `max_time_diff` in days (no cap by default).

### New features

- `SpatProxy`,
  [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
  and the functions that take a `SpatProxy`, such as
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md),
  [`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html),
  [`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html)
  and
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
  are now stable, no longer experimental
  ([\#213](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/213)).
  The slots of a `SpatProxy` are internal and can still change. Read its
  CRS, extent, times and depths with
  [`crs()`](https://rspatial.github.io/terra/reference/crs.html),
  [`ext()`](https://rspatial.github.io/terra/reference/ext.html),
  [`time()`](https://rspatial.github.io/terra/reference/time.html),
  [`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
  and
  [`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md).

- [`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
  and
  [`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)
  now take a `SpatProxy`, without reading values
  ([\#213](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/213)).
  They return the depth levels, and the top and bottom of each, from
  shallow to deep, the same as for a voxel read from the proxy. For a
  variable without depth,
  [`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
  stops with an error and
  [`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)
  returns `NULL`.

- [`terra::crs()`](https://rspatial.github.io/terra/reference/crs.html),
  [`terra::ext()`](https://rspatial.github.io/terra/reference/ext.html)
  and
  [`terra::time()`](https://rspatial.github.io/terra/reference/time.html)
  now work on a `SpatProxy` as on a `SpatRaster`, without reading values
  ([\#193](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/193)).
  [`crs()`](https://rspatial.github.io/terra/reference/crs.html) gives
  the coordinate reference system (CRS) as WKT (Well-Known Text) by
  default.
  [`ext()`](https://rspatial.github.io/terra/reference/ext.html) gives
  the extent of the grid’s outer cell edges.
  [`time()`](https://rspatial.github.io/terra/reference/time.html) gives
  the date-time of each step in UTC, or one `NA` for a one-step
  climatology or a variable without time (terra also gives `NA` for a
  `SpatRaster` without dates), and ignores terra’s `format` argument
  with a warning.
  [`time()`](https://rspatial.github.io/terra/reference/time.html) also
  works as [`stats::time()`](https://rdrr.io/r/stats/time.html), without
  terra attached. Before,
  [`crs()`](https://rspatial.github.io/terra/reference/crs.html) and
  [`ext()`](https://rspatial.github.io/terra/reference/ext.html) stopped
  with an error, and
  [`time()`](https://rspatial.github.io/terra/reference/time.html)
  returned 1 whatever the file held.

- `summarise_3d(x, by = "all")` summarises every value of every voxel in
  a list in one row, such as all the time steps of a time window, each
  value keeping its own weight
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).

- [`terra::extract()`](https://rspatial.github.io/terra/reference/extract.html)
  on a `SpatProxy` reads the values at many `SpatVector3D` points at
  once
  ([\#163](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/163)).
  It gives the same values as calling
  [`crop()`](https://rspatial.github.io/terra/reference/crop.html),
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
  for each point, and takes `method` for the depth level as
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html) does.
  The result has one row per point: `feature_id`, `value`, and the
  `time_step` and `depth_level` used. With `bind = TRUE`, as in terra,
  it returns the points themselves with `value`, `time_step` and
  `depth_level` added to their columns. Points far apart, or more than
  `ocean3d.max_read_mb` would allow, are read in groups of nearby
  points.

- [`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)
  reads time steps of a `SpatProxy` as plain `SpatRaster`s
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)),
  for variables without depth such as sea-surface temperature. Each step
  is one layer named after the variable, with its date in
  [`terra::time()`](https://rspatial.github.io/terra/reference/time.html).
  `time` works as in
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md);
  a window or a shape gives a list. A variable with depth stops with an
  error that points to
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md),
  so each kind of variable has one reader.

- [`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
  also takes a one-layer `SpatRaster`, or a list of them, and weights
  each cell by its area
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).

- [`mask()`](https://rspatial.github.io/terra/reference/mask.html) of a
  `SpatVoxel` by `SpatVector3D` points takes a `method` that sets the
  depth level each point keeps
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)).
  `"nearest"`, `"bottom"` and `"surface"` mean what they mean in
  [`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md):

  - `"nearest"` (default): the level nearest the point’s depth, skipping
    levels without a value in the point’s cell.
  - `"nearest_level"`: the level nearest the point’s depth, even if it
    has no value.
  - `"bottom"`: the deepest level that has a value.
  - `"surface"`: the shallowest level.

  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  don’t read values, so points there take the level nearest their depth
  even if it has no value, as `method = "nearest_level"` does.

- [`vignette("ocean3d")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md),
  “Getting started with ocean3d”, is shorter and follows the build,
  intersect and summarise steps, using
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html) and
  [`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
  ([\#221](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/221)).
  Two of its sections are now separate vignettes, `reading-ocean-data`
  and `suitable-depths`.

- The vignettes are now numbered, Part 1 to Part 5, in the order we
  suggest reading them
  ([\#221](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/221)).

- [`vignette("depth-levels")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/depth-levels.md)
  starts with the default rule for which depth levels count, and has
  figures of the slab of water each level stands for
  ([\#224](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/224)).
  [`vignette("ocean3d")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md)
  shows one of them for a single cell.

- New vignette,
  [`vignette("reading-ocean-data")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md)
  ([\#221](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/221)),
  on reading part of a netCDF file as a voxel with
  [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
  [`crop()`](https://rspatial.github.io/terra/reference/crop.html) and
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md),
  and on how the voxel’s depth edges affect volume-weighted results.

- New vignette,
  [`vignette("suitable-depths")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/suitable-depths.md)
  ([\#223](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/223)),
  on finding the depths where a condition is met, such as water above 20
  °C, with
  [`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md),
  and on how depth slabs and gaps affect the result.

- New vignette,
  [`vignette("workflow-values-in-shapes")`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/workflow-values-in-shapes.md)
  ([\#105](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/105),
  [\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115),
  [\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)),
  on getting environmental values inside points, buffers, tracks and
  areas with the build, intersect and summarise steps. Its track section
  samples a route with
  [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md),
  buffers each sample, and weights the per-buffer results by the length
  of route each sample stands for. Its area section shows a depth range
  bounded by the seafloor, built with
  [`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
  from a bathymetry raster.

- [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  on a `SpatProxy` reads several time steps at once
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)):
  `time` can be a window of two dates or date-times, giving a list of
  voxels, one per step inside it, or a `SpatVector3D` with one feature,
  read at the feature’s time (a point) or over its time interval (a
  polygon), always as a list. On a one-step source, such as a World
  Ocean Atlas climatology, a shape reads that step whatever time it has.

- New
  [`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
  summarises a `SpatVoxel`’s values across all its cells and depth
  levels at once
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)):
  mean, sd, min, max and median. By default each value is weighted by
  the volume of its cell and depth level (`weighting = "volume"`);
  `weighting = "equal"` counts each value once. `x` is one voxel,
  typically `mask(v, shape)` for the values inside a shape, or a list of
  voxels, one per time step. The result has one row per voxel, or one
  per depth level and voxel with `by = "depth"`, and a column `n` with
  the number of values in each row.

- [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  gains `per_level`
  ([\#116](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/116)):
  `volume(v, per_cell = TRUE, per_level = TRUE)` returns a `SpatVoxel`
  with the volume of each cell at each depth level, in km³, `NA` where
  the level is unoccupied. Its layers sum to
  `volume(v, per_cell = TRUE)`.

- Printing a `SpatVoxel` or `SpatEnvelope` now shows its class and its
  3D information
  ([\#61](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/61)).
  For a voxel: the depth levels, whether it carries depth edges, and its
  time. For an envelope: the depth range and how many cells it occupies.
  terra’s description of the grid follows. Before, both printed as a
  plain `SpatRaster`.

- [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
  take `SpatVector3D` points
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).
  A point covers one cell and one depth level. With a voxel, the result
  is a presence voxel marking, for each point, the cell that holds it
  and the level nearest its depth (ties go to the shallower level). With
  an envelope, it is an envelope over the cells where a point’s depth
  lies within the interval, running from the shallowest to the deepest
  such point (a lone point has zero thickness). With polygons, each
  point inside a polygon’s outline, depth range and time interval gives
  one point, with `feature_id_x` and `feature_id_y` naming the pair.
  `mask(voxel, points)` keeps the value at each point’s cell and level.
  Lines are still an error; the message refers to
  [`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md).

- [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  measures a `SpatProxy` through time
  ([\#159](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/159)):
  one row per time step, with the step’s date and its volume in km³, or
  with `per_cell = TRUE` one layer per step. Pass `fun` to count only
  some values as occupied, as in
  [`occupied()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/occupied.md).
  A step larger than the read budget (option `ocean3d.max_read_mb`, 1024
  MB by default) is read in groups of depth layers, so memory use is the
  size of one step or one group, not the dataset.

- New arguments `spatial_match`, `max_distance_km`, `spatial_report` and
  `depth_report`. Longitudes match across the 0-360 and -180-180
  conventions and across the antimeridian.

- Missing outputs are explained once, under the report for their cause
  (spatial, depth or time), with repeated reasons grouped by file. The
  time report now also explains outputs that are missing because no
  observation date was supplied for a file with a time dimension.

- New class `SpatProxy`, built with
  [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
  describes one variable of gridded data without reading its values
  ([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)):
  its axes, chunk sizes and coordinate reference system (CRS). Depth is
  in metres positive down with each level’s edges, and time is a CFtime
  object. The data can be:

  - one netCDF file;
  - a series of netCDF files, such as one per day, put in time order and
    joined into one time axis. The files must hold the same variable on
    the same grid and depths, and their time steps must not repeat or
    overlap;
  - a `SpatVoxel` already in memory, as one time step. Its time must be
    a date or a date-time.

  A climatology with one time step, such as a World Ocean Atlas file, is
  read without a date.
  [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
  stops with an error if a time axis isn’t strictly increasing or is a
  climatology with more than one step.

- `as_voxel(proxy, time = ...)` reads one time step of a `SpatProxy`
  into a `SpatVoxel`
  ([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)),
  chosen by step number or date. The voxel’s extent comes from the cell
  edges, its CRS is always set, its depths and depth edges come from the
  proxy, and its date is in
  [`terra::time()`](https://rspatial.github.io/terra/reference/time.html).
  For a file without depth bounds, the depth edges are halfway between
  levels, so the voxel’s `bounds` argument doesn’t apply. Grids that are
  regular apart from rounding in the stored coordinates are treated as
  regular; other irregular grids stop with an error.

- [`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html)
  of a `SpatProxy` keeps the cells that overlap an area (an extent,
  raster, vector or sf object), still without reading values, so
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  then reads only those cells from the file
  ([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)).
  An area in another CRS is projected first, and an extent in the other
  longitude convention (0 to 360 or -180 to 180) finds its cells. An
  area that crosses the edge of the grid’s longitudes, such as the
  antimeridian of a -180 to 180 grid, is read from both ends of the
  grid, for files, series and voxels in memory: the cropped grid runs on
  across the edge (for example 179 to 181 degrees), so
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  gives one voxel
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- New class `SpatVector3D` for 3D points, lines and polygons, built with
  [`as_vector3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_vector3d.md)
  from a table, sf object or
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Points and lines have a depth (positive metres down) and an optional
  time at each vertex (for sf lines, depth is minus Z and time is M).
  Polygons have a depth range, `depth_min` to `depth_max`, and an
  optional time interval per feature, such as a protected area from 0 to
  200 m.
  [`geomtype()`](https://rspatial.github.io/terra/reference/geomtype.html)
  reports the type
  ([\#114](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/114)).

- New
  [`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md)
  turns each `SpatVector3D` point or line into a polygon with a depth
  range and an optional time interval, such as a circle of 10 km radius
  from 10 to 60 m deep around a detection at 35 m.
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  on points or lines now suggests it
  ([\#114](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/114)).

- New
  [`sample_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/sample_3d.md)
  turns `SpatVector3D` lines, such as a dive track or a vessel route,
  into points: the vertices, plus points in between when you give
  `spacing_km`, `depth_step_m` or `time_step`. Points in between follow
  the WGS84 geodesic, with depth and time interpolated along each
  segment. The sampling and argument names are those of
  [`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md).
  You can buffer the points with
  [`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md)
  or compare them with a grid with
  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
  ([\#105](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/105)).

- New
  [`vector3d_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vector3d_to_envelope.md)
  puts `SpatVector3D` polygons onto a grid as a `SpatEnvelope`, as
  [`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
  does for 2D polygons. Where polygons overlap, a cell gets the
  shallowest top and deepest bottom of the polygons covering it, so
  polygons from 0 to 50 m and from 200 to 300 m give 0 to 300 m. Cells
  where top equals bottom are dropped, and so are polygon times, with a
  message
  ([\#114](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/114)).

- New
  [`vector3d_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vector3d_to_voxel.md)
  puts `SpatVector3D` polygons onto a voxel’s grid and depth levels as a
  presence `SpatVoxel`, one level at a time, so a depth gap between two
  polygons over one cell stays empty: polygons from 0 to 50 m and from
  200 to 300 m cover the levels in those ranges and not the ones
  between. The slabs come from the voxel’s depth edges, or from `bounds`
  when it has none. Polygons with no thickness cover nothing, and
  polygon times are dropped with a message
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  measures `SpatVector3D` polygons: the sum of each polygon’s area times
  its depth range, in km³. Space where polygons overlap is counted once
  for each polygon, so the total isn’t the volume of their union
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  accept `SpatVector3D` polygons with a `SpatEnvelope` or `SpatVoxel`,
  in either order, and
  [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
  accepts them as the mask. The polygons are first put on the raster’s
  grid, so a depth gap between overlapping polygons over one cell is
  filled in. `mask(voxel, polygons)` keeps the voxel’s values in the
  cells and depth levels the polygons reach. Polygons that miss the grid
  give an empty result, not an error
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  of two sets of `SpatVector3D` polygons gives a polygon for each pair
  whose outlines, depth ranges and time intervals overlap, with columns
  `feature_id_x` and `feature_id_y` naming the pair. Measure the overlap
  with `volume(intersect_3d(x, y))`
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  of two sets of `SpatVector3D` polygons gives, for each polygon of `x`,
  the feature IDs of the polygons of `y` it shares 3D space with, as a
  list named by the IDs of `x`
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- A `SpatVector3D` can be subset by feature with `x[i]`, by position,
  logical vector or feature ID, keeping the IDs and other columns, so a
  loop can take one shape at a time.
  [`terra::ext()`](https://rspatial.github.io/terra/reference/ext.html)
  gives its horizontal extent and
  [`terra::crs()`](https://rspatial.github.io/terra/reference/crs.html)
  its CRS (WGS84 for every `SpatVector3D`), so
  [`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html)
  of a `SpatProxy` takes a `SpatVector3D`, such as a buffer from
  [`buffer_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/buffer_3d.md),
  as the area to read. The extent stays continuous across the
  antimeridian (a line from 179 to -179 degrees has an extent from 179
  to 181), and a polygon around a pole covers every longitude
  ([\#115](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/115)).

- A `SpatVoxel` can carry the top and bottom of the slab of water each
  layer stands for, such as a netCDF file’s depth bounds: pass
  `depth_bounds` to
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  or
  [`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
  and read them with the new
  [`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md).
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
  `calc_volume_overlap()`,
  [`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  and [`mask()`](https://rspatial.github.io/terra/reference/mask.html)
  then use these edges instead of `bounds`. Results that stay a
  `SpatVoxel` keep the edges, including after
  [`c()`](https://rdrr.io/r/base/c.html);
  [`app()`](https://rspatial.github.io/terra/reference/app.html) and
  writing to a file drop them. For such a voxel,
  [`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md)
  gives each cell an envelope from the top of its shallowest selected
  slab to the bottom of its deepest, and the depth limits from
  `calc_volume_overlap()` follow the same rule
  ([\#138](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/138)).

### Bug fixes

- [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
  on a sorted longitude axis with a step of more than 180 degrees, which
  isn’t supported, stopped with an error asking for the file to be
  sorted, or read a two-cell axis such as `0, 200` as a reversed grid in
  the wrong place. It now stops with an error that names the step
  ([\#99](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/99)).
- [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  of two sets of `SpatVector3D` polygons no longer stops with
  “replacement has 2 rows, data has 1” when, with sf’s spherical
  geometry, the only pair that meets shares a polygon and a line. It now
  gives that pair’s polygon, and
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  lists the pair
  ([\#179](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/179)).
- `woa_download(resolution = 5)` looked for the files in a `5deg`
  directory that NCEI doesn’t have, so every 5-degree download failed
  with a “not found” (404) error. It now uses NCEI’s `5.00` directory.
  When the server returns an error,
  [`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md)
  now gives the file size as “unknown size” instead of `0.0 MB`. A file
  already in the cache is then kept: before, it was taken as truncated
  and downloaded again, and if that download failed, the cached file was
  deleted
  ([\#46](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/46)).
- With a `time_step` in months or years,
  [`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md)
  placed each sample one step after the previous one, so a segment
  starting on 31 January got 29 February, then 29 March, and kept the
  29th. Samples now count whole steps from the segment’s start: 29
  February, 31 March, 30 April. Callers of
  [`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md)
  with monthly or yearly steps see sample dates that no longer drift
  after a short month, so their samples and track summaries can change
  ([\#146](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/146),
  [\#105](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/105)).
- [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
  [`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md),
  [`extract_to_buffer()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_buffer.md)
  and
  [`extract_to_track()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_track.md)
  now open remote sources given as a URL, such as OPeNDAP or NCZarr
  addresses. They used to stop with “netCDF file does not exist” for any
  path that was not a local file
  ([\#160](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/160)).
- netCDF time axes are decoded with the CFtime package. Time units that
  used to stop extraction are now read: a trailing `UTC` or `Z`
  (`days since 2020-01-01 UTC`), origins written `2020-1-1`, `00:00:0.0`
  or without seconds, years before 1000 with the `proleptic_gregorian`
  calendar, and a single time step in `months since` units, as in World
  Ocean Atlas files
  ([\#88](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/88)).
  A time axis of several months or years still stops with an error,
  because their length is ambiguous.
- Reference dates before 1582-10-15 on the `standard` and `gregorian`
  calendars are accepted, such as `hours since 1-1-1 00:00:0.0` in older
  NCEP reanalysis files; CFtime counts the Julian days before the
  calendar change. Time steps before 1582-10-15 on these calendars still
  stop with an error.
- Time steps stored as fractional days (for example 10-minute data in
  `days since 1970-01-01`) decode exactly, so exact time matching no
  longer returns `NA` for observations on a file timestamp
  ([\#90](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/90)).
- A file passed as a connection opened with
  `ncdf4::nc_open(readunlim = FALSE)` now gives the same result as its
  path when the time dimension is unlimited
  ([\#92](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/92)).
- Files on calendars other than `standard`, `gregorian` and
  `proleptic_gregorian` (such as `noleap` or `360_day`) still stop, now
  with an error that names the calendar.
- Matching observation dates to long time axes is fast again: 500 dates
  against a 10-year daily file take about 0.35 s, down from about 11 s
  ([\#89](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/89)).
- A time step that appears more than once (for example after joining two
  files that overlap) no longer stops the whole extraction. It is an
  error only when an observation selects it, and the error names the
  file and the timestamp
  ([\#91](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/91)).
- An observation exactly halfway between two time steps takes the one on
  its own UTC day. Midnight date-times, as `readxl::read_excel()`
  returns for Excel dates, used to get the previous day on files stamped
  at noon
  ([\#71](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/71)).
- Files whose time bounds are back to back (one interval ends where the
  next starts, as in monthly means) no longer print CFtime’s “Offsets
  not monotonically increasing” warning in point and buffer extraction.
  Time bounds that don’t contain their time step still stop buffer
  extraction with an error
  ([\#113](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/113)).
- The `axis` and `standard_name` attributes of ordinary dimension
  coordinates are now read when longitude, latitude, depth and time are
  detected in point, buffer and track extraction. Files whose dimension
  names don’t say which axis is which (such as `x` labelled latitude)
  used to be read along the wrong axes without a warning, and an
  `altitude` dimension with `axis = "Z"` stopped with an “Unrecognised
  non-singleton dimension” error unless `depth_dim` was given
  ([\#93](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/93)).
- Curvilinear grids, such as native NEMO output with two-dimensional
  `nav_lon` / `nav_lat` coordinates, now stop with an error when those
  coordinates are identified only by their units (`degrees_east`,
  `degrees_north`). They used to be read with the grid indices as
  longitude and latitude. Regrid such data to a regular
  longitude/latitude grid first
  ([\#93](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/93)).
- [`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md)
  no longer hangs when NOAA’s server doesn’t answer
  ([\#215](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/215)):
  - A cached file is returned within about 5 seconds if the server
    doesn’t give its size, with a message that it wasn’t checked.
    Before, the call could wait for minutes.
  - Files now come from NOAA’s archive
    (<https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/>), because
    the server used before was down. Files already in the cache are
    still used.
  - A download stops with an error if the server can’t be reached within
    15 seconds or sends nothing for 60 seconds. The error gives the
    reason for each file. Slow downloads aren’t cut off.
  - When several files are downloaded at once, a server error page is no
    longer saved as a `.nc` file, and `force = TRUE` replaces complete
    files. Before, it left them as they were.
  - A download is saved only if it is a netCDF file, so a web page such
    as a maintenance notice gives an error instead.
  - A cached file is replaced only once its new copy is complete.
    Before, it was deleted if the download failed.
  - A cached file is downloaded again if it is smaller than on the
    server, even by one byte. Before, differences under 1 MB weren’t
    noticed, and a file larger than on the server was also replaced.
  - Oxygen saturation files are now saved with `o2sat` in place of `O`
    in the name, such as `woa23_all_o2sat00_01.nc`. On disks that ignore
    case (the default on macOS and Windows), the old name was the same
    as that of the dissolved oxygen file, so one could be returned for
    the other. Oxygen saturation files saved under the old name are no
    longer used, and are downloaded again.

### Minor improvements

- [`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
  with several names in `var` now stops with an error that tells you to
  call it once for each variable
  ([\#213](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/213)).
  Before, the error was “the condition has length \> 1”.

- [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  and
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  are faster for two sets of `SpatVector3D` polygons and give the same
  pairs and shapes as before
  ([\#179](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/179)).
  In one run of 2000 buffers against 200 areas,
  [`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
  took 2.6 s instead of 17 minutes with sf’s spherical geometry (the
  default), and 0.4 s instead of 0.7 s with planar geometry
  (`sf::sf_use_s2(FALSE)`).

- [`vect_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vect_to_envelope.md)
  now projects polygons in another CRS onto the CRS of `template`, as
  the 3D query functions do with polygons
  ([\#97](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/97)).
  It used to stop with an error asking for the polygons to be projected
  first. Depth rasters in `depth_min` and `depth_max` must still be on
  the template’s grid, CRS included.

- Functions that take a `SpatEnvelope` check it faster when it is held
  in memory. Envelopes read from a file, or with more than a million
  cells, are checked as before. On 9-cell test grids,
  [`as_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_envelope.md)
  is about 5 times faster,
  [`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md)
  about 2 times,
  [`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
  about 1.6 times and `calc_volume_overlap()` about 1.2 times
  ([\#154](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/154)).

- [`as_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_envelope.md)’s
  depth errors now come from the `SpatEnvelope` validity check, so they
  start with `invalid class "SpatEnvelope" object:` and use its wording:
  “depth_max must be at least depth_min in every cell”, and for negative
  depths “depths are positive metres increasing downward, but
  `depth_min` has negative values; if these are elevations, flip their
  sign first”
  ([\#154](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/154)).

### Dependencies

- CFtime (\>= 1.7.3) is now imported, for decoding CF time units.
- curl 4.3.3 or later is now needed, for
  [`woa_download()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_download.md).

## ocean3d 0.1.1.9009

Housekeeping release addressing `goodpractice` checks
([\#58](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/58)).
Apart from the changes below, behaviour is unchanged.

### Bug fixes

- Point extraction functions
  ([`extract_to_point()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_point.md),
  `extract2d()`, `extract3d_*()`) no longer drop netCDF sources when
  `nc` is a list that contains a data frame of file paths; previously
  the data frame replaced every source listed before it. A vector of
  paths inside a list is now accepted too.

### Minor improvements

- `dplyr` and `gfwr` move from `Imports` to `Suggests`; no package code
  uses them, so installing ocean3d no longer pulls them in.

## ocean3d 0.1.1.9008

The `copernicus_*` family is withdrawn for now. It is not abandoned: the
code is preserved on the `feat/7-copernicus` branch and in the history
of this one, and it will return once it is properly covered by tests
([\#50](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/50)).

### Breaking changes

- `copernicus_setup()`, `copernicus_login()`, `copernicus_status()`,
  `copernicus_load()`, `copernicus_summarise()`,
  `copernicus_cache_dir()` and `copernicus_cache_clear()` are removed.
  Code calling them should pin to 0.1.1.9007 or use the
  `feat/7-copernicus` branch.
- `ecmwfr` and `jsonlite` are dropped from `Imports`, and `reticulate`
  and `rstudioapi` from `Suggests`; they were only ever used by the
  Copernicus backends. `here` moves out of `Imports` but stays in
  `Suggests`, where the vignette articles still use it.

## ocean3d 0.1.1.9007

The package is renamed from `sharkabc3d` to `ocean3d`, to reflect that
the 3D workflows apply to any marine taxon or spatial layer, not just
sharks and rays.

### Breaking changes

- [`library(sharkabc3d)`](https://rdrr.io/r/base/library.html) becomes
  [`library(ocean3d)`](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d).
  No function names, arguments or class names changed — only the package
  name.
- The WOA download cache moves with the package name, from
  `tools::R_user_dir("sharkabc3d", "cache")/woa` to
  `tools::R_user_dir("ocean3d", "cache")/woa`. Previously downloaded WOA
  files are not found at the new location; either re-download them or
  move the old `woa` directory across.
  [`woa_cache_dir()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_cache_dir.md)
  reports the new path.
- Package `Title` and `Description` are broadened from “Shark and Ray
  Abiotic Covariates in 3 Dimensions” to “Three-Dimensional Marine
  Spatial Analysis”.
- The repository and pkgdown site move to
  `Marine-Biodiversity-Conservation-Lab/ocean3d`; GitHub redirects the
  old URLs, but `devtools::install_github()` calls should be updated.

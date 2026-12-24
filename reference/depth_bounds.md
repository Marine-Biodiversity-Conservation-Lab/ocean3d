# Depth edges of a voxel's layers or a proxy's levels

Read the top and bottom depth of the slab of water that each layer of a
voxel, or each depth level of a proxy, stands for.

## Usage

``` r
depth_bounds(x)
```

## Arguments

- x:

  A
  [SpatVoxel](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVoxel-class.md)
  or a
  [SpatProxy](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatProxy-class.md).

## Value

A data frame with one row per layer or level of `x`, shallow to deep:
`depth`, and `lower` and `upper`, the top and bottom of its slab, in
metres positive down. `NULL` when a voxel, or the voxel in memory that a
proxy describes, doesn't carry edges for every layer, or when a proxy
has no depth axis or a single level without bounds. The data frame can
be passed back as `depth_bounds` to
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
or
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md).

## Details

- **A
  [SpatVoxel](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatVoxel-class.md)**
  gives the edges it carries. Set them with the `depth_bounds` argument
  of
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  or
  [`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
  for example from a netCDF file's depth bounds.

- **A
  [SpatProxy](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/SpatProxy-class.md)**
  gives the same edges as the voxel
  [`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
  reads from it, without reading values: the file's depth bounds, or
  edges halfway between levels when the file has none. For netCDF files,
  print the proxy to see which: "edges from bounds" or "edges inferred".
  A proxy of a voxel in memory gives that voxel's own edges, or `NULL`
  if it doesn't carry them.

[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md),
[`voxel_to_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/voxel_to_envelope.md),
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
and [`mask()`](https://rspatial.github.io/terra/reference/mask.html) use
these edges before their `bounds` argument. A voxel without edges, or
with edges for only some of its layers (for example after
[`c()`](https://rdrr.io/r/base/c.html) with a voxel that has none),
gives `NULL`, and those functions work the edges out from the depths
with `bounds` instead.

## See also

[`depths()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depths.md)
for the layer depths;
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
to set the edges.

## Examples

``` r
r <- terra::rast(nrows = 1, ncols = 1, nlyrs = 3, vals = 1)
v <- as_voxel(r, depths = c(0.5, 1.5, 3),
              depth_bounds = cbind(c(0, 1, 2), c(1, 2, 4)))
depth_bounds(v)
#>   depth lower upper
#> 1   0.5     0     1
#> 2   1.5     1     2
#> 3   3.0     2     4

# A layer subset gives the edges of the layers it kept.
depth_bounds(v[[2:3]])
#>   depth lower upper
#> 1   1.5     1     2
#> 2   3.0     2     4

# A voxel without edges gives NULL, so `bounds` applies.
depth_bounds(as_voxel(r, depths = c(0.5, 1.5, 3)))
#> NULL

# The slabs of a netCDF file's depth levels, before reading any values.
p <- as_proxy(system.file("extdata", "example_3d.nc", package = "ocean3d"))
depth_bounds(p)
#>   depth lower upper
#> 1     0     0    25
#> 2    50    25    75
#> 3   100    75   125
```

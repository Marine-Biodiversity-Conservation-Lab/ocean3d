# Part 2: Understanding depth levels

Ocean data gives values at a fixed set of depths, called **depth
levels**, such as 0, 50, 100, 200 and 500 m. A species’ depth range
rarely starts and ends exactly at those levels, so `ocean3d` needs a
rule for which levels count as inside it.

Each depth level stands for a layer of water, which we call a **slab**.
The rule is: **a level counts if the depth range reaches into any part
of its slab.**

This vignette shows how the rule works, and then how to change where the
slabs start and end. Most analyses only need the rule.

We use a map with a single grid cell, so that the results are short:

``` r

library(ocean3d)

cell <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 1,
                    ymin = 0, ymax = 1, vals = 1)
```

## A depth level stands for a slab, not a knife edge

By default, the slabs meet halfway between neighbouring levels. The 200
m level is between 100 m and 500 m, so its slab runs from 150 m to 350
m.

Take a species that lives from the surface down to 159 m, as in one cell
in Step 4.2 of [Getting started with
ocean3d](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/ocean3d.md).
[`as_envelope()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_envelope.md)
stores its depth range, and
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
finds the levels that count:

``` r

levels <- c(0, 50, 100, 200, 500)

species <- as_envelope(cell, depth_min = 0, depth_max = 159)
species_levels <- envelope_to_voxel(species, depths = levels)

terra::values(species_levels)
#>      presence_depth=0 presence_depth=50 presence_depth=100 presence_depth=200
#> [1,]                1                 1                  1                  1
#>      presence_depth=500
#> [1,]                 NA
```

Each column is a depth level. `1` means that the level counts, and `NA`
that it doesn’t. The 200 m level counts, although the species doesn’t
live as deep as 200 m. Figure 1 shows why:

![The slabs of five depth levels beside a depth range of 0 to 159 m. The
range reaches 9 m into the slab of the 200 m level, so the 0, 50, 100
and 200 m levels count. The 500 m level
doesn't.](depth-levels_files/figure-html/reaches-in-plot-1.png)

*Figure 1. The slab of each depth level, beside the species’ depth range
(orange). Dots mark the depth levels. A level counts if its slab is
blue. The range ends at the dashed line, 9 m into the slab of the 200 m
level, so that level counts.*

The slabs stop at the shallowest and deepest levels. Here, no slab
covers the water below 500 m.

## Touching is not overlapping

A level doesn’t count if the depth range only touches the edge of its
slab. The slab of the 200 m level starts at 150 m, so a species that
lives down to exactly 150 m doesn’t reach into it:

``` r

shallower <- as_envelope(cell, depth_min = 0, depth_max = 150)
shallower_levels <- envelope_to_voxel(shallower, depths = levels)

terra::values(shallower_levels)
#>      presence_depth=0 presence_depth=50 presence_depth=100 presence_depth=200
#> [1,]                1                 1                  1                 NA
#>      presence_depth=500
#> [1,]                 NA
```

![Two depth ranges beside the same slabs. The range of 0 to 150 m ends
where the slab of the 200 m level starts, so that level doesn't count.
The range of 0 to 159 m reaches into the slab, so it
counts.](depth-levels_files/figure-html/touching-plot-1.png)

*Figure 2. Left: the range ends exactly where the slab of the 200 m
level starts, so that level doesn’t count. Right: the range from Figure
1 ends 9 m deeper, so it does.*

The same rule applies when you compare two depth ranges. A species that
lives from 150 m to 300 m only touches the range of 0 to 150 m, so they
don’t overlap.
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md)
returns `FALSE`:

``` r

deeper <- as_envelope(cell, depth_min = 150, depth_max = 300)

terra::values(intersects_3d(shallower, deeper))
#>      intersects
#> [1,]      FALSE
```

## Choosing where each layer starts and ends

The default suits many datasets, but not all. In some, each level is the
top of its layer instead of the middle. The `bounds` argument sets where
the slabs start and end:

- `"midpoint"` (the default) puts the edges halfway between neighbouring
  levels. This matches World Ocean Atlas data. It is close for model
  output such as Copernicus Marine, but leaves out the water above the
  shallowest level and below the deepest.
- `"top"` starts each slab at its level, and ends it at the next one.

This can change which level counts. Take three levels, and a species
that lives between 70 m and 80 m:

``` r

three_levels <- c(0, 100, 200)
narrow <- as_envelope(cell, depth_min = 70, depth_max = 80)

by_midpoint <- envelope_to_voxel(narrow, depths = three_levels)
terra::values(by_midpoint)
#>      presence_depth=0 presence_depth=100 presence_depth=200
#> [1,]               NA                  1                 NA

by_top <- envelope_to_voxel(narrow, depths = three_levels, bounds = "top")
terra::values(by_top)
#>      presence_depth=0 presence_depth=100 presence_depth=200
#> [1,]                1                 NA                 NA
```

With `"midpoint"`, the 0 m level’s slab ends at 50 m, so only the 100 m
level counts. With `"top"`, it ends at 100 m, so only the 0 m level does
(see Figure 3, below).

[`terra::mask()`](https://rspatial.github.io/terra/reference/mask.html),
[`intersect_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersect_3d.md),
[`intersects_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/intersects_3d.md),
[`vector3d_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/vector3d_to_voxel.md),
[`extract_to_area()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/extract_to_area.md),
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md)
and
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md)
also have a `bounds` argument. Use the same value in every step of an
analysis.
[`?envelope_to_voxel`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
gives the full rule.

## A dataset’s own edges: `depth_bounds`

Some datasets give the top and bottom of each layer. You can use those
edges instead of `bounds`. Put them in a table with one row for each
level, and pass it as `depth_bounds`:

``` r

edges <- cbind(
  top = c(0, 75, 150),
  bottom = c(75, 150, 250)
)

by_edges <- envelope_to_voxel(narrow, depths = three_levels,
                              depth_bounds = edges)
terra::values(by_edges)
#>      presence_depth=0 presence_depth=100 presence_depth=200
#> [1,]                1                  1                 NA
```

Now two levels count, because the slabs meet at 75 m, inside the
species’ depth range. Figure 3 compares the three options:

![The slabs of the 0, 100 and 200 m levels under three options, beside a
depth range of 70 to 80 m. With midpoint, the 100 m level counts. With
top, the 0 m level counts, and the 200 m level's slab has no thickness,
so it doesn't. With the dataset's own edges, the 0 m and 100 m levels
count.](depth-levels_files/figure-html/edges-plot-1.png)

*Figure 3. The same three depth levels and depth range, with the slab
edges set in three ways, drawn as in Figure 1. With `"top"`, each slab
starts at its level’s dot. The 200 m level has no deeper level to end
at, so its slab has no thickness: it counts only if the range includes
200 m and goes deeper.*

[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md)
also takes `depth_bounds`, and stores the edges in the voxel. The
functions listed above then use the stored edges and ignore `bounds`.
[`envelope_to_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/envelope_to_voxel.md)
takes only the depths, so give it the edges again. To see a voxel’s
edges, use
[`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md):

``` r

depth_bounds(by_edges)
#>   depth lower upper
#> 1     0     0    75
#> 2   100    75   150
#> 3   200   150   250
```

`lower` is the top of each slab, and `upper` the bottom.

**A voxel read from a netCDF file** usually has stored edges too. If the
file doesn’t give them,
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
works them out from the levels. The deepest slab then reaches below the
deepest level, unlike with `"midpoint"`. This can change results that
are weighted by volume, such as a mean from
[`summarise_3d()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/summarise_3d.md).
[Part
3](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md)
shows an example.

## Next steps

- [Part 3: Reading ocean data from a netCDF
  file](https://marine-biodiversity-conservation-lab.github.io/ocean3d/articles/reading-ocean-data.md):
  how to read part of a file as a voxel, and how its slabs can change
  your results.

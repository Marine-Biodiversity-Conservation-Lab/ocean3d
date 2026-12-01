
# ocean3d

<!-- badges: start -->
[![pkgcheck](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/workflows/pkgcheck/badge.svg)](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/actions?query=workflow%3Apkgcheck)
[![R-CMD-check](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/Marine-Biodiversity-Conservation-Lab/ocean3d/graph/badge.svg)](https://app.codecov.io/gh/Marine-Biodiversity-Conservation-Lab/ocean3d)
[![Project Status: WIP – Initial development is in progress, but there has not yet been a stable, usable release suitable for the public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)
<!-- badges: end -->

**ocean3d** is an R package for three-dimensional marine spatial
analysis of species ranges, fisheries, and depth-stratified
oceanographic data. It grew out of work on sharks, rays, and chimaeras,
with the functions generalising to any marine taxon or spatial layer.

The three-dimensional marine environment poses a unique challenge for
spatial analyses. Most conventional GIS workflows represent space as a
two-dimensional plane. This abstraction fails to capture the range of
depths and vertical overlap of marine habitat. Fisheries also operate at
different depths depending on gear type and target species, creating
depth-specific patterns of threat exposure that require analysis in 3D
volume rather than 2D planes to quantify. `ocean3d` provides
documented workflows and reusable functions for:

- extracting values from depth-stratified oceanographic rasters within
  user-defined geographic areas and depth windows;
- characterising the abiotic habitat (e.g., temperature, dissolved
  oxygen) of marine species using IUCN Red List ranges and World Ocean
  Atlas 2023 climatologies;
- calculating three-dimensional overlap between species distributions,
  fisheries effort, and other spatial layers;
- producing depth-aware maps and depth-profile plots of species ranges,
  environmental conditions, and cumulative fishing pressure.

## How it works

Species ranges and other spatial layers are usually stored as 2D maps, but
marine species and activities also occupy a depth range, bounded by the
seafloor. `ocean3d` combines a 2D range, a depth range, bathymetry and
gridded environmental data into one 3D representation, so you can ask, for
example, which temperatures occur within a species' 3D distribution.

![A species' range as a 2D polygon on a bathymetry map (A) and as a 3D distribution between the surface and the seafloor in a vertical cross-section (B). Panel C shows the inputs ocean3d combines: the range polygon, the depth range, bathymetry and temperature at several depths, to find the temperatures within the 3D distribution.](vignettes/figures/Figure1_conceptual3Ddistribution.png)

In order to represent the 3D space in the ocean, we use a stacked-raster approach built on `terra`. We call this the Spatial Voxel Model, with the class `SpatVoxel`. Using this `SpatVoxel`, we can represent any number of spatial phenomena in the ocean, including species distributions, fishing effort, and oceanographic variables. 

`ocean3d` has three representations for 3D geometry:

- A `SpatVector3D` holds points, lines and polygons with depth and time, such
  as tag detections, dive tracks or a protected area from 0 to 200 m. Each
  polygon has a top and a bottom depth. Build one with `as_vector3d()`.
- A `SpatEnvelope` stores one continuous `[depth_min, depth_max]` interval per
  grid cell, bounded by the seafloor. It suits ranges with defined limits in
  area and depth, such as IUCN species ranges and fishery footprints.
- A `SpatVoxel` stores a value at each of a set of depth levels in every cell.
  It suits continuous values, such as temperature or the modelled probability
  of occurrence, and can hold interior gaps and overhangs, because it has a
  value at every depth rather than one depth range.

![The same example as a SpatVector3D, a polygon with a top and bottom surface (A); a SpatEnvelope, its depth_min and depth_max on a grid above the seafloor (B); and a SpatVoxel, presence at depth levels from 50 to 500 m (C). Curved top and bottom surfaces are planned as function surfaces (#117): a SpatVector3D polygon currently has one depth range.](vignettes/figures/Comparison_SpatVector3D_SpatEnvelope_SpatVoxel.png)

*The curved top and bottom surfaces in panel A are planned as function
surfaces (#117, low priority). Today each `SpatVector3D` polygon has one
depth range.*

Functions convert between these representations. `vect_to_envelope()` turns
a species range polygon and its observed depth range into a `SpatEnvelope`
bounded by the seafloor, and `envelope_to_voxel()` places it on the depth
levels of a `SpatVoxel`, as in panels B and C above.

This package includes utilities for working with commonly used datasets in
marine habitat spatial analyses, including IUCN Red List, World Ocean Atlas, 
GEBCO, Copernicus Marine, and Global Fishing Watch. 

## Existing spatial analysis packages and their limitations

Several R packages and other tools handle depth or 3D data, and `ocean3d`
builds on terra, sf, ncdf4 and CFtime. None of the tools below answers 3D
spatial queries on gridded marine data on its own: which cells and depths a
species, fishery or other layer occupies above the seafloor, where two of them
overlap in 3D, and what environmental values fall inside.

| Tool | What it does | Limitations for 3D spatial analysis |
|---|---|---|
| [terra](https://rspatial.github.io/terra/) | Raster and vector analysis. A multi-layer `SpatRaster` can record one depth per layer with `terra::depth()`. | Functions such as `mask()`, `extract()` and `zonal()` treat layers as a stack and don't use their depths. A raster can't store a depth range per cell, and there is no 3D intersect, overlap or volume. In [our trial](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/112), terra read 19 of 29 netCDF test cases correctly, and its errors were silent. |
| [sf](https://r-spatial.github.io/sf/) | Vector geometry and spatial queries (buffers, clips, intersections). | Geometries can carry Z coordinates, but operations such as `st_intersection()`, `st_buffer()` and `st_area()` work in 2D and ignore them. No raster data. |
| [stars](https://r-spatial.github.io/stars/) | Arrays with any number of dimensions (data cubes), including depth and time. | No class for a depth range per cell, and no 3D intersect or volume. In [our trial](https://github.com/Marine-Biodiversity-Conservation-Lab/ocean3d/issues/112), extracting 2 points from a large file through a stars proxy took 198–243 s or tried to allocate 51–56 GB, and slicing a proxy dropped the decoded time. |
| [rgl](https://dmurdoch.github.io/rgl/), [rayshader](https://www.rayshader.com/) | 3D visualisation. | They draw 3D scenes. They don't do spatial queries or calculate volumes. |
| [lidR](https://r-lidar.github.io/lidRbook/), [rTLS](https://github.com/Antguz/rTLS) | 3D point clouds from LiDAR and terrestrial laser scanning. | Built for dense point clouds of land surfaces and vegetation. They don't work on gridded ocean data with depth levels, a seafloor and time. |
| [PostGIS](https://postgis.net/docs/PostGIS_Special_Functions_Index.html#PostGIS_3D_Functions) | 3D functions on vector geometry in a PostgreSQL database. | Its 3D functions are for vector geometry, and its rasters have bands but no depth. Using it means running a database outside R. |

## Installation

You can install the development version of ocean3d from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("Marine-Biodiversity-Conservation-Lab/ocean3d")
```

## Learning resources

New to ocean3d? Watch the recording of the EEA 2026 workshop, which walks through the package and its main workflows:

[![EEA 2026 workshop recording](https://img.youtube.com/vi/KOjN21PWtHk/hqdefault.jpg)](https://www.youtube.com/watch?v=KOjN21PWtHk)

## Function overview

An analysis in `ocean3d` has three steps: **build** 3D objects from your
inputs, **intersect** them with each other or with the data, and
**summarise** the result as volumes, overlaps or statistics. The functions
below are grouped by step (see the [package design in SPEC.md](SPEC.md#package-design-build-intersect-summarise)).

### Which input each function takes

`ocean3d` has one data model. Gridded values, such as temperature by
longitude, latitude, depth and time, are described on disk by a `SpatProxy`
(experimental) and read into memory one time step at a time as a
`SpatVoxel`. Shapes are `SpatVector3D` points, lines or polygons, with exact
outlines, or a `SpatEnvelope`, a shape on a grid:

| | Values | Shape |
|---|---|---|
| **On a grid** | `SpatProxy` (on disk), `SpatVoxel` (one time step in memory) | `SpatEnvelope`, or a presence `SpatVoxel` |
| **Exact outline, not on a grid** | — | `SpatVector3D` |

`as_proxy()` describes a netCDF file (such as a World Ocean Atlas file from
`woa_download()`), a series of files on one grid, or a voxel already in
memory, so files and voxels are read the same way. It reads no values.
Crop it to your area or shape with `terra::crop()`, then read one time step
with `as_voxel()`, or the steps a shape covers with
`as_voxel(proxy, time = shape)`; only the cropped cells are read. For many
`SpatVector3D` points, `terra::extract()` takes the values straight from a
proxy. netCDF files with depth or time are read only through `as_proxy()`;
terra reads 2D netCDF files without time, such as GEBCO bathymetry
(`load_gebco_bathymetry()`).

Use a `SpatEnvelope` for a shape built on a grid, such as a species range
bounded by bathymetry. Use `SpatVector3D` when outlines have to stay exact,
when shapes have their own times, or when overlapping shapes have to stay
separate.

- The build, intersect and volume functions and `mask()` take voxels,
  envelopes and `SpatVector3D` shapes in memory. `volume()` also measures
  each time step of a proxy.
- `extract_to_point()`, `extract_to_buffer()` and `extract_to_track()` take
  netCDF paths, an open connection, a `SpatProxy` or a voxel.
- `extract_to_area()` takes a voxel or a `SpatProxy`.

See the [data model in SPEC.md](SPEC.md#data-model) for how the classes
connect and which shape to use.

### Build: 3D objects

Input: `SpatRaster` layers, tables of points or lines, and polygons (`sf`,
`SpatVector`). Output: `SpatVoxel`, `SpatEnvelope` or `SpatVector3D`.

- `create_study_raster()` — build an empty study-area `SpatRaster`
  covering the combined extent of one or more spatial inputs.
- `as_voxel()` — wrap a multi-depth `SpatRaster` (or a list of
  single-depth ones) as a validated `SpatVoxel`, ordered shallow to deep,
  with each layer's depth in `terra::depth()`. This is how gridded data,
  including netCDF files described with `as_proxy()` or loaded with terra,
  are read into memory as a `SpatVoxel`.
- `as_envelope()` — define a 3D envelope with two rasters, with `depth_min` 
  and `depth_max` corresponding to the minimum and maximum depths present in 
  given cell. 
- `as_vector3d()` — build a `SpatVector3D` of points, lines or polygons
  with depth and time, from a table with one row per vertex or from `sf` or
  `SpatVector` geometry.
- `vect_to_envelope()` — rasterize a single species range or fishery
  footprint onto the study grid and attach per-cell `depth_min` /
  `depth_max`, returning a `SpatEnvelope`. 
- `envelope_to_voxel()` — expand an envelope onto a set of depth levels.
  `profile_flat()` and `profile_equal()` set how a cell's value is spread
  down the levels it occupies.
- `voxel_to_envelope()` — collapse a voxel to the envelope bounding it,
  using a predicate on the cell values. Lossy: interior gaps are filled.
- `occupied()` — turn a voxel of values (e.g. temperature) into a presence
  voxel, using a predicate on the cell values.
- `depths()` — read the depth of each layer of a voxel.

### Intersect: 3D spatial query

Input: `SpatVoxel` or `SpatEnvelope`, compared with another 3D object,
`SpatVector3D` polygons, or a 2D object: a `SpatRaster` footprint or
polygons (`SpatVector`, `sf`). A 2D object restricts the domain
horizontally without restricting the depths. `SpatVector3D` polygons
compared with an envelope are first put on its grid, as
`vector3d_to_envelope()` does. With a voxel, they are put on its depth
levels one level at a time, as `vector3d_to_voxel()` does, so a depth gap
between two polygons over one cell stays empty.

Two sets of `SpatVector3D` polygons can also be compared: `intersect_3d()`
returns the polygons they share in outline, depth and time, and
`intersects_3d()` lists, for each polygon of the first set, the polygons of
the second it shares space with.

- `intersect_3d(x, y)` — the shared 3D space between the two inputs. Returns an envelope with the shared depth interval, a presence voxel, or (for two polygon sets) `SpatVector3D` polygons, depending on inputs.
- `intersects_3d(x, y)` — whether inputs share any 3D space. For rasters,
  cell by cell: `TRUE`, `FALSE` (both present but disjoint, or only one
  present), or `NA` (neither present). For two polygon sets, a list of the
  polygons of `y` each polygon of `x` meets.
- `mask(x, mask)` — `terra::mask()` made depth-aware. Keeps the values of `x` where the mask domain reaches that cell *at that depth*.

### Summarise: 3D volume

Input: `SpatEnvelope`, `SpatVoxel` or `SpatVector3D` polygons. A voxel’s
volume sums the slab each occupied depth level stands for, so interior gaps
cost volume instead of being filled in. A polygon's volume is its area times
its depth range, measured from the outline rather than a grid.

- `volume()` — 3D volume (km³) of a domain, as a total or per cell
  (`per_cell = TRUE`, envelopes and voxels only). Measure an overlap with
  `volume(intersect_3d(a, b))`.

### Summarise: environmental extraction from a `SpatVoxel`

Input: a `SpatVoxel` already loaded with terra.

- `extract_to_area()` — keep the values of a `SpatVoxel`, or of a netCDF
  file described with `as_proxy()`, inside an area polygon and a depth band.
- `mask()` (above) — keep a `SpatVoxel`'s values inside a 3D volume, such as
  a species' range from `vect_to_envelope()`.

See `vignette("ocean3d")` for the full workflow, from a
range polygon through to a vertical profile of the values inside it.

### Summarise: environmental extraction from netCDF files

Input: observations (data frame, tibble, `sf` POINT, matrix, or named list)
and one or more netCDF files (or a `SpatProxy` or voxel). These functions
read only the cells each observation needs, and match time as well as depth.

- `extract_to_point()` — values at observation points, from one netCDF file,
  a series of files on one grid, an open connection or a `SpatProxy`. Each
  point takes the cell that contains it (`NA` outside the grid), the nearest
  time step, and the depth level you set with `method`: `"nearest"` (nearest
  level with a value), `"surface"`, `"bottom"` (deepest level with a value),
  or `"2d"` for a variable without depth. Built on `as_vector3d()`,
  `as_proxy()` and `extract()`, it reads each time step once for all the
  points at that time. Returns the input with the extracted values appended,
  structure preserved.
- `extract_to_buffer()` — summarise values within a geodesic circle ×
  depth window × time window around each observation, weighted by the
  volume of each cell and depth level; a shortcut for `buffer_3d()`,
  `mask()` and `summarise_3d()`.
- `extract_to_track()` — sample points along ordered tracks (e.g. tagging
  data) with `sample_3d()`, take the value at each sample, or the mean in a
  buffer around it, and summarise each track, with each sample weighted by
  the distance or time it stands for.

### Data utilities

These download or load public datasets. The loaders return a plain
`SpatRaster`; wrap it with `as_voxel()` or `as_envelope()` to use it with
the build, intersect and volume functions above. The netCDF extraction
functions take the downloaded files themselves (e.g. from `woa_download()`).

#### IUCN Red List API utilities

Add an IUCN Red List API key to access species-assessment functions.
Sign up and acquire your API key at <https://api.iucnredlist.org/>:

``` r
usethis::edit_r_environ()
# Add the following line to the .Renviron file
# IUCN_REDLIST_KEY="your_iucn_api_key_here"
```
- `fetch_species_assessments()` — query the IUCN Red List API for
  taxonomy, Red List category, and depth limits, by SIS ID, scientific
  name, or comprehensive group code.
- `fill_missing_depths()` — fix swapped upper/lower depth values and
  fill missing values from genus-level means.

#### GEBCO Bathymetry
- `load_gebco_bathymetry()` — load a GEBCO bathymetry NetCDF as a
  `SpatRaster`.

#### World Ocean Atlas 2023 utilities

- `woa_download()` — download WOA 2023 NetCDF files (temperature,
  salinity, dissolved oxygen, oxygen saturation, AOU, nitrate,
  phosphate, silicate, density) at 0.25°, 1°, or 5° resolution, with
  caching. Read a field with `as_proxy(file, var = "t_an")`, crop it, and
  read it with `as_voxel()`; its help page lists the variable and field
  codes.
- `woa_cache_dir()` / `woa_cache_clear()` — manage the persistent WOA
  download cache.

#### Global Fishing Watch (fisheries effort)

- `gfw_effort_to_raster()` — turn the long-format apparent-fishing-hours
  tibble from `gfwr::gfw_ais_fishing_hours()` into a multi-layer
  `SpatRaster`, one layer per gear (or other grouping).
  Extending that into 3D uses the general converters — `as_envelope()` and
  `envelope_to_voxel()` — driven by a gear-to-depth-band lookup. Those
  operating-depth priors are analysis assumptions rather than package data,
  so they live in the `gfw-fishing-effort-3d` article.

## Use of generative AI

Generative AI tools were used to write much of this package. This section
says how, following [rOpenSci's AI policy](https://ropensci.org/blog/2026/02/26/ropensci-ai-policy/).

- **Without AI:** the package grew out of analysis scripts written over
  about three years without AI, for a study of 3D overlap between species
  and fisheries in Bangladesh
  ([thesis](https://ora.ox.ac.uk/objects/uuid:b425c41e-deb4-4bed-917e-dfdaf7b59f78))
  and for extracting environmental variables per species
  ([preprint](https://www.biorxiv.org/content/10.64898/2026.07.16.739000v1)).
  The first version of the package, including the first `SPEC.md`, tests
  and documentation, was written by hand from those scripts.
- **With AI:** since then, most of the code, tests and documentation have
  been written with generative AI tools, mainly Claude Opus 5.5 and OpenAI GPT
  6.1 Sol. AI is also used to review code and to draw some of the figures in
  the documentation.
- **What the authors do:** decide the package design (for example the
  `SpatVoxel` and `SpatEnvelope` classes, the build, intersect and summarise
  steps, and the data model decisions in [SPEC.md](SPEC.md)), decide what
  each issue should do, and review every pull request before it is merged.
- **How contributions are made:** [CONTRIBUTING.md](CONTRIBUTING.md) and
  [AGENTS.md](AGENTS.md) set the rules AI agents follow. Commits and pull
  requests written with an agent name the model in a `Co-Authored-By:`
  trailer.

## Contributing

Contributions are welcome. `ocean3d` is being actively built out from a set
of lab analyses into a general, tested package, and there is plenty of
well-scoped work available. Start with:

- **[CONTRIBUTING.md](CONTRIBUTING.md)** — development setup, data requirements,
  the branching/coordination workflow, and coding conventions.
- **[SPEC.md](SPEC.md)** — the roadmap; every planned function with its priority
  and source. Unchecked items are up for grabs.
- **[Code of Conduct](CODE_OF_CONDUCT.md)**.

New contributors: the "Known rough edges / good first issues" section of
`CONTRIBUTING.md` lists concrete starting points.

## Acknowledgements

Thank you to the people that have inspired and collaborated on this work! 

David Ruiz-García, Rachel Aitchison, Wade VanderWright, Amanda Arnold, Dr. Samm Sherman, Dr. Alifa Haque, Prof Nicholas K. Dulvy.

This work was funded by the Natural Sciences and Engineering Research Council of
Canada grants (RGPIN-2025-03984 and ALLRP 594217-24).

## Citation

Jay H. Matsushiba, David Ruiz-García, Rachel M. Aitchison, Wade J. VanderWright, C. Samantha Sherman, Alifa Bintha Haque, Nicholas K. Dulvy. *ocean3d: An R Package for Three-Dimensional Spatial Analyses of Marine Habitat.*

# Download a WOA NetCDF file (with caching)

Download World Ocean Atlas 2023 NetCDF files from NOAA's NCEI archive,
<https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/>. Files are
cached in
[`woa_cache_dir()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_cache_dir.md)
(or a user-supplied `output_dir`) and not downloaded again unless
`force = TRUE` or the cached file is incomplete.

## Usage

``` r
woa_download(
  variable,
  period = "annual",
  resolution = "0.25",
  decade = NULL,
  output_dir = NULL,
  force = FALSE,
  quiet = FALSE
)
```

## Arguments

- variable:

  Character. One of `"temperature"`, `"salinity"`, `"dissolved_oxygen"`,
  `"oxygen_saturation"`, `"AOU"`, `"nitrate"`, `"phosphate"`,
  `"silicate"`, `"density"`.

- period:

  Character or numeric. `"annual"` (default), `"monthly"` (all 12
  months), `"seasonal"` (4 seasons), or a numeric vector where 0 =
  annual, 1:12 = monthly, 13:16 = seasonal.

- resolution:

  Character or numeric. `"0.25"` (default), `"1"`, or `"5"` degrees.

- decade:

  Character. Decade code (e.g. `"decav"`, `"all"`). Defaults to the
  canonical decade for the variable.

- output_dir:

  Character. Destination directory. Defaults to
  [`woa_cache_dir()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/woa_cache_dir.md).

- force:

  Logical. If `TRUE`, download files again even if they are cached. A
  cached file is replaced only once its new copy is complete. Default
  `FALSE`.

- quiet:

  Logical. Suppress messages and download progress. Default `FALSE`.

## Value

Character vector of paths to downloaded .nc files. The files have NOAA's
names, except that oxygen saturation has `o2sat` in place of `O` (such
as `woa23_all_o2sat00_01.nc`). On disks that ignore case, NOAA's name
would be the same as that of the dissolved oxygen file.

## Details

The first time you use the default cache in an interactive session,
you're asked for permission to save files there. The size of each file
is reported before it is downloaded. A full set of WOA files can be many
gigabytes — supply `output_dir` to direct the cache elsewhere (HPC
scratch, external drive, etc.).

## Incomplete files and failed downloads

Before a cached file is used, its size is compared with the size on the
server. If the cached file is smaller, it is incomplete and is
downloaded again. If the server gives no size within 5 seconds, the
cached file is used without this check, and a message says so (unless
`quiet = TRUE`). If you then can't open it, download it again with
`force = TRUE`.

A download stops with an error if the server can't be reached within 15
seconds or sends nothing for 60 seconds. There is no limit on the total
time, so a large file on a slow connection can finish.

If a download fails, run the same call again, later if the server is
down. Files that finished are kept in the cache. A file that failed
starts again from the beginning. A cached file is replaced only once its
new copy is complete and is a netCDF file, not a web page such as a
maintenance notice. So if a download with `force = TRUE` fails, you can
still use the cached file by calling `woa_download()` without `force`.

Until it is complete, a download has a name ending in `.part`. If R is
closed or crashes during a download, that file stays in the folder. You
can delete it once no other R session is downloading there.

## Reading the files

Describe a downloaded file with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md),
naming the field's variable, then read it with
[`as_voxel()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_voxel.md).
Crop the proxy to your area first with
[`terra::crop()`](https://rspatial.github.io/terra/reference/crop.html),
so that only those cells are read from the file. Each file holds one
variable per statistical field, named `{code}_{field}`, such as `t_an`
for the objectively analyzed temperature. Leave out `var` and
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md)
lists the file's variables.

The variable codes are `t` (temperature), `s` (salinity), `o` (dissolved
oxygen), `O` (oxygen saturation), `A` (AOU), `n` (nitrate), `p`
(phosphate), `i` (silicate) and `I` (density). The field codes are `an`
(objectively analyzed climatology), `mn` (statistical mean), `dd`
(number of observations), `sd` (standard deviation), `se` (standard
error), `oa` (statistical mean minus the objectively analyzed mean),
`ma` (the period's objectively analyzed mean minus the annual one), `gp`
(number of grid squares with a statistical mean within the radius of
influence), `sdo` (objectively analyzed standard deviation) and `sea`
(standard error of the analysis). The article "Working with World Ocean
Atlas data", on the package website, shows each step. See the WOA 2023
Product Documentation:
<https://repository.library.noaa.gov/view/noaa/70581>.

The voxel carries WOA's own depth bounds
([`depth_bounds()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/depth_bounds.md)),
its CRS (EPSG:4326) and no date, since a WOA file is a climatology for
one period. For the same reason, the 12 monthly (or 4 seasonal) files
can't be joined as one series with
[`as_proxy()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/as_proxy.md):
open each file on its own. Because the voxel has depth bounds, the
`bounds` argument of
[`volume()`](https://marine-biodiversity-conservation-lab.github.io/ocean3d/reference/volume.md),
[`mask()`](https://rspatial.github.io/terra/reference/mask.html) and the
other 3D functions doesn't apply to it. WOA's bounds are halfway between
its standard levels, which is what their default, `bounds = "midpoint"`,
gives.

## Examples

``` r
if (FALSE) { # \dontrun{
# Annual temperature climatology at 1-degree resolution, cached in a
# temporary directory so nothing is written to user filespace
tmp <- file.path(tempdir(), "woa")
f <- woa_download("temperature", period = "annual", resolution = "1",
                  output_dir = tmp)

# Describe the objectively analyzed mean without reading it, crop it to a
# study area, and read only that area as a SpatVoxel
temp <- as_proxy(f, var = "t_an")
v <- as_voxel(terra::crop(temp, terra::ext(-20, -10, 30, 40)))
depth_bounds(v)

# All 12 monthly files, downloaded in parallel, into the default cache
monthly <- woa_download("temperature", period = "monthly",
                        resolution = "1")
length(monthly)

# Specific periods: 0 = annual, 1:12 = monthly, 13:16 = seasonal
winter <- woa_download("dissolved_oxygen", period = 13, resolution = "1")

# Other variables use their own canonical decade codes. Note that
# 0.25-degree files are large (~1 GB each for salinity).
sal <- woa_download("salinity", period = "annual", resolution = "0.25")

# Re-download a file that is already cached
f <- woa_download("temperature", period = "annual", resolution = "1",
                  output_dir = tmp, force = TRUE, quiet = TRUE)
} # }
```

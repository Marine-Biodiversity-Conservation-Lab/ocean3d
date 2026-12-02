# CF cases from the data model trial (#112), read with as_proxy() and the
# exported steps (#99). Each row is labelled with its case id in the
# trial's cases.R (dev/data-model-trial/ at commit caf1719; removed from main
# in #199). Cases whose CF feature another test already checks against a
# fixed result aren't repeated here. value_at() builds each row's file with
# make_grid_file() (helper-netcdf-grid.R) on a 2 x 2 grid, unless the row
# gives other longitudes or latitudes; the series test uses the helper's
# default grid. Each row's values identify the cell the case tests, so a
# wrong cell gives a wrong value.

utc <- function(x) as.POSIXct(x, tz = "UTC")

# The value at one point (lon, lat, depth, time) of a file built from `args`.
value_at <- function(args, at, time_match = "exact") {
  # `[<-` keeps NULL entries (an axis left out), which modifyList() drops.
  grid <- list(lon = c(0, 1), lat = c(40, 41))
  grid[names(args)] <- args
  f <- do.call(make_grid_file, grid)
  on.exit(unlink(f))
  point <- utils::modifyList(list(lon = 0, lat = 40, depth = 0), at)
  pts <- as_vector3d(as.data.frame(point),
                     time = if (!is.null(point$time)) "time")
  # Built first, so an error from as_proxy() isn't wrapped by S4 dispatch.
  proxy <- as_proxy(f, var = "temp")
  terra::extract(proxy, pts, time_match = time_match)$value
}

test_that("trial cases read the value at the right cell", {
  # Time rows match exactly, so a time axis decoded off by any amount gives
  # NA. T05 and T14 are the exceptions: they take the nearest step, so they
  # check that the axis can be read, not its exact dates. `values` are in
  # lon, lat, depth, time order.
  by_step <- function(n) rep(seq_len(n), each = 4)
  days <- utc("2020-01-03")
  cases <- list(
    # One dated step is the nearest to any date, however far.
    list(id = "T05 months since 1955, one step (WOA23)",
         args = list(depth = NULL, time = 0, values = by_step(1),
                     time_units = "months since 1955-01-01 00:00:00"),
         at = list(time = days), time_match = "nearest", expected = 1),
    # Monthly means: 1 February is nearer the second month's step. Matching
    # uses the steps, not the time bounds.
    list(id = "T14 monthly means, nearest step",
         args = list(depth = NULL, time = c(15.5, 45), values = by_step(2),
                     time_bounds = matrix(c(0, 31, 31, 60), 2)),
         at = list(time = utc("2020-02-01")), time_match = "nearest",
         expected = 2),
    list(id = "T02 origin at 06:00",
         args = list(depth = NULL, time = c(0, 24, 48), values = by_step(3),
                     time_units = "hours since 2020-01-01 06:00:00"),
         at = list(time = utc("2020-01-02 06:00:00")), expected = 2),
    list(id = "T06 origin with a UTC suffix",
         args = list(depth = NULL, time = c(0, 2, 5), values = by_step(3),
                     time_units = "days since 2020-01-01 UTC"),
         at = list(time = days), expected = 2),
    list(id = "T07 origin with fractional seconds",
         args = list(depth = NULL, time = c(0, 48, 120), values = by_step(3),
                     time_units = "hours since 2020-01-01 00:00:0.0"),
         at = list(time = days), expected = 2),
    list(id = "T08 origin without leading zeros",
         args = list(depth = NULL, time = c(0, 2, 5), values = by_step(3),
                     time_units = "days since 2020-1-1 00:00:00"),
         at = list(time = days), expected = 2),
    list(id = "T09 origin without seconds",
         args = list(depth = NULL, time = c(0, 48, 120), values = by_step(3),
                     time_units = "hours since 2020-01-01 00:00"),
         at = list(time = days), expected = 2),
    list(id = "T10 proleptic_gregorian from year 1",
         args = list(depth = NULL, time = c(737424, 737426, 737429),
                     values = by_step(3), calendar = "proleptic_gregorian",
                     time_units = "days since 0001-01-01 00:00:00"),
         at = list(time = days), expected = 2),
    # Depth: the level nearest the point's depth (SPEC.md, "A point covers
    # one cell and one depth level", #168), even where bounds put the depth
    # in another layer.
    list(id = "D03 elevation axis, positive up",
         args = list(time = NULL, depth = c(0, -50, -100), positive = "up",
                     depth_name = "elevation", values = by_step(3),
                     depth_atts = list(standard_name = "elevation",
                                       axis = "Z")),
         at = list(depth = 60), expected = 2),
    list(id = "D05 altitude axis without `positive`",
         args = list(time = NULL, depth = c(0, -10), depth_name = "altitude",
                     values = by_step(2),
                     depth_atts = list(standard_name = "altitude",
                                       axis = "Z")),
         at = list(depth = 8), expected = 2),
    list(id = "D06 depth bounds, nearest centre",
         args = list(time = NULL, depth = c(5, 55), values = by_step(2),
                     depth_bounds = rbind(c(0, 40), c(40, 100))),
         at = list(depth = 35), expected = 2),
    list(id = "D07 depth with standard_name and axis",
         args = list(time = NULL, depth = c(0, 50, 100), positive = "down",
                     values = by_step(3),
                     depth_atts = list(standard_name = "depth", axis = "Z")),
         at = list(depth = 60), expected = 2),
    # Packing: 1234 stored as a short is 1234 * 0.001 + 20.
    list(id = "V01 short with scale_factor, add_offset and _FillValue",
         args = list(depth = NULL, time = NULL, prec = "short",
                     scale = 0.001, offset = 20,
                     values = c(1234L, NA, 0L, 5L)),
         at = list(), expected = 21.234),
    # Horizontal: H02's value at lon cell i is i in both latitude rows;
    # H07's values are 1, 2 in the northern row and 3, 4 in the southern.
    list(id = "H02 -180 to 180 grid, point at 270",
         args = list(lon = c(-180, -90, 0, 90), depth = NULL, time = NULL,
                     values = 1:4),
         at = list(lon = 270), expected = 2),
    list(id = "H07 latitude stored north to south",
         args = list(lat = c(41, 40), depth = NULL, time = NULL,
                     values = 1:4),
         at = list(lat = 40), expected = 3)
  )
  for (case in cases) {
    expect_identical(value_at(case$args, case$at,
                              case$time_match %||% "exact"),
                     case$expected, label = case$id)
  }
})

test_that("trial cases decided against stop with a clear error", {
  # Each row reads `at` from a file built from `args` and must stop with
  # `class`, its message containing `pattern`.
  cases <- list(
    # An altitude of 10 m is above the surface, so not a depth.
    list(id = "D05 altitude above the surface",
         args = list(time = NULL, depth = c(0, 10), depth_name = "altitude",
                     depth_atts = list(standard_name = "altitude",
                                       axis = "Z")),
         class = "ocean3d_error_depth_values",
         pattern = "must be positive metres increasing downward; got -10"),
    # Longitude axes with steps over 180 degrees aren't supported (#95).
    list(id = "H06 longitude step over 180 degrees",
         args = list(lon = c(0, 200, 300), depth = NULL, time = NULL),
         class = "ocean3d_error_longitude_step",
         pattern = "step of more than 180 degrees"),
    # Unwrapped, every step turns, so these would read as reversed grids.
    list(id = "H06 two cells 200 degrees apart",
         args = list(lon = c(0, 200), depth = NULL, time = NULL),
         class = "ocean3d_error_longitude_step",
         pattern = "step of more than 180 degrees"),
    list(id = "H06 steps of 190 degrees",
         args = list(lon = c(0, 190, 380), depth = NULL, time = NULL),
         class = "ocean3d_error_longitude_step",
         pattern = "step of more than 180 degrees"),
    list(id = "H06 descending, steps of 200 and 100 degrees",
         args = list(lon = c(300, 100, 0), depth = NULL, time = NULL),
         class = "ocean3d_error_longitude_step",
         pattern = "step of more than 180 degrees"),
    # Only regular grids become voxels (SPEC.md, "Builder"); here the
    # bounds, not the centres, make the cells differ in width.
    list(id = "H03 irregular cells from explicit bounds",
         args = list(depth = NULL, time = NULL,
                     lon_bounds = rbind(c(-0.2, 0.2), c(0.2, 1.8))),
         at = list(lon = 0.4),
         class = "ocean3d_error_irregular_grid",
         pattern = "longitude axis isn't regular")
  )
  for (case in cases) {
    expect_error(value_at(case$args, case$at %||% list()), case$pattern,
                 fixed = TRUE, class = case$class, label = case$id)
  }

  # Steps under 180 degrees either side of the antimeridian still read,
  # and so does a sorted axis that crosses the edge of its convention.
  expect_identical(
    value_at(list(lon = c(90, 180, 270), depth = NULL, time = NULL,
                  values = 1:3), list(lon = -90)),
    3
  )
  expect_identical(
    value_at(list(lon = c(179, -179), depth = NULL, time = NULL,
                  values = 1:2), list(lon = -179)),
    2
  )
})

test_that("a series takes each date's step from its own file (#94, #96)", {
  hourly <- "hours since 2020-01-01 00:00:00"
  midnight <- make_grid_file(time = 0, time_units = hourly, values = 11)
  next_day <- make_grid_file(time = 24, time_units = hourly, values = 12)
  static <- make_grid_file(time = NULL, values = 99)
  tile <- make_grid_file(lon = c(10.5, 11.5), time = c(1, 2),
                         time_units = hourly, values = 22)
  on.exit(unlink(c(midnight, next_day, static, tile)), add = TRUE)
  first_value <- function(x, ...) terra::values(as_voxel(x, ...))[[1L]]

  # #94: a file without a time axis can't join a series in either order, so
  # it can't take the place of a dated step.
  for (files in list(c(midnight, static), c(static, midnight))) {
    expect_error(as_proxy(files, var = "temp"), "no dated time axis",
                 class = "ocean3d_error_proxy_series")
  }
  series <- as_proxy(c(next_day, midnight), var = "temp")
  expect_identical(first_value(series, time = utc("2020-01-01 01:00")), 11)
  expect_identical(first_value(series, time = utc("2020-01-01 20:00")), 12)
  expect_error(as_voxel(series, time = utc("2020-01-01 01:00"),
                        time_match = "exact"),
               "No time step matches", class = "ocean3d_error_proxy_time")

  # #96: a tile elsewhere can't join a series, so a file with one step isn't
  # given another file's time steps; `max_time_diff` limits how far its one
  # step may be from the date.
  expect_error(as_proxy(c(midnight, tile), var = "temp"), "different grid",
               class = "ocean3d_error_proxy_series")
  single <- as_proxy(midnight, var = "temp")
  half_past <- utc("2020-01-01 00:30")
  expect_identical(first_value(single, time = half_past), 11)
  expect_error(as_voxel(single, time = half_past, max_time_diff = 0.01),
               "No time step is within 0.01 days",
               class = "ocean3d_error_proxy_time")
})

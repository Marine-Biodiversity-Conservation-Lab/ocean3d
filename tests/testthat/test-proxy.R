# The core object (#113): as_proxy() on synthetic netCDF files built by
# make_grid_file() (helper-netcdf-grid.R).

proxy_of <- function(...) {
  f <- make_grid_file(...)
  on.exit(unlink(f))
  as_proxy(f, var = "temp")
}

proxy_error <- function(...) {
  f <- make_grid_file(...)
  on.exit(unlink(f))
  list(
    file = basename(f),
    error = tryCatch(as_proxy(f), error = identity)
  )
}

# Adds a grid-mapping variable (`crs` by default) with the mapping name and
# WKT given, and sets `temp`'s `grid_mapping` attribute.
add_mapping <- function(f, name = NULL, wkt = NULL, grid_mapping = "crs",
                        mapping = "crs") {
  nc <- ncdf4::nc_open(f, write = TRUE)
  nc <- ncdf4::ncvar_add(nc, ncdf4::ncvar_def(mapping, "", list(),
                                              prec = "integer"))
  ncdf4::nc_close(nc)
  atts <- Filter(Negate(is.null), list(grid_mapping_name = name,
                                       crs_wkt = wkt))
  do.call(set_atts, c(list(f, mapping), atts))
  set_atts(f, "temp", grid_mapping = grid_mapping)
}

test_that("an ordinary lon, lat, depth and time grid is described", {
  f <- make_grid_file()
  on.exit(unlink(f), add = TRUE)
  x <- as_proxy(f)

  expect_s4_class(x, "SpatProxy")
  expect_identical(x@source, list(type = "netcdf", path = normalizePath(f)))
  expect_identical(x@variable$name, "temp")
  expect_identical(x@variable$dims, c("lon", "lat", "depth", "time"))
  expect_identical(x@variable$dim_lengths,
                   c(lon = 3L, lat = 2L, depth = 2L, time = 2L))
  expect_identical(x@crs, "EPSG:4326")

  expect_equal(x@axes$lon$centres, c(0.5, 1.5, 2.5))
  expect_equal(x@axes$lon$lower, c(0, 1, 2))
  expect_identical(x@axes$lon$edges, "inferred")
  expect_equal(x@axes$lat$upper, c(11, 12))
  expect_equal(x@axes$depth$centres, c(5, 15))
  # The surface edge is cut at 0 m.
  expect_equal(x@axes$depth$lower, c(0, 10))
  expect_equal(x@axes$depth$upper, c(10, 20))
  expect_identical(x@axes$depth$storage, "shallow_first")

  time <- x@axes$time$cftime
  expect_s3_class(time, "CFTime")
  expect_identical(time$offsets, c(0, 1))
  expect_identical(time$cal$name, "standard")
})

test_that("explicit bounds are used before inferred edges", {
  x <- proxy_of(
    lon_bounds = rbind(c(0, 1, 2.2), c(1, 2.2, 3)),
    lat_bounds = rbind(c(10, 11), c(11, 12)),
    depth_bounds = rbind(c(0, 8), c(8, 30)),
    time_bounds = rbind(c(-0.5, 0.5), c(0.5, 1.5))
  )

  expect_identical(x@axes$lon$edges, "bounds")
  expect_equal(x@axes$lon$upper, c(1, 2.2, 3))
  expect_identical(x@axes$depth$edges, "bounds")
  expect_equal(x@axes$depth$lower, c(0, 8))
  expect_equal(x@axes$depth$upper, c(8, 30))
  expect_identical(x@axes$time$edges, "bounds")
  expect_equal(x@axes$time$cftime$get_bounds(),
               rbind(c(-0.5, 0.5), c(0.5, 1.5)))

  # Without bounds, the time axis has none: they aren't inferred.
  plain <- proxy_of()
  expect_identical(plain@axes$time$edges, "none")
  expect_null(plain@axes$time$cftime$get_bounds())
})

test_that("depth is metres positive down in its storage order", {
  reversed <- proxy_of(depth = c(15, 5))
  expect_equal(reversed@axes$depth$centres, c(15, 5))
  expect_equal(reversed@axes$depth$lower, c(10, 0))
  expect_identical(reversed@axes$depth$storage, "deep_first")

  centimetres <- proxy_of(depth = c(500, 1500), depth_units = "cm")
  expect_equal(centimetres@axes$depth$centres, c(5, 15))

  heights <- proxy_of(depth = c(-5, -15), positive = "up",
                      depth_bounds = rbind(c(0, -10), c(-10, -20)))
  expect_equal(heights@axes$depth$centres, c(5, 15))
  expect_equal(heights@axes$depth$upper, c(10, 20))
})

test_that("axes as_proxy() can't describe stop with a clear error", {
  # `args` go to make_grid_file(); `bounds_calendar` is then set on the time
  # bounds. Rows without a class check only the message.
  cases <- list(
    list(label = "depth not increasing", args = list(depth = c(5, 15, 10)),
         class = "ocean3d_error_axis_order",
         pattern = "`depth` in .*\\.nc must be strictly increasing"),
    list(label = "depth bounds missing their centres",
         args = list(depth = c(5, 15),
                     depth_bounds = rbind(c(20, 30), c(30, 40))),
         pattern = "must contain their centres"),
    list(label = "time without units",
         args = list(time = c(0, 1, 1), time_units = ""),
         pattern = "has no usable `units` attribute"),
    list(label = "non-finite time offsets", args = list(time = c(3, 2, NaN, 1)),
         pattern = "must contain finite numeric offsets"),
    list(label = "time bounds in another calendar",
         args = list(time = c(0.5, 1.5), time_bounds = rbind(c(0, 1), c(1, 2))),
         bounds_calendar = "noleap", pattern = "use different calendars"),
    list(label = "overlapping time bounds",
         args = list(time = c(0.5, 1.5),
                     time_bounds = rbind(c(0, 0.8), c(1.2, 2))),
         class = "ocean3d_error_bounds",
         pattern = "Bounds for `time` in .* overlap\\."),
    list(label = "unsupported calendar", args = list(calendar = "noleap"),
         class = "ocean3d_error_calendar"),
    # A WOA-style monthly climatology of more than one step, which CFtime
    # can't read; one step is accepted (tested below). The calendar and
    # climatology checks are tested directly in test-netcdf-time.R.
    list(label = "monthly climatology",
         args = list(time = c(0.5, 1.5),
                     time_units = "months since 0000-01-01 00:00:00"),
         class = "ocean3d_error_time_climatology")
  )
  for (case in cases) {
    f <- do.call(make_grid_file, case$args)
    on.exit(unlink(f), add = TRUE)
    if (!is.null(case$bounds_calendar)) {
      set_atts(f, "time_bnds", calendar = case$bounds_calendar)
    }
    expect_error(as_proxy(f), case$pattern, class = case$class,
                 label = case$label)
  }
})

test_that("a grid without depth or time has no such axis", {
  x <- proxy_of(depth = NULL, time = NULL)
  expect_null(x@axes$depth)
  expect_null(x@axes$time)
  expect_identical(x@variable$dims, c("lon", "lat"))

  surface <- proxy_of(depth = 0.5, time = NULL)
  expect_identical(surface@axes$depth$edges, "none")
})

test_that("chunk sizes are recorded", {
  x <- proxy_of(prec = "short", chunksizes = c(3, 1, 1, 1),
                scale = 0.01, offset = 20)
  expect_identical(x@variable$chunksizes,
                   c(lon = 3L, lat = 1L, depth = 1L, time = 1L))

  expect_null(proxy_of()@variable$chunksizes)
})

test_that("a time axis that isn't increasing stops and names the file", {
  for (time in list(c(2, 1, 0), c(0, 2, 1))) {
    out <- proxy_error(time = time)
    expect_s3_class(out$error, "ocean3d_error_time_order")
    expect_match(conditionMessage(out$error), out$file, fixed = TRUE)
    expect_match(conditionMessage(out$error), "sorttimestamp", fixed = TRUE)
  }
  backwards <- proxy_error(time = c(2, 1, 0))
  expect_match(conditionMessage(backwards$error), "runs backwards")

  # Sorting can't fix repeated time steps, so they have their own error.
  repeated <- proxy_error(time = c(0, 1, 1))
  expect_s3_class(repeated$error, "ocean3d_error_repeated_time")
  expect_match(conditionMessage(repeated$error), repeated$file, fixed = TRUE)
  expect_match(conditionMessage(repeated$error),
               "Time step 1 (days since 2020-01-01) appears 2 times",
               fixed = TRUE)
})

test_that("contiguous netCDF-4 storage has no chunk sizes", {
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  lon <- ncdf4::ncdim_def("lon", "degrees_east", c(0.5, 1.5))
  lat <- ncdf4::ncdim_def("lat", "degrees_north", c(10.5, 11.5))
  nc <- ncdf4::nc_create(f, ncdf4::ncvar_def("temp", "degC", list(lon, lat)),
                         force_v4 = TRUE)
  ncdf4::nc_close(nc)
  expect_null(as_proxy(f)@variable$chunksizes)
})

test_that("a connection whose relative path can't be found stops", {
  dir <- tempfile("proxy-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  file.copy(make_grid_file(), file.path(dir, "grid.nc"))
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  nc <- ncdf4::nc_open("grid.nc")
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  expect_identical(as_proxy(nc)@source$path,
                   normalizePath(file.path(dir, "grid.nc")))
  # After the working directory changes, the relative path is ambiguous.
  setwd(old)
  expect_error(as_proxy(nc), class = "ocean3d_error_proxy_source")
})

test_that("longitude and latitude need coordinate variables", {
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  lon <- ncdf4::ncdim_def("lon", "", 1:3, create_dimvar = FALSE)
  lat <- ncdf4::ncdim_def("lat", "", 1:2, create_dimvar = FALSE)
  nc <- ncdf4::nc_create(f, ncdf4::ncvar_def("temp", "degC", list(lon, lat)))
  ncdf4::nc_close(nc)
  err <- expect_error(as_proxy(f), class = "ocean3d_error_coordinate_variable")
  expect_match(conditionMessage(err), "`lon` has no coordinate variable")
})

test_that("a one-step climatology is recorded without a date", {
  # A World Ocean Atlas period: one step of `months since 0000-01-01`.
  x <- proxy_of(time = 6, time_units = "months since 0000-01-01 00:00:00")
  expect_true(x@axes$time$climatology)
  expect_null(x@axes$time$cftime)
  expect_identical(x@axes$time$units, "months since 0000-01-01 00:00:00")
  expect_true(methods::validObject(x))
  expect_match(capture.output(print(x))[8], "time .*: climatology, 1 step")
})

test_that("the CRS comes from a geographic grid mapping", {
  etrs89 <- terra::crs("EPSG:4258")
  # `crs` is the CRS the proxy gets; rows without one are rejected.
  cases <- list(
    list(label = "ETRS89", wkt = etrs89, crs = etrs89),
    list(label = "rotated mapping name with a geographic WKT",
         name = "rotated_latitude_longitude", wkt = terra::crs("EPSG:4326")),
    # terra::is.lonlat() calls this lon/lat.
    list(label = "rotated-pole WKT",
         wkt = terra::crs(paste("+proj=ob_tran +o_proj=longlat +o_lon_p=0",
                                "+o_lat_p=37.5 +lon_0=357.5 +datum=WGS84"))),
    list(label = "projected WKT", wkt = terra::crs("EPSG:3857"))
  )
  for (case in cases) {
    f <- make_grid_file()
    on.exit(unlink(f), add = TRUE)
    add_mapping(f, case$name, case$wkt)
    if (is.null(case$crs)) {
      expect_error(as_proxy(f), class = "ocean3d_error_grid_mapping",
                   label = case$label)
    } else {
      # The grid-mapping variable isn't data, so `var` is detected.
      expect_identical(as_proxy(f)@crs, case$crs, label = case$label)
    }
  }
  # A padded name is read, and a blank attribute is treated as absent.
  f <- make_grid_file()
  on.exit(unlink(f), add = TRUE)
  add_mapping(f, wkt = etrs89, grid_mapping = "crs ")
  expect_identical(as_proxy(f)@crs, etrs89)
  for (blank in c("", " ")) {
    set_atts(f, "temp", grid_mapping = blank)
    expect_identical(as_proxy(f, var = "temp")@crs, "EPSG:4326")
  }
})

test_that("a missing or extended-form grid mapping stops", {
  osgb <- terra::crs("EPSG:27700")
  etrs89 <- terra::crs("EPSG:4258")
  cases <- list(
    list(label = "missing mapping variable", grid_mapping = "crs",
         mappings = list(), message = "no variable of that name"),
    list(label = "extended form, one mapping", grid_mapping = "crs: lat lon",
         mappings = list(crs = etrs89), message = "extended form"),
    list(label = "extended form, no space", grid_mapping = "crs:lat lon",
         mappings = list(crs = etrs89), message = "extended form"),
    list(label = "extended form, two mappings",
         grid_mapping = "crs_osgb: x y crs_etrs89: lat lon",
         mappings = list(crs_osgb = osgb, crs_etrs89 = etrs89),
         message = "extended form")
  )
  for (case in cases) {
    f <- make_grid_file()
    on.exit(unlink(f), add = TRUE)
    for (m in names(case$mappings)) add_mapping(f, wkt = case$mappings[[m]],
                                                mapping = m)
    set_atts(f, "temp", grid_mapping = case$grid_mapping)
    # `var` is detected: the mapping variables aren't taken for data.
    expect_error(as_proxy(f), case$message,
                 class = "ocean3d_error_grid_mapping", label = case$label)
  }

  # Point extraction reads the file through as_proxy(), so it stops too.
  h <- make_grid_file(depth = NULL, time = NULL)
  on.exit(unlink(h), add = TRUE)
  add_mapping(h, wkt = etrs89, grid_mapping = "crs: lat lon")
  expect_error(extract_to_point(nc = h, lon = 1.5, lat = 10.5, method = "2d"),
               "extended form", class = "ocean3d_error_grid_mapping")
})

test_that("bounds are found in the coordinate's group first", {
  # `grp/lon_bnds` holds the grid's edges. A root `lon_bnds` on root
  # dimensions can't be bounds for `grp/lon`, so reading it would stop.
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  lon <- ncdf4::ncdim_def("grp/lon", "degrees_east", c(0.5, 1.5))
  lat <- ncdf4::ncdim_def("grp/lat", "degrees_north", c(10.5, 11.5))
  nv <- ncdf4::ncdim_def("grp/nv", "", 1:2, create_dimvar = FALSE)
  root_nv <- ncdf4::ncdim_def("nv", "", 1:2, create_dimvar = FALSE)
  root_x <- ncdf4::ncdim_def("x", "", 1:2, create_dimvar = FALSE)
  nc <- ncdf4::nc_create(f, list(
    ncdf4::ncvar_def("grp/temp", "degC", list(lon, lat), -9999),
    ncdf4::ncvar_def("grp/lon_bnds", "degrees_east", list(nv, lon)),
    ncdf4::ncvar_def("lon_bnds", "degrees_east", list(root_nv, root_x))
  ), force_v4 = TRUE)
  ncdf4::ncvar_put(nc, "grp/temp", matrix(1:4, 2))
  ncdf4::ncvar_put(nc, "grp/lon_bnds", rbind(c(0, 1), c(1, 2.5)))
  ncdf4::ncvar_put(nc, "lon_bnds", rbind(c(9, 9), c(9, 9)))
  ncdf4::nc_close(nc)

  # A relative name and an absolute path to the group's variable.
  for (bounds in c("lon_bnds", "/grp/lon_bnds")) {
    set_atts(f, "grp/lon", bounds = bounds)
    x <- as_proxy(f, var = "grp/temp")
    expect_identical(x@axes$lon$upper, c(1, 2.5), label = bounds)
  }
})

test_that("a grid mapping is found in the variable's group", {
  etrs89 <- terra::crs("EPSG:4258")
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  lon <- ncdf4::ncdim_def("grp/lon", "degrees_east", c(0.5, 1.5))
  lat <- ncdf4::ncdim_def("grp/lat", "degrees_north", c(10.5, 11.5))
  nc <- ncdf4::nc_create(f, list(
    ncdf4::ncvar_def("grp/temp", "degC", list(lon, lat), -9999),
    ncdf4::ncvar_def("grp/crs", "", list(), prec = "integer")
  ), force_v4 = TRUE)
  ncdf4::ncvar_put(nc, "grp/temp", matrix(1:4, 2))
  ncdf4::ncatt_put(nc, "grp/crs", "crs_wkt", etrs89)
  ncdf4::nc_close(nc)

  for (grid_mapping in c("crs", "/grp/crs")) {
    set_atts(f, "grp/temp", grid_mapping = grid_mapping)
    # `grp/crs` isn't data, so `grp/temp` is detected.
    expect_identical(as_proxy(f)@crs, etrs89, label = grid_mapping)
  }
})

test_that("a grid mapping is found in an ancestor group", {
  etrs89 <- terra::crs("EPSG:4258")
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  lon <- ncdf4::ncdim_def("a/b/lon", "degrees_east", c(0.5, 1.5))
  lat <- ncdf4::ncdim_def("a/b/lat", "degrees_north", c(10.5, 11.5))
  nc <- ncdf4::nc_create(f, list(
    ncdf4::ncvar_def("a/b/temp", "degC", list(lon, lat), -9999),
    ncdf4::ncvar_def("a/crs", "", list(), prec = "integer")
  ), force_v4 = TRUE)
  ncdf4::ncvar_put(nc, "a/b/temp", matrix(1:4, 2))
  ncdf4::ncatt_put(nc, "a/crs", "crs_wkt", etrs89)
  ncdf4::ncatt_put(nc, "a/b/temp", "grid_mapping", "crs")
  ncdf4::nc_close(nc)
  expect_identical(as_proxy(f)@crs, etrs89)
})

test_that("an open connection is read and left open", {
  f <- make_grid_file()
  nc <- ncdf4::nc_open(f)
  on.exit({
    ncdf4::nc_close(nc)
    unlink(f)
  }, add = TRUE)

  x <- as_proxy(nc)
  expect_identical(x@source$path, normalizePath(f))
  expect_identical(nc$var$temp$name, "temp")
  expect_no_error(ncdf4::ncvar_get(nc, "temp"))

  expect_error(as_proxy(1), class = "ocean3d_error_proxy_input")
})

test_that("unlimited, empty and unsaved time axes", {
  unlimited_file <- function(times) {
    f <- tempfile(fileext = ".nc")
    dims <- list(
      ncdf4::ncdim_def("lon", "degrees_east", c(0.5, 1.5, 2.5)),
      ncdf4::ncdim_def("lat", "degrees_north", c(10.5, 11.5)),
      ncdf4::ncdim_def("time", "days since 2020-01-01", times, unlim = TRUE)
    )
    nc <- ncdf4::nc_create(f, ncdf4::ncvar_def("temp", "degC", dims, -9999))
    if (length(times)) ncdf4::ncvar_put(nc, "temp", seq_len(6 * length(times)))
    ncdf4::nc_close(nc)
    f
  }
  f <- unlimited_file(c(0, 1))
  empty <- unlimited_file(numeric(0))
  on.exit(unlink(c(f, empty)), add = TRUE)

  # A classic file with an unlimited dimension has no chunk sizes.
  x <- as_proxy(f)
  expect_null(x@variable$chunksizes)
  expect_identical(dim(.read_proxy_window(x)), c(3L, 2L, 1L, 2L))

  err <- expect_error(as_proxy(empty), class = "ocean3d_error_empty_dimension")
  expect_match(conditionMessage(err), "no values along time")

  # Values written through a connection but not yet saved are read.
  nc <- ncdf4::nc_open(f, write = TRUE)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  ncdf4::ncvar_put(nc, "temp", rep(100, 6), start = c(1, 1, 1),
                   count = c(3, 2, 1))
  y <- as_proxy(nc)
  expect_identical(as.vector(.read_proxy_window(y, list(time = c(1, 1)))),
                   rep(100, 6))
})

test_that("a SpatProxy survives saveRDS() and checks its axes", {
  x <- proxy_of(time_bounds = rbind(c(-0.5, 0.5), c(0.5, 1.5)))
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(x, path)
  y <- readRDS(path)
  expect_equal(y@axes$time$cftime$get_bounds(),
               x@axes$time$cftime$get_bounds())
  expect_true(methods::validObject(y))

  # `break_it` damages a copy of `y`. Problems give a message, not an R error
  # from inside the check.
  cases <- list(
    list(label = "lon edges one short", pattern = "lon axis needs a dimension",
         break_it = function(x) {
           x@axes$lon$lower <- x@axes$lon$lower[-1L]
           x
         }),
    list(label = "lat on an unknown dimension",
         pattern = "lat axis needs a dimension",
         break_it = function(x) {
           x@axes$lat$dim <- "nope"
           x
         }),
    list(label = "more time steps than offsets",
         pattern = "one offset per time step",
         break_it = function(x) {
           x@variable$dim_lengths[["time"]] <- 3L
           x
         }),
    # the depth rule of .depth_problem(), as for a SpatVoxel
    list(label = "a repeated depth",
         pattern = "depths must each be a distinct depth; got duplicate",
         break_it = function(x) {
           x@axes$depth$centres[2L] <- x@axes$depth$centres[1L]
           x
         }),
    list(label = "a negative depth",
         pattern = "depths must be positive metres increasing downward; got -5",
         break_it = function(x) {
           x@axes$depth$centres[1L] <- -5
           x
         })
  )
  for (case in cases) {
    expect_error(methods::validObject(case$break_it(y)), case$pattern,
                 label = case$label)
  }
})

test_that("as_proxy() takes one variable name", {
  f <- make_grid_file(extra_vars = list(oxy = 1))
  on.exit(unlink(f))
  for (var in list(c("temp", "oxy"), NA_character_, 1, character(0))) {
    expect_error(as_proxy(f, var = var), "call as_proxy\\(\\) once for each",
                 class = "ocean3d_error_proxy_var")
  }
})

test_that("the print shows each axis", {
  x <- proxy_of(prec = "short", chunksizes = c(3, 1, 1, 1),
                time_bounds = rbind(c(-0.5, 0.5), c(0.5, 1.5)))
  printed <- capture.output(print(x))

  # The source line holds the temporary file's random name.
  expect_match(printed[2L], "^source     : file.*\\.nc$")
  expect_identical(printed[-2L], c(
    "class      : SpatProxy",
    "variable   : temp (degC), chunks 3 x 1 x 1 x 1",
    "dimensions : 3 x 2 x 2 x 2 (lon x lat x depth x time)",
    "lon        : 0.5 to 2.5, 3 cells, edges inferred",
    "lat        : 10.5 to 11.5, 2 cells, edges inferred",
    "depth      : 5 to 15 m, 2 levels, shallow first, edges inferred",
    paste("time       : 2020-01-01 to 2020-01-02, 2 steps,",
          "standard calendar, with bounds"),
    "crs        : EPSG:4326"
  ))

  bare <- capture.output(print(proxy_of(depth = NULL, time = NULL)))
  expect_identical(bare[3:4], c(
    "variable   : temp (degC)",
    "dimensions : 3 x 2 (lon x lat)"
  ))
  expect_identical(bare[7:8], c("depth      : none", "time       : none"))

  # A file without units: NULL units, and just the name on the variable line.
  no_units <- proxy_of(depth = NULL, time = NULL, var_units = "")
  expect_null(no_units@variable$units)
  expect_identical(capture.output(print(no_units))[3], "variable   : temp")
})

# The index-window reader. proxy_and_file() is in helper-netcdf-grid.R; the
# file must outlive the proxy, so each test removes it at the end.
stored_values <- function(f) {
  nc <- ncdf4::nc_open(f)
  on.exit(ncdf4::nc_close(nc))
  ncdf4::ncvar_get(nc, "temp", collapse_degen = FALSE)
}

test_that("a window reads the same values as the whole variable", {
  g <- proxy_and_file()
  on.exit(unlink(g$file), add = TRUE)
  full <- stored_values(g$file)

  expect_identical(.read_proxy_window(g$proxy), full)
  window <- .read_proxy_window(
    g$proxy, list(lon = c(2, 3), depth = c(2, 2), time = c(1, 1))
  )
  expect_identical(window, full[2:3, , 2, 1, drop = FALSE])
})

test_that("values come back in lon, lat, depth, time order", {
  # A storage order whose reordering isn't its own inverse.
  g <- proxy_and_file(dim_order = c("depth", "lon", "time", "lat"))
  on.exit(unlink(g$file), add = TRUE)
  fixed <- aperm(stored_values(g$file), c(2, 4, 1, 3))

  expect_identical(dim(.read_proxy_window(g$proxy)), c(3L, 2L, 2L, 2L))
  expect_identical(.read_proxy_window(g$proxy), fixed)
  expect_identical(
    .read_proxy_window(g$proxy, list(lat = c(2, 2), time = c(2, 2))),
    fixed[, 2, , 2, drop = FALSE]
  )

  # A deep-first depth axis is read in storage order: index 1 is deepest.
  deep <- proxy_and_file(depth = c(15, 5))
  on.exit(unlink(deep$file), add = TRUE)
  expect_identical(
    .read_proxy_window(deep$proxy, list(depth = c(1, 1))),
    stored_values(deep$file)[, , 1, , drop = FALSE]
  )
})

test_that("missing axes and other length-1 dimensions have length 1", {
  flat <- proxy_and_file(depth = NULL, time = NULL)
  on.exit(unlink(flat$file), add = TRUE)
  expect_identical(dim(.read_proxy_window(flat$proxy)), c(3L, 2L, 1L, 1L))
  no_depth <- proxy_and_file(depth = NULL)
  on.exit(unlink(no_depth$file), add = TRUE)
  expect_identical(dim(.read_proxy_window(no_depth$proxy)), c(3L, 2L, 1L, 2L))

  # A length-1 `band` dimension between lon and lat.
  f <- tempfile(fileext = ".nc")
  on.exit(unlink(f), add = TRUE)
  dims <- list(
    ncdf4::ncdim_def("lon", "degrees_east", c(0.5, 1.5, 2.5)),
    ncdf4::ncdim_def("band", "", 1L, create_dimvar = FALSE),
    ncdf4::ncdim_def("lat", "degrees_north", c(10.5, 11.5))
  )
  nc <- ncdf4::nc_create(f, ncdf4::ncvar_def("temp", "degC", dims, -9999))
  ncdf4::ncvar_put(nc, "temp", array(1:6, c(3, 1, 2)))
  ncdf4::nc_close(nc)
  expect_identical(
    .read_proxy_window(as_proxy(f), list(lat = c(2, 2))),
    array(c(4, 5, 6), c(3, 1, 1, 1))
  )
})

test_that("packed values are unpacked and fill values are NA", {
  g <- proxy_and_file(prec = "short", chunksizes = c(1, 1, 1, 1))
  on.exit(unlink(g$file), add = TRUE)
  nc <- ncdf4::nc_open(g$file, write = TRUE)
  ncdf4::ncvar_put(nc, "temp", NA, start = c(2, 1, 1, 1),
                   count = c(1, 1, 1, 1))
  ncdf4::nc_close(nc)

  values <- .read_proxy_window(g$proxy, list(depth = c(1, 1), time = c(1, 1)))
  expect_equal(as.vector(values), c(1, NA, 3, 4, 5, 6) * 0.1)
})

test_that("bad read windows and changed files stop", {
  g <- proxy_and_file()
  on.exit(unlink(g$file), add = TRUE)
  bad <- list(
    list(lon = c(0, 2)), list(lon = c(2, 4)), list(lon = c(3, 2)),
    list(lon = 2), list(lon = c(1.5, 2)), list(lon = c(NA, 2)),
    list(lon = c("1", "2"))
  )
  for (window in bad) {
    err <- expect_error(.read_proxy_window(g$proxy, window),
                        class = "ocean3d_error_read_window")
    expect_match(conditionMessage(err), "`lon` must be .* from 1 to 3")
  }
  # Not a list of named axes, or an axis named twice.
  unnamed <- list(
    list(x = c(1, 1)), list(c(1, 1)), c(lon = 2),
    list(lon = c(1, 1), lon = c(2, 3))
  )
  for (window in unnamed) {
    err <- expect_error(.read_proxy_window(g$proxy, window),
                        class = "ocean3d_error_read_window")
    expect_match(conditionMessage(err), "list naming each axis at most once")
  }

  # An axis the variable doesn't have has length 1.
  flat <- proxy_and_file(depth = NULL, time = NULL)
  on.exit(unlink(flat$file), add = TRUE)
  expect_identical(dim(.read_proxy_window(flat$proxy, list(depth = c(1, 1)))),
                   c(3L, 2L, 1L, 1L))
  err <- expect_error(.read_proxy_window(flat$proxy, list(depth = c(2, 5))),
                      class = "ocean3d_error_read_window")
  expect_match(conditionMessage(err), "`depth` must be .* from 1 to 1")
})

test_that("a file that no longer matches the proxy stops", {
  changed <- function(g, msg) {
    err <- expect_error(.read_proxy_window(g$proxy),
                        class = "ocean3d_error_proxy_changed")
    expect_match(conditionMessage(err), msg)
    expect_match(conditionMessage(err), "Build the SpatProxy again")
  }
  rewrite <- function(g, ...) {
    other <- make_grid_file(...)
    file.copy(other, g$file, overwrite = TRUE)
    unlink(other)
  }
  g <- proxy_and_file()
  on.exit(unlink(g$file), add = TRUE)

  # Another grid, or the same sizes with depth and time swapped.
  rewrite(g, lon = c(0.5, 1.5))
  changed(g, "no longer has the dimensions")
  rewrite(g)
  expect_no_error(.read_proxy_window(g$proxy))
  rewrite(g, dim_order = c("lon", "lat", "time", "depth"))
  changed(g, "no longer has the dimensions")

  # The variable or the file is gone.
  renamed <- g
  renamed$proxy@variable$name <- "salt"
  changed(renamed, "no longer has the variable `salt`")
  unlink(g$file)
  changed(g, "Can't find")
})

test_that("a proxy of a URL source is read, opened or given as a path", {
  store <- file.path(tempfile(), "grid.zarr")
  dir.create(dirname(store))
  on.exit(unlink(dirname(store), recursive = TRUE), add = TRUE)
  url <- paste0("file://", store, "#mode=nczarr,file")
  dims <- list(
    ncdf4::ncdim_def("lon", "degrees_east", c(0.5, 1.5, 2.5)),
    ncdf4::ncdim_def("lat", "degrees_north", c(10.5, 11.5))
  )
  made <- tryCatch({
    nc <- ncdf4::nc_create(url, ncdf4::ncvar_def("temp", "degC", dims, -9999),
                           force_v4 = TRUE)
    ncdf4::ncvar_put(nc, "temp", array(1:6, c(3, 2)))
    ncdf4::nc_close(nc)
    TRUE
  }, error = function(e) FALSE)
  skip_if_not(made, "the netCDF library can't write NCZarr stores")

  nc <- ncdf4::nc_open(url)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  x <- as_proxy(nc)
  expect_identical(x@source$path, url)
  expect_identical(.read_proxy_window(x, list(lat = c(2, 2))),
                   array(c(4, 5, 6), c(3, 1, 1, 1)))

  # The URL given as a path opens the same store.
  y <- as_proxy(url)
  expect_identical(y@source$path, url)
  expect_identical(.read_proxy_window(y), .read_proxy_window(x))
})

# ---- crs(), ext() and time() ------------------------------------------------

test_that("crs() gives the CRS as_proxy() read, from every source", {
  etrs89 <- terra::crs("EPSG:4258")
  plain <- make_grid_file()
  mapped <- make_grid_file()
  on.exit(unlink(c(plain, mapped)), add = TRUE)
  add_mapping(mapped, wkt = etrs89)

  # Without a grid mapping, EPSG:4326; with one, the mapping's WKT.
  p <- as_proxy(plain, var = "temp")
  expect_identical(terra::crs(p), terra::crs("EPSG:4326"))
  expect_identical(terra::crs(as_proxy(mapped)), etrs89)
  # terra's other forms are passed on.
  expect_identical(terra::crs(p, proj = TRUE), terra::crs(p@crs, proj = TRUE))
  expect_identical(terra::crs(p, describe = TRUE)$code, "4326")

  # A file, a series and a voxel in memory in another CRS keep it, and
  # as_voxel() gives the steps it reads the same CRS.
  later <- make_grid_file(time = c(2, 3))
  on.exit(unlink(later), add = TRUE)
  add_mapping(later, wkt = etrs89)
  m <- as_proxy(mapped, var = "temp")
  series <- as_proxy(c(mapped, later), var = "temp")
  for (x in list(m, series, as_proxy(as_voxel(m, time = 1)))) {
    expect_identical(terra::crs(x), etrs89)
    expect_true(terra::same.crs(terra::crs(x), as_voxel(x, time = 1)))
  }
  # A voxel's proxy gives the voxel's own CRS text, which terra would
  # rewrite if it were parsed again (Web Mercator's, for one).
  r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 2, vals = 1,
                   crs = "EPSG:3857")
  terra::depth(r) <- c(0, 50)
  v <- as_voxel(r)
  expect_identical(terra::crs(as_proxy(v)), terra::crs(v))
  expect_identical(terra::crs(as_proxy(v), parse = TRUE),
                   terra::crs(v, parse = TRUE))
})

test_that("ext() is the extent of the voxels a proxy reads", {
  f <- make_grid_file(lon = seq(0.5, 9.5, by = 1), lat = seq(10.5, 14.5, 1))
  globe <- make_grid_file(lon = seq(-179.5, 179.5, by = 1),
                          lat = seq(10.5, 14.5, 1))
  on.exit(unlink(c(f, globe)), add = TRUE)
  p <- as_proxy(f, var = "temp")
  expect_equal(as.vector(terra::ext(p)),
               c(xmin = 0, xmax = 10, ymin = 10, ymax = 15))

  # A file, a cropped proxy, a voxel in memory, and a crop across the
  # antimeridian, whose grid runs on past 180.
  across <- terra::crop(as_proxy(globe, var = "temp"),
                        terra::ext(179.2, 180.8, 11, 13))
  cases <- list(
    file = p,
    cropped = terra::crop(p, terra::ext(2, 5, 11, 13)),
    voxel = as_proxy(as_voxel(p, time = 1)),
    antimeridian = across
  )
  for (name in names(cases)) {
    x <- cases[[name]]
    expect_equal(as.vector(terra::ext(x)),
                 as.vector(terra::ext(as_voxel(x, time = 1))), label = name)
  }
  expect_equal(as.vector(terra::ext(across))[c("xmin", "xmax")],
               c(xmin = 179, xmax = 181))
  expect_error(terra::ext(p, 1), "unused argument\\(s\\): <unnamed>",
               class = "ocean3d_error_unused_argument")
})

test_that("time() gives the date-times of the steps, or NA without any", {
  f <- make_grid_file(time = c(0, 2.25))
  later <- make_grid_file(time = c(5, 6))
  on.exit(unlink(c(f, later)), add = TRUE)
  p <- as_proxy(f, var = "temp")
  expected <- as.POSIXct(c("2020-01-01 00:00:00", "2020-01-03 06:00:00"),
                         tz = "UTC")
  expect_identical(terra::time(p), expected)
  # stats::time(), which a script without terra attached calls, gives the
  # same dates.
  expect_identical(stats::time(p), expected)
  # The same times as_voxel() sets on each step it reads.
  for (i in 1:2) {
    expect_identical(terra::time(p)[i], terra::time(as_voxel(p, time = i))[1])
  }

  # A series joins its files' steps in time order.
  series <- as_proxy(c(later, f), var = "temp")
  expect_identical(terra::time(series),
                   c(expected, as.POSIXct(c("2020-01-06", "2020-01-07"),
                                          tz = "UTC")))

  # A voxel in memory has its own time, or none.
  v <- as_voxel(p, time = 2)
  expect_identical(terra::time(as_proxy(v)), expected[2])
  terra::time(v) <- NULL
  no_dates <- as.POSIXct(NA, tz = "UTC")
  expect_identical(terra::time(as_proxy(v)), no_dates)

  # A one-step climatology and a variable without time have no dates.
  expect_identical(terra::time(proxy_of(
    time = 6, time_units = "months since 0000-01-01 00:00:00"
  )), no_dates)
  expect_identical(terra::time(proxy_of(time = NULL)), no_dates)
  # terra's `format` warns and still gives full date-times.
  expect_warning(days <- terra::time(p, format = "days"), "POSIXct",
                 class = "ocean3d_warning_proxy_time_format")
  expect_identical(days, expected)
  expect_error(terra::time(p, step = 1), "unused argument\\(s\\): step",
               class = "ocean3d_error_unused_argument")
})

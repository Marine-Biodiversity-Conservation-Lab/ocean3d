test_that("depths() reads terra::depth() of voxels and plain rasters", {
  v <- as_voxel(make_multidepth_rast(depths = c(0, 100, 200, 300)))
  r <- make_multidepth_rast(depths = c(0, 50, 100, 500))
  expect_false(methods::is(r, "SpatVoxel"))
  # A depth set to 0 m counts as set.
  surface <- terra::rast(nrows = 2, ncols = 2, vals = 1)
  terra::depth(surface) <- 0

  cases <- list(
    list(label = "SpatVoxel", x = v, depths = c(0, 100, 200, 300)),
    list(label = "plain SpatRaster", x = r, depths = c(0, 50, 100, 500)),
    list(label = "one layer at 0 m", x = surface, depths = 0)
  )
  for (case in cases) {
    expect_identical(depths(case$x), case$depths, label = case$label)
  }
})

test_that("depths() never reads layer names", {
  # Names in the `{variable}_depth={value}` pattern but no terra::depth().
  r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 2, vals = 1)
  names(r) <- c("t_depth=0", "t_depth=100")
  err <- expect_error(depths(r), class = "ocean3d_error_no_depths")
  expect_match(conditionMessage(err), "no depths in terra::depth\\(\\)")
  expect_match(conditionMessage(err), "Layer names aren't read as depths")

  # Renamed layers keep their depths.
  v <- as_voxel(make_multidepth_rast(depths = c(0, 100, 200, 300)))
  names(v) <- c("t_depth=9", "a", "b", "c")
  expect_identical(depths(v), c(0, 100, 200, 300))
})

test_that("depths() rejects input that isn't a raster", {
  for (x in list(1:3, NULL, "t_an_depth=0")) {
    err <- expect_error(depths(x), class = "ocean3d_error_depths_input")
    expect_match(conditionMessage(err),
                 "must be a SpatVoxel, a SpatProxy or a SpatRaster")
  }
})

test_that("depth_bounds() reads a voxel's edges for its current layers", {
  edges <- cbind(c(0, 1, 2), c(1, 2, 4))
  r <- terra::rast(make_grid(), nlyrs = 3, vals = 1)
  # Given deepest first: the table comes back shallow to deep.
  v <- as_voxel(r, depths = c(3, 0.5, 1.5), depth_bounds = edges[c(3, 1, 2), ])

  b <- depth_bounds(v)
  expect_s3_class(b, "data.frame")
  expect_identical(names(b), c("depth", "lower", "upper"))
  expect_equal(b$depth, depths(v))
  expect_equal(b$lower, edges[, 1])
  expect_equal(b$upper, edges[, 2])

  # A subset gives the rows for the layers it kept, and the table goes back
  # into as_voxel() as it is.
  expect_equal(depth_bounds(v[[2:3]])$depth, c(1.5, 3))
  again <- as_voxel(r, depths = c(0.5, 1.5, 3), depth_bounds = b)
  expect_equal(depth_bounds(again), b)
})

test_that("depth_bounds() is NULL without edges for every layer", {
  plain <- as_voxel(terra::rast(make_grid(), nlyrs = 2, vals = 1),
                    depths = c(0.5, 1.5))
  expect_null(depth_bounds(plain))

  top <- as_voxel(terra::rast(make_grid(), nlyrs = 1, vals = 1), depths = 0.2,
                  depth_bounds = cbind(0, 0.3))
  expect_null(depth_bounds(c(top, plain)))
})

test_that("depth_bounds() rejects a tagged voxel that is no longer valid", {
  v <- as_voxel(terra::rast(make_grid(), nlyrs = 2, vals = 1),
                depths = c(0, 100))
  err <- expect_error(depth_bounds(v[[c(2, 1)]]),
                      class = "ocean3d_error_invalid_3d")
  expect_match(conditionMessage(err), "`x` is tagged SpatVoxel")
  expect_match(conditionMessage(err), "rebuild it with as_voxel()",
               fixed = TRUE)
})

test_that("depth_bounds() needs a SpatVoxel", {
  r <- terra::rast(make_grid(), nlyrs = 2, vals = 1)
  names(r) <- c("t_depth=0", "t_depth=100")
  err <- expect_error(depth_bounds(r), class = "ocean3d_error_not_3d")
  expect_match(conditionMessage(err), "must be a SpatVoxel; got SpatRaster")
})

test_that("depths() and depth_bounds() of a proxy match its voxel", {
  edges <- rbind(c(0, 12), c(12, 30), c(30, 70))
  cases <- list(
    list(label = "inferred edges", args = list(depth = c(5, 15, 50)),
         lower = c(0, 10, 32.5), upper = c(10, 32.5, 67.5)),
    list(label = "edges from bounds",
         args = list(depth = c(5, 15, 50), depth_bounds = t(edges)),
         lower = edges[, 1], upper = edges[, 2]),
    list(label = "stored deep first",
         args = list(depth = c(50, 15, 5), depth_bounds = t(edges[3:1, ])),
         lower = edges[, 1], upper = edges[, 2])
  )
  for (case in cases) {
    made <- do.call(proxy_and_file, case$args)
    b <- depth_bounds(made$proxy)
    expect_equal(depths(made$proxy), c(5, 15, 50), label = case$label)
    expect_equal(b, data.frame(depth = c(5, 15, 50), lower = case$lower,
                               upper = case$upper), label = case$label)
    v <- as_voxel(made$proxy, time = 1)
    expect_equal(depths(made$proxy), depths(v), label = case$label)
    expect_equal(b, depth_bounds(v), label = case$label)
    unlink(made$file)
  }
})

test_that("a proxy's single level without bounds has a depth but no edges", {
  made <- proxy_and_file(depth = 5)
  on.exit(unlink(made$file))
  expect_equal(depths(made$proxy), 5)
  expect_null(depth_bounds(made$proxy))
  expect_null(depth_bounds(as_voxel(made$proxy, time = 1)))
})

test_that("a proxy without a depth axis has no depths", {
  made <- proxy_and_file(depth = NULL)
  on.exit(unlink(made$file))
  expect_error(depths(made$proxy), "`temp` has no depth axis",
               class = "ocean3d_error_no_depths")
  expect_null(depth_bounds(made$proxy))
})

test_that("a proxy of a voxel gives the voxel's own depths and edges", {
  r <- terra::rast(make_grid(), nlyrs = 2, vals = 1)
  plain <- as_voxel(r, depths = c(0, 100))
  edged <- as_voxel(r, depths = c(0, 100),
                    depth_bounds = cbind(c(0, 40), c(40, 150)))
  expect_equal(depths(as_proxy(plain)), c(0, 100))
  expect_null(depth_bounds(as_proxy(plain)))
  expect_equal(depth_bounds(as_proxy(edged)), depth_bounds(edged))
})

test_that("depths() of a voxel's proxy follow depths changed in place", {
  r <- terra::rast(make_grid(), nlyrs = 2, vals = 1)
  v <- as_voxel(r, depths = c(0, 100))
  p <- as_proxy(v)
  terra::depth(v) <- c(10, 50)
  expect_equal(depths(p), c(10, 50))
  expect_equal(depths(p), depths(as_voxel(p)))
  # Shallow to deep, even when the depths are set in another order.
  terra::depth(v) <- c(50, 10)
  expect_equal(depths(p), c(10, 50))
})

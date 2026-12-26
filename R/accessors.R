# Accessors for the package's 3D classes.

#' Depths of a voxel's layers or a proxy's levels
#'
#' Read the depth of each layer of a [SpatVoxel-class], or of each depth level
#' of a [SpatProxy-class] without reading its values. In a voxel, each layer's
#' depth is stored in terra's own per-layer field, [terra::depth()]. Layer
#' names are labels for people to read: the depths aren't read from them, so
#' renaming the layers doesn't change them.
#'
#' `x` can also be a plain [terra::SpatRaster] whose depths are set in
#' [terra::depth()], such as a raster terra read from a netCDF file.
#'
#' Depths are positive metres increasing downward. A proxy's depths are given
#' shallow to deep, whatever order the file stores them in, as in the voxel
#' [as_voxel()] reads from it.
#'
#' @param x A [SpatVoxel-class], a [SpatProxy-class], or a
#'   [terra::SpatRaster] with its depths set.
#'
#' @returns Numeric vector, one depth per layer or level of `x`. An error when
#'   a raster's depths aren't set, for example after a terra operation that
#'   drops them (see [SpatVoxel-class]), or when a proxy's variable has no
#'   depth axis.
#'
#' @seealso [as_voxel()], which sets the depths; [depth_bounds()] for the top
#'   and bottom of each layer.
#'
#' @examples
#' r <- terra::rast(nrows = 2, ncols = 2, nlyrs = 3)
#' terra::values(r) <- runif(terra::ncell(r) * 3)
#' v <- as_voxel(r, depths = c(0, 100, 200), varname = "temp")
#'
#' names(v)
#' depths(v)
#'
#' # A per-layer summary has one row per layer, in layer order, so the voxel's
#' # depths label it.
#' per_depth <- terra::global(v, "mean", na.rm = TRUE)
#' per_depth$depth <- depths(v)
#' per_depth
#'
#' # The depth levels of a netCDF file, before reading any values.
#' p <- as_proxy(system.file("extdata", "example_3d.nc", package = "ocean3d"))
#' depths(p)
#' @export
depths <- function(x) {
  if (methods::is(x, "SpatProxy")) {
    if (is.null(x@axes$depth)) {
      rlang::abort(glue::glue(
        "Variable `{x@variable$name}` has no depth axis. Read it as a plain ",
        "SpatRaster with terra::rast() on the proxy."
      ), class = "ocean3d_error_no_depths", call = NULL)
    }
    # as_voxel() returns a voxel source itself, so read its current depths:
    # `terra::depth<-` changes them in place after the proxy is built.
    levels <- if (identical(x@source$type, "voxel")) {
      depths(x@source$voxel)
    } else {
      x@axes$depth$centres
    }
    return(sort(as.numeric(levels)))
  }
  if (!methods::is(x, "SpatRaster")) {
    rlang::abort(glue::glue(
      "`x` must be a SpatVoxel, a SpatProxy or a SpatRaster; got ",
      "{paste(class(x), collapse = '/')}."
    ), class = "ocean3d_error_depths_input", call = NULL)
  }
  # as_voxel() reads the depths through here too, so both stop the same way.
  if (!.has_depths(x)) {
    rlang::abort(paste(
      "The raster has no depths in terra::depth(). Pass `depths` to",
      "as_voxel(), or set them with terra::depth(). Layer names aren't read",
      "as depths. terra drops the depths in some operations, such as app();",
      "see ?`SpatVoxel-class`."
    ), class = "ocean3d_error_no_depths", call = NULL)
  }
  terra::depth(x)
}

# Internal: the time step a voxel shows, as a POSIXct in UTC, or NA when
# terra holds no time. terra::time() is a date-time (step "seconds") or a date
# ("days", read as midnight UTC); a year, a year and month, a month of the
# year or a plain number has no date to place on a time axis, so it stops
# rather than being guessed or dropped. Shared by .voxel_to_proxy() and
# summarise_3d(). The one producer of `ocean3d_error_voxel_time`.
.voxel_time <- function(v) {
  info <- terra::timeInfo(v)
  if (!isTRUE(info$time)) return(.POSIXct(NA_real_, tz = "UTC"))
  if (!info$step %in% c("seconds", "days")) {
    what <- c(years = "a year", yearmonths = "a year and month",
              months = "a month of the year")[info$step]
    if (is.na(what)) what <- "a plain number"
    rlang::abort(glue::glue(
      "The voxel's time is {what} ({format(terra::time(v)[1L])}), not a ",
      "date or date-time, so it can't be placed on a time axis. Give it a ",
      "date-time with terra::time(), or remove it with ",
      "`terra::time(v) <- NULL`."
    ), class = "ocean3d_error_voxel_time", call = NULL)
  }
  as.POSIXct(terra::time(v)[1L], tz = "UTC")
}

# Internal: whether terra holds the raster's depths. terra sets a flag when
# depths are set with terra::depth() or read from a netCDF file, even when
# they are all 0, and clears it whenever an operation resets them to 0
# (app(), `[[<-`, c(), and anything after a layer subset of a raster in
# memory). Unset depths also read as 0, so the flag is the only way to tell a
# 0 m layer from a layer without a depth. A layer subset of a raster in
# memory keeps the values but clears the flag; the SpatVoxel method for
# subset() sets it again. terra has no exported accessor for the flag. If a
# terra release renames it, every raster reads as having no depths, so
# as_voxel() and depths() stop, and c() of voxels gives a plain SpatRaster,
# rather than return wrong depths.
.has_depths <- function(x) {
  isTRUE(tryCatch(x@pntr$hasDepth, error = function(e) FALSE))
}

#' Depth edges of a voxel's layers or a proxy's levels
#'
#' Read the top and bottom depth of the slab of water that each layer of a
#' voxel, or each depth level of a proxy, stands for.
#'
#' * **A [SpatVoxel-class]** gives the edges it carries. Set them with the
#'   `depth_bounds` argument of [as_voxel()] or [envelope_to_voxel()], for
#'   example from a netCDF file's depth bounds.
#' * **A [SpatProxy-class]** gives the same edges as the voxel [as_voxel()]
#'   reads from it, without reading values: the file's depth bounds, or edges
#'   halfway between levels when the file has none. For netCDF files, print
#'   the proxy to see which: "edges from bounds" or "edges inferred". A proxy
#'   of a voxel in memory gives that voxel's own edges, or `NULL` if it
#'   doesn't carry them.
#'
#' [volume()], [envelope_to_voxel()],
#' [voxel_to_envelope()], [intersect_3d()], [intersects_3d()] and [mask()]
#' use these edges before their `bounds` argument. A voxel without edges, or
#' with edges for only some of its layers (for example after `c()` with a
#' voxel that has none), gives `NULL`, and those functions work the edges out
#' from the depths with `bounds` instead.
#'
#' @param x A [SpatVoxel-class] or a [SpatProxy-class].
#'
#' @returns A data frame with one row per layer or level of `x`, shallow to
#'   deep: `depth`, and `lower` and `upper`, the top and bottom of its slab,
#'   in metres positive down. `NULL` when a voxel, or the voxel in memory that
#'   a proxy describes, doesn't carry edges for every layer, or when a proxy
#'   has no depth axis or a single level without bounds. The data frame can be
#'   passed back as `depth_bounds` to [as_voxel()] or [envelope_to_voxel()].
#'
#' @seealso [depths()] for the layer depths; [as_voxel()] to set the edges.
#'
#' @examples
#' r <- terra::rast(nrows = 1, ncols = 1, nlyrs = 3, vals = 1)
#' v <- as_voxel(r, depths = c(0.5, 1.5, 3),
#'               depth_bounds = cbind(c(0, 1, 2), c(1, 2, 4)))
#' depth_bounds(v)
#'
#' # A layer subset gives the edges of the layers it kept.
#' depth_bounds(v[[2:3]])
#'
#' # A voxel without edges gives NULL, so `bounds` applies.
#' depth_bounds(as_voxel(r, depths = c(0.5, 1.5, 3)))
#'
#' # The slabs of a netCDF file's depth levels, before reading any values.
#' p <- as_proxy(system.file("extdata", "example_3d.nc", package = "ocean3d"))
#' depth_bounds(p)
#' @export
depth_bounds <- function(x) {
  if (methods::is(x, "SpatProxy")) {
    # as_voxel() returns a voxel source itself, so its own edges apply, not
    # the midpoint slabs the proxy fills in for a voxel without edges.
    if (identical(x@source$type, "voxel")) return(depth_bounds(x@source$voxel))
    axis <- x@axes$depth
    if (is.null(axis) || identical(axis$edges, "none")) return(NULL)
    shallow_first <- order(axis$centres)
    return(data.frame(
      depth = as.numeric(axis$centres)[shallow_first],
      lower = as.numeric(axis$lower)[shallow_first],
      upper = as.numeric(axis$upper)[shallow_first]
    ))
  }
  .check_3d(x, "x", "SpatVoxel")
  # The table is keyed by depth and may hold rows for dropped layers, in any
  # order, or lack rows for some layers: return the rows for the current
  # layers, or NULL if any is missing.
  edges <- x@depth_edges
  row <- .edge_rows(edges$depth, depths(x))
  if (!nrow(edges) || anyNA(row)) return(NULL)
  edges <- edges[row, , drop = FALSE]
  rownames(edges) <- NULL
  edges
}

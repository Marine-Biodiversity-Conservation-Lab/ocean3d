#' WOA cache directory
#'
#' Returns the path to the package's persistent cache directory for downloaded
#' WOA NetCDF files. Uses [tools::R_user_dir()] so the location survives across
#' sessions and follows platform conventions.
#'
#' @returns Character. Path to cache directory (created if missing).
#' @examples
#' # Redirect the cache into a temporary directory so this example does not
#' # write to user filespace. In normal use you would skip this step and let
#' # the cache live in its platform-conventional location.
#' old <- Sys.getenv("R_USER_CACHE_DIR", unset = NA)
#' Sys.setenv(R_USER_CACHE_DIR = tempdir())
#'
#' # The directory is created if it does not already exist
#' cache <- woa_cache_dir()
#' dir.exists(cache)
#'
#' # This is where woa_download() writes when `output_dir` is not supplied
#' list.files(cache, pattern = "\\.nc$")
#'
#' if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else
#'   Sys.setenv(R_USER_CACHE_DIR = old)
#'
#' @export
woa_cache_dir <- function() {
  path <- file.path(tools::R_user_dir("ocean3d", which = "cache"), "woa")
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  path
}

#' Clear the WOA cache
#'
#' Remove all cached WOA NetCDF files.
#'
#' @param confirm Logical. Require interactive confirmation. Default `TRUE`.
#'
#' @returns Invisibly, `TRUE` on success.
#' @examples
#' # Redirect the cache into a temporary directory so this example does not
#' # delete real downloads. In normal use you would skip this step.
#' old <- Sys.getenv("R_USER_CACHE_DIR", unset = NA)
#' Sys.setenv(R_USER_CACHE_DIR = tempdir())
#'
#' cache <- woa_cache_dir()
#' file.create(file.path(cache, "woa23_decav_t00_01.nc"))
#' list.files(cache)
#'
#' # confirm = FALSE deletes without prompting (e.g. from a script)
#' woa_cache_clear(confirm = FALSE)
#' dir.exists(cache)
#'
#' # The cache is recreated empty by the next call that needs it
#' woa_cache_dir()
#'
#' if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else
#'   Sys.setenv(R_USER_CACHE_DIR = old)
#'
#' \dontrun{
#' # Called with no arguments it asks for confirmation when interactive
#' woa_cache_clear()
#' }
#'
#' @export
woa_cache_clear <- function(confirm = TRUE) {
  path <- woa_cache_dir()
  if (confirm && interactive()) {
    ans <- readline(sprintf("Delete all cached WOA files in %s? [y/N]: ", path))
    if (!tolower(ans) %in% c("y", "yes")) {
      message("Cancelled.")
      return(invisible(FALSE))
    }
  }
  unlink(path, recursive = TRUE, force = TRUE)
  invisible(TRUE)
}

# Internal: accepted variable names and the URL/filename components each maps
# to. `code` is the one-letter code used both in WOA filenames and in the
# `{code}_{field}` variable names inside the netCDF files (such as `t_an`).
# Note that codes are case-sensitive: "o"/"O" and "i"/"I" are different
# variables.
.woa_variables <- function() {
  data.frame(
    name = c("temperature", "salinity", "dissolved_oxygen",
             "oxygen_saturation", "AOU", "nitrate", "phosphate",
             "silicate", "density"),
    dir = c("temperature", "salinity", "oxygen",
            "o2sat", "AOU", "nitrate", "phosphate",
            "silicate", "density"),
    code = c("t", "s", "o",
             "O", "A", "n", "p",
             "i", "I"),
    decade = c("decav", "decav", "all",
               "all", "all", "all", "all",
               "all", "decav"),
    stringsAsFactors = FALSE
  )
}

# Internal: map variable name to WOA URL/filename components
.woa_variable_spec <- function(variable) {
  specs <- .woa_variables()
  if (!variable %in% specs$name) {
    stop("Unknown variable '", variable,
         "'. Supported: ", toString(specs$name))
  }
  specs[specs$name == variable,]
}

# Internal: map resolution to URL dir + filename code
.woa_resolution_spec <- function(resolution) {
  res <- as.character(resolution)
  specs <- list(
    "0.25" = list(dir = "0.25", code = "04"),
    "1"    = list(dir = "1.00", code = "01"),
    "1.00" = list(dir = "1.00", code = "01"),
    "5"    = list(dir = "5.00", code = "5d")
  )
  if (!res %in% names(specs)) {
    stop("Unknown resolution '", resolution, "'. Supported: 0.25, 1, 5.")
  }
  specs[[res]]
}

# Internal: expand period into one or more 2-digit period codes
.woa_period_codes <- function(period) {
  if (is.character(period) && length(period) == 1) {
    if (period == "annual") return("00")
    if (period == "monthly") return(sprintf("%02d", 1:12))
    if (period == "seasonal") return(sprintf("%02d", 13:16))
  }
  if (is.numeric(period)) {
    if (any(period < 0 | period > 16)) {
      stop("Numeric period must be 0 (annual), 1:12 (monthly), ",
           "or 13:16 (seasonal).")
    }
    return(sprintf("%02d", period))
  }
  stop("period must be 'annual', 'monthly', 'seasonal', or a numeric 0-16.")
}

# Internal: one-time interactive consent for writing to the persistent cache.
# CRAN Repository Policy requires explicit user confirmation before writing to
# user filespace outside tempdir(). A sentinel file records consent so the
# prompt only fires once per cache directory.
.woa_cache_consent <- function(cache_dir) {
  sentinel <- file.path(cache_dir, ".consent")
  if (file.exists(sentinel)) return(invisible(TRUE))

  msg <- paste0(
    "ocean3d will cache downloaded WOA NetCDF files in:\n  ",
    cache_dir, "\n",
    "A full WOA set (temperature + oxygen, annual + monthly, 0.25 deg) ",
    "can exceed 10 GB.\n",
    "Pass `output_dir` to use a different location, or call ",
    "woa_cache_clear() to reclaim space later."
  )

  if (!interactive()) {
    stop(msg,
         "\nNon-interactive session: pass `output_dir` explicitly, or run ",
         "woa_download() once interactively to record consent.")
  }

  message(msg)
  ans <- readline("Proceed with caching here? [y/N]: ")
  if (!tolower(ans) %in% c("y", "yes")) {
    stop("Cache consent declined.")
  }
  file.create(sentinel)
  invisible(TRUE)
}

# Internal: remote file sizes in MB, from HEAD requests sent together. All of
# them share one time limit in seconds, so a server that doesn't answer can't
# hold up a cached file. Gives NA for a file whose request fails (such as a
# 404, whose Content-Length is that of the error page), isn't answered in time
# or doesn't report Content-Length (unusual for static NCEI files).
.woa_remote_size_mb <- function(urls, timeout = 5) {
  sizes <- rep(NA_real_, length(urls))
  pool <- curl::new_pool()
  lapply(seq_along(urls), function(i) {
    curl::multi_add(
      curl::new_handle(url = urls[i], nobody = TRUE),
      done = function(resp) {
        len <- curl::parse_headers_list(resp$headers)[["content-length"]]
        if (resp$status_code == 200L && !is.null(len)) {
          sizes[i] <<- as.numeric(len) / 1024^2
        }
      },
      pool = pool
    )
  })
  curl::multi_run(timeout = timeout, pool = pool)
  replace(sizes, sizes %in% 0, NA_real_)
}

#' Download a WOA NetCDF file (with caching)
#'
#' Download World Ocean Atlas 2023 NetCDF files from NOAA's NCEI archive,
#' <https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/>.
#' Files are cached in [woa_cache_dir()] (or a user-supplied `output_dir`) and
#' skipped on subsequent calls unless `force = TRUE`.
#'
#' On first use of the persistent cache in an interactive session, the function
#' prompts for consent to write to user filespace (per CRAN Repository Policy).
#' When the `curl` package is available, the estimated size of each remote
#' file is reported before downloading. A full set of WOA files can be many
#' gigabytes — supply `output_dir` to direct the cache elsewhere (HPC scratch,
#' external drive, etc.).
#'
#' @section When the server doesn't answer:
#' The size of a cached file is compared with the size on the server, and a
#' truncated file is downloaded again. If the server gives no size within 5
#' seconds, the cached file is used as it is.
#'
#' A download stops with an error if the server can't be reached within 15
#' seconds or sends nothing for 60 seconds. There is no limit on the total
#' time, so a large file on a slow connection can finish. Each file is saved
#' under its final name only once it is complete, so if a download with
#' `force = TRUE` fails, the cached file is kept.
#'
#' @section Reading the files:
#' Describe a downloaded file with [as_proxy()], naming the field's variable,
#' then read it with [as_voxel()]. Crop the proxy to your area first with
#' `terra::crop()`, so that only those cells are read from the file. Each
#' file holds one variable per statistical field, named `{code}_{field}`, such
#' as `t_an` for the objectively analyzed temperature. Leave out `var` and
#' [as_proxy()] lists the file's variables.
#'
#' The variable codes are `t` (temperature), `s` (salinity), `o` (dissolved
#' oxygen), `O` (oxygen saturation), `A` (AOU), `n` (nitrate), `p`
#' (phosphate), `i` (silicate) and `I` (density). The field codes are `an`
#' (objectively analyzed climatology), `mn` (statistical mean), `dd` (number
#' of observations), `sd` (standard deviation), `se` (standard error), `oa`
#' (statistical mean minus the objectively analyzed mean), `ma` (the period's
#' objectively analyzed mean minus the annual one), `gp` (number of grid
#' squares with a statistical mean within the radius of influence), `sdo`
#' (objectively analyzed standard deviation) and `sea` (standard error of the
#' analysis). The article "Working with World Ocean Atlas data", on the
#' package website, shows each step. See the WOA 2023 Product Documentation:
#' <https://repository.library.noaa.gov/view/noaa/70581>.
#'
#' The voxel carries WOA's own depth bounds ([depth_bounds()]), its CRS
#' (EPSG:4326) and no date, since a WOA file is a climatology for one period.
#' For the same reason, the 12 monthly (or 4 seasonal) files can't be joined
#' as one series with [as_proxy()]: open each file on its own.
#' Because the voxel has depth bounds, the `bounds` argument of [volume()],
#' [mask()] and the other 3D functions doesn't apply to it. WOA's bounds are
#' halfway between its standard levels, which is what their default,
#' `bounds = "midpoint"`, gives.
#'
#' @param variable Character. One of `"temperature"`, `"salinity"`,
#'   `"dissolved_oxygen"`, `"oxygen_saturation"`, `"AOU"`, `"nitrate"`,
#'   `"phosphate"`, `"silicate"`, `"density"`.
#' @param period Character or numeric. `"annual"` (default), `"monthly"`
#'   (all 12 months), `"seasonal"` (4 seasons), or a numeric vector where 0 =
#'   annual, 1:12 = monthly, 13:16 = seasonal.
#' @param resolution Character or numeric. `"0.25"` (default), `"1"`, or `"5"`
#'   degrees.
#' @param decade Character. Decade code (e.g. `"decav"`, `"all"`). Defaults to
#'   the canonical decade for the variable.
#' @param output_dir Character. Destination directory. Defaults to
#'   [woa_cache_dir()].
#' @param force Logical. If `TRUE`, re-download even if the file exists.
#'   Default `FALSE`.
#' @param quiet Logical. Suppress download progress. Default `FALSE`.
#'
#' @returns Character vector of paths to downloaded .nc files.
#' @examples
#' \dontrun{
#' # Annual temperature climatology at 1-degree resolution, cached in a
#' # temporary directory so nothing is written to user filespace
#' tmp <- file.path(tempdir(), "woa")
#' f <- woa_download("temperature", period = "annual", resolution = "1",
#'                   output_dir = tmp)
#'
#' # Describe the objectively analyzed mean without reading it, crop it to a
#' # study area, and read only that area as a SpatVoxel
#' temp <- as_proxy(f, var = "t_an")
#' v <- as_voxel(terra::crop(temp, terra::ext(-20, -10, 30, 40)))
#' depth_bounds(v)
#'
#' # All 12 monthly files, downloaded in parallel, into the default cache
#' monthly <- woa_download("temperature", period = "monthly",
#'                         resolution = "1")
#' length(monthly)
#'
#' # Specific periods: 0 = annual, 1:12 = monthly, 13:16 = seasonal
#' winter <- woa_download("dissolved_oxygen", period = 13, resolution = "1")
#'
#' # Other variables use their own canonical decade codes. Note that
#' # 0.25-degree files are large (~1 GB each for salinity).
#' sal <- woa_download("salinity", period = "annual", resolution = "0.25")
#'
#' # Re-download a file that is already cached
#' f <- woa_download("temperature", period = "annual", resolution = "1",
#'                   output_dir = tmp, force = TRUE, quiet = TRUE)
#' }
#'
#' @export
woa_download <- function(variable,
                         period = "annual",
                         resolution = "0.25",
                         decade = NULL,
                         output_dir = NULL,
                         force = FALSE,
                         quiet = FALSE) {
  vspec <- .woa_variable_spec(variable)
  rspec <- .woa_resolution_spec(resolution)
  period_codes <- .woa_period_codes(period)
  if (is.null(decade)) decade <- vspec$decade

  using_default_cache <- is.null(output_dir)
  if (using_default_cache) output_dir <- woa_cache_dir()
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  # Only gate consent on the persistent default cache — user-supplied paths
  # are an explicit opt-in already.
  if (using_default_cache) .woa_cache_consent(output_dir)
  base <- "https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA"
  plan <- lapply(period_codes, function(pc) {
    filename <- sprintf("woa23_%s_%s%s_%s.nc",
                        decade, vspec$code, pc, rspec$code)
    list(
      url = sprintf("%s/%s/netcdf/%s/%s/%s",
                    base, vspec$dir, decade, rspec$dir, filename),
      dest = file.path(output_dir, filename),
      filename = filename
    )
  })

  # Partition into already-cached vs. needs-download. Re-download any cached
  # file whose size disagrees with the remote (i.e., truncated from a prior
  # interrupted run).
  dests <- vapply(plan, `[[`, character(1), "dest")
  urls <- vapply(plan, `[[`, character(1), "url")
  cached <- !force & file.exists(dests) & file.size(dests) > 0
  remote_mb <- rep(NA_real_, length(plan))
  remote_mb[cached] <- .woa_remote_size_mb(urls[cached])
  for (i in which(cached)) {
    local_mb <- file.size(dests[i]) / 1024^2
    if (is.na(remote_mb[i]) || abs(local_mb - remote_mb[i]) < 1) {
      if (!quiet) message("Cached: ", plan[[i]]$filename)
      next
    }
    if (!quiet) {
      message(sprintf(
        "Cached file is truncated (%.1f / %.1f MB); re-downloading: %s",
        local_mb, remote_mb[i], plan[[i]]$filename
      ))
    }
    # Remove it now: if the download fails, a later call that gets no size from
    # the server would return the truncated file.
    file.remove(dests[i])
    cached[i] <- FALSE
  }

  if (!all(cached)) .woa_fetch(plan[!cached], quiet = quiet)

  dests
}

# Internal: download one or more files concurrently via curl::multi_download.
# Each goes to a ".part" file next to its destination and is renamed once
# complete, so a failed download leaves no partial file and keeps the file it
# would have replaced. The time limits apply to connecting and to receiving
# nothing, not to the whole download, which can take hours for a 1 GB file.
# multiplex = FALSE opens the connections at once: otherwise curl holds the
# other files back until the first one's server answers.
.woa_fetch <- function(items, quiet = FALSE) {
  urls <- vapply(items, `[[`, character(1), "url")
  dests <- vapply(items, `[[`, character(1), "dest")
  filenames <- vapply(items, `[[`, character(1), "filename")

  if (!quiet) {
    if (length(items) == 1) {
      size_mb <- .woa_remote_size_mb(urls)
      size_str <- if (is.na(size_mb)) "unknown size" else
        sprintf("%.1f MB", size_mb)
      message("Downloading (", size_str, "): ", filenames)
    } else {
      message("Downloading ", length(items), " files in parallel:")
      for (fn in filenames) message("  - ", fn)
    }
  }

  parts <- paste0(dests, ".part")
  on.exit(unlink(parts))
  res <- curl::multi_download(
    urls, destfiles = parts, progress = !quiet, multiplex = FALSE,
    connecttimeout = 15L, low_speed_limit = 1L, low_speed_time = 60L
  )

  # An HTTP error page also counts as a success for multi_download(), and
  # `success` is NA for a download the user interrupted.
  ok <- res$success %in% TRUE & res$status_code == 200 &
    file.exists(parts) & !file.size(parts) %in% 0
  file.rename(parts[ok], dests[ok])

  if (!all(ok)) {
    reason <- ifelse(
      is.na(res$success), "interrupted",
      ifelse(res$success, paste("HTTP status", res$status_code),
             gsub("\\s+", " ", res$error))
    )
    header <- glue::glue("Download failed for {sum(!ok)} of {length(ok)} ",
                         "file(s) from {dirname(urls[!ok][1])}:")
    rlang::abort(
      paste(c(header, paste0("  ", filenames, " (", reason, ")")[!ok]),
            collapse = "\n"),
      class = "ocean3d_error_woa_download", call = NULL
    )
  }
  invisible(dests)
}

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
# variables. `file_code` replaces `code` in the names of the saved files, so
# that they also differ on disks that ignore case (macOS and Windows).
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
    file_code = c("t", "s", "o",
                  "o2sat", "A", "n", "p",
                  "i", "density"),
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

# Internal: remote file sizes in bytes, from HEAD requests sent together. All of
# them share one time limit in seconds, so a server that doesn't answer can't
# hold up a cached file. Gives NA for a file whose request fails (such as a
# 404, whose Content-Length is that of the error page), isn't answered in time
# or doesn't report Content-Length (unusual for static NCEI files).
.woa_remote_size <- function(urls, timeout = 5) {
  # An environment, so that the callbacks can change what it holds.
  state <- new.env()
  state$sizes <- rep(NA_real_, length(urls))
  pool <- curl::new_pool()
  lapply(seq_along(urls), function(i) {
    curl::multi_add(
      curl::new_handle(url = urls[i], nobody = TRUE),
      done = function(resp) {
        len <- curl::parse_headers_list(resp$headers)[["content-length"]]
        if (resp$status_code == 200L && !is.null(len)) {
          state$sizes[i] <- as.numeric(len)
        }
      },
      pool = pool
    )
  })
  curl::multi_run(timeout = timeout, pool = pool)
  replace(state$sizes, state$sizes %in% 0, NA_real_)
}

#' Download a WOA NetCDF file (with caching)
#'
#' Download World Ocean Atlas 2023 NetCDF files from NOAA's NCEI archive,
#' <https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/>.
#' Files are cached in [woa_cache_dir()] (or a user-supplied `output_dir`) and
#' not downloaded again unless `force = TRUE` or the cached file is incomplete.
#'
#' The first time you use the default cache in an interactive session, you're
#' asked for permission to save files there. The size of each file is reported
#' before it is downloaded. A full set of WOA files can be many gigabytes —
#' supply `output_dir` to direct the cache elsewhere (HPC scratch, external
#' drive, etc.).
#'
#' @section Incomplete files and failed downloads:
#' Before a cached file is used, its size is compared with the size on the
#' server. If the cached file is smaller, it is incomplete and is downloaded
#' again. If the server gives no size within 5 seconds, the cached file is used
#' without this check, and a message says so (unless `quiet = TRUE`). If you
#' then can't open it, download it again with `force = TRUE`.
#'
#' A download stops with an error if the server can't be reached within 15
#' seconds or sends nothing for 60 seconds. There is no limit on the total
#' time, so a large file on a slow connection can finish.
#'
#' If a download fails, run the same call again, later if the server is down.
#' Files that finished are kept in the cache. A file that failed starts again
#' from the beginning. A cached file is replaced only once its new copy is
#' complete and is a netCDF file, not a web page such as a maintenance notice.
#' So if a download with `force = TRUE` fails, you can still use the
#' cached file by calling `woa_download()` without `force`.
#'
#' Until it is complete, a download has a name ending in `.part`. If R is
#' closed or crashes during a download, that file stays in the folder. You can
#' delete it once no other R session is downloading there.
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
#' @param force Logical. If `TRUE`, download files again even if they are
#'   cached. A cached file is replaced only once its new copy is complete.
#'   Default `FALSE`.
#' @param quiet Logical. Suppress messages and download progress. Default
#'   `FALSE`.
#'
#' @returns Character vector of paths to downloaded .nc files. The files have
#'   NOAA's names, except that oxygen saturation has `o2sat` in place of `O`
#'   (such as `woa23_all_o2sat00_01.nc`). On disks that ignore case, NOAA's name
#'   would be the same as that of the dissolved oxygen file.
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
    name <- "woa23_%s_%s%s_%s.nc"
    filename <- sprintf(name, decade, vspec$file_code, pc, rspec$code)
    list(
      url = sprintf(paste0("%s/%s/netcdf/%s/%s/", name),
                    base, vspec$dir, decade, rspec$dir,
                    decade, vspec$code, pc, rspec$code),
      dest = file.path(output_dir, filename),
      filename = filename
    )
  })

  # Use the cached files, except any smaller than on the server, which are left
  # from an interrupted download. A larger one is kept: an interrupted download
  # can't make it, and the size may be that of a notice page.
  dests <- vapply(plan, `[[`, character(1), "dest")
  urls <- vapply(plan, `[[`, character(1), "url")
  cached <- !force & file.exists(dests) & file.size(dests) > 0
  remote <- rep(NA_real_, length(plan))
  remote[cached] <- .woa_remote_size(urls[cached])
  incomplete <- cached & !is.na(remote) & file.size(dests) < remote
  if (!quiet) {
    for (i in which(cached)) {
      message(if (incomplete[i]) {
        sprintf("Cached file is incomplete (%.1f of %.1f MB): ",
                file.size(dests[i]) / 1024^2, remote[i] / 1024^2)
      } else if (is.na(remote[i])) {
        "Cached (the server gave no size, so the file wasn't checked): "
      } else {
        "Cached: "
      }, plan[[i]]$filename)
    }
  }

  fetch <- !cached | incomplete
  if (any(fetch)) {
    .woa_fetch(plan[fetch], incomplete = incomplete[fetch], quiet = quiet)
  }

  dests
}

# Internal: download one or more files at the same time. Each goes to its own
# ".part" file, with a unique name because another R session may be downloading
# the same file, and gets its final name as soon as it is complete. So a failed
# download keeps the file it would have replaced, and the files that finished
# are kept if R is killed. curl::multi_download() can't do this: it doesn't
# report failed writes, and returns only once the last file ends.
#
# The time limits apply to connecting and to receiving nothing, not to the
# whole download, which can take hours for a 1 GB file. multiplex = FALSE opens
# the connections at once: otherwise curl holds the other files back until the
# first one's server answers.
#
# `incomplete` says which files have an incomplete cached copy.
.woa_fetch <- function(items, incomplete, quiet = FALSE) {
  urls <- vapply(items, `[[`, character(1), "url")
  dests <- vapply(items, `[[`, character(1), "dest")
  filenames <- vapply(items, `[[`, character(1), "filename")

  if (!quiet) {
    size_mb <- .woa_remote_size(urls) / 1024^2
    size_str <- ifelse(is.na(size_mb), "unknown size",
                       sprintf("%.1f MB", size_mb))
    for (line in paste0("Downloading (", size_str, "): ", filenames)) {
      message(line)
    }
  }

  parts <- tempfile(paste0(filenames, "-"), tmpdir = dirname(dests),
                    fileext = ".part")
  cons <- lapply(parts, file, open = "wb")
  # An environment, so that the callbacks can change what it holds.
  state <- new.env()
  state$open <- rep(TRUE, length(items))
  state$received <- numeric(length(items))
  state$problem <- rep(NA_character_, length(items))
  on.exit({
    for (con in cons[state$open]) close(con)
    unlink(parts)
  })
  not_written <- "the file couldn't be written in full, is the disk full?"
  # The first bytes of a netCDF-4 file, as all WOA 2023 files are. A web page
  # sent with status 200, such as a maintenance notice, doesn't have them.
  netcdf4 <- as.raw(c(0x89, 0x48, 0x44, 0x46))
  pool <- curl::new_pool(multiplex = FALSE)

  lapply(seq_along(items), function(i) {
    curl::multi_add(
      curl::new_handle(url = urls[i], connecttimeout = 15L,
                       low_speed_limit = 1L, low_speed_time = 60L),
      data = function(buf, ...) {
        state$received[i] <- state$received[i] + length(buf)
        # A failed write is only a warning. The error makes curl stop this
        # download and call `fail`.
        tryCatch(writeBin(buf, cons[[i]]), warning = function(w) {
          state$problem[i] <- not_written
          stop(conditionMessage(w), call. = FALSE)
        })
      },
      done = function(resp) {
        close(cons[[i]])
        state$open[i] <- FALSE
        status <- resp$status_code
        state$problem[i] <- if (status == 404) {
          "file not found on the server, HTTP status 404"
        } else if (status >= 500) {
          paste("server error, HTTP status", status)
        } else if (status != 200) {
          paste("HTTP status", status)
        } else if (state$received[i] == 0) {
          "the server sent an empty file"
        } else if (file.size(parts[i]) != state$received[i]) {
          not_written
        } else if (!identical(readBin(parts[i], "raw", 4), netcdf4)) {
          "the server didn't send a netCDF file"
        } else if (!suppressWarnings(file.rename(parts[i], dests[i]))) {
          "the file couldn't be saved, is it open in another program?"
        } else {
          NA_character_
        }
      },
      fail = function(message) {
        if (is.na(state$problem[i])) {
          state$problem[i] <- gsub("\\s+", " ", message)
        }
      },
      pool = pool
    )
  })
  while (curl::multi_run(timeout = 1, pool = pool)$pending > 0) {
    if (!quiet && interactive()) {
      message(sprintf("\rDownloaded %.1f MB", sum(state$received) / 1024^2),
              appendLF = FALSE)
    }
  }
  if (!quiet && interactive()) message()

  failed <- !is.na(state$problem)
  if (any(failed)) {
    header <- glue::glue("Download failed for {sum(failed)} of ",
                         "{length(items)} file(s) from ",
                         "{dirname(urls[failed][1])}:")
    unusable <- ifelse(incomplete, "; the cached copy is incomplete", "")
    lines <- paste0("  ", filenames, " (", state$problem, unusable, ")")
    advice <- paste("Files that finished downloading are saved. Run the same",
                    "call again to retry, later if the server is down.")
    rlang::abort(
      paste(c(header, lines[failed], advice), collapse = "\n"),
      class = "ocean3d_error_woa_download", call = NULL
    )
  }
  invisible(dests)
}

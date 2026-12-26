test_that("woa_cache_dir returns the same writable path on each call", {
  # A temporary folder, so that the user's own cache isn't touched.
  old <- Sys.getenv("R_USER_CACHE_DIR", unset = NA)
  on.exit({
    if (is.na(old)) {
      Sys.unsetenv("R_USER_CACHE_DIR")
    } else {
      Sys.setenv(R_USER_CACHE_DIR = old)
    }
  })
  root <- tempfile("cache_")
  Sys.setenv(R_USER_CACHE_DIR = root)

  path <- woa_cache_dir()
  expect_true(startsWith(path, root))
  expect_true(dir.exists(path))
  test_file <- file.path(path, ".write_test")
  writeLines("ok", test_file)
  expect_true(file.exists(test_file))
  expect_identical(woa_cache_dir(), path)
})

test_that("woa_download errors on an unknown variable, resolution or period", {
  # `args` go to woa_download().
  cases <- list(
    list(label = "unknown variable",
         args = list("nonsense_variable", period = "annual"),
         pattern = "Unknown variable"),
    # NCEI has no WOA 2023 density files (#217).
    list(label = "density",
         args = list("density"),
         pattern = "Unknown variable 'density'. Supported: temperature"),
    list(label = "unknown resolution",
         args = list("temperature", resolution = "7"),
         pattern = "Unknown resolution"),
    list(label = "unknown period name",
         args = list("temperature", period = "yearly"),
         pattern = "period must be"),
    list(label = "unknown period number",
         args = list("temperature", period = 99),
         pattern = "Numeric period")
  )
  for (case in cases) {
    expect_error(do.call(woa_download, case$args), case$pattern,
                 label = case$label)
  }
})

# Stands in for curl's downloads and the HEAD requests, so no request reaches
# NCEI. Every file is `size` bytes, and the server reports `remote` bytes.
# `response` says how a file's download ends, by file name: an HTTP status, or
# "stalled" (no response), "short" (fewer bytes reach the disk than arrived),
# "page" (a web page with status 200) or "killed" (R stops during the download).
# Other files get status 200 and start with the signature of a netCDF-4 file.
local_mocked_woa <- function(size = 1024, remote = size, response = list(),
                             env = parent.frame()) {
  log <- new.env()
  log$urls <- character()
  testthat::local_mocked_bindings(
    new_handle = function(url, ...) list(url = url, options = list(...)),
    multi_add = function(handle, data, done, fail, ...) {
      log$urls <- c(log$urls, handle$url)
      log$options <- handle$options
      result <- response[[basename(handle$url)]]
      if (is.null(result)) result <- 200
      switch(
        as.character(result),
        stalled = fail("Operation too\nslow"),
        killed = stop("R was killed"),
        short = {
          # An integer takes 4 bytes on disk but counts as 1, so the file's
          # size doesn't match what arrived.
          data(1:100, FALSE)
          done(list(status_code = 200))
        },
        page = {
          data(charToRaw("<html>Down for maintenance</html>"), FALSE)
          done(list(status_code = 200))
        },
        {
          content <- raw(if (result == 200) size else 100)
          content[1:4] <- as.raw(c(0x89, 0x48, 0x44, 0x46))
          data(content, FALSE)
          done(list(status_code = result))
        }
      )
    },
    multi_run = function(...) list(pending = 0),
    .package = "curl", .env = env
  )
  testthat::local_mocked_bindings(
    .woa_remote_size = function(urls, ...) rep(remote, length(urls)),
    .env = env
  )
  log
}

test_that("woa_download caches files and skips re-download", {
  log <- local_mocked_woa()
  tmp <- tempfile("woa_")
  expect_message(
    path <- woa_download("temperature", period = "annual", resolution = "1",
                         output_dir = tmp),
    "Downloading (0.0 MB): woa23_decav_t00_01.nc", fixed = TRUE
  )
  expect_identical(list.files(tmp), "woa23_decav_t00_01.nc")
  expect_identical(path, file.path(tmp, "woa23_decav_t00_01.nc"))
  expect_length(log$urls, 1)
  # A stalled download is stopped, but the total time has no limit.
  expect_true(all(c("connecttimeout", "low_speed_limit", "low_speed_time") %in%
                    names(log$options)))
  expect_false("timeout" %in% names(log$options))

  # The second call finds the file cached at the remote size.
  expect_message(
    path2 <- woa_download("temperature", period = "annual", resolution = "1",
                          output_dir = tmp),
    "Cached: woa23_decav_t00_01.nc", fixed = TRUE
  )
  expect_identical(path2, path)
  expect_length(log$urls, 1)
})

test_that("woa_download builds the NCEI URL for each resolution", {
  # Checked against the NCEI archive with HEAD requests in #215.
  base <- paste0("https://www.ncei.noaa.gov/data/oceans/woa/WOA23/DATA/",
                 "temperature/netcdf/decav/")
  cases <- list(
    list(resolution = "0.25", url = "0.25/woa23_decav_t00_04.nc"),
    list(resolution = 0.25, url = "0.25/woa23_decav_t00_04.nc"),
    list(resolution = "1", url = "1.00/woa23_decav_t00_01.nc"),
    list(resolution = "1.00", url = "1.00/woa23_decav_t00_01.nc"),
    list(resolution = 1, url = "1.00/woa23_decav_t00_01.nc"),
    list(resolution = "5", url = "5.00/woa23_decav_t00_5d.nc"),
    list(resolution = 5, url = "5.00/woa23_decav_t00_5d.nc")
  )
  log <- local_mocked_woa()
  for (case in cases) {
    log$urls <- character()
    woa_download("temperature", resolution = case$resolution,
                 output_dir = tempfile("woa_"), quiet = TRUE)
    expect_identical(log$urls, paste0(base, case$url),
                     label = paste("resolution", case$resolution))
  }
})

test_that("each variable has its own local file when case is ignored", {
  log <- local_mocked_woa()
  tmp <- tempfile("woa_")
  paths <- vapply(.woa_variables()$name, woa_download, character(1),
                  resolution = "1", output_dir = tmp, quiet = TRUE)
  expect_identical(anyDuplicated(tolower(paths)), 0L)
  expect_length(log$urls, length(paths))

  # Existing oxygen files are still found, and the URLs keep NCEI's names.
  expect_identical(basename(paths[["dissolved_oxygen"]]), "woa23_all_o00_01.nc")
  expect_identical(basename(paths[["oxygen_saturation"]]),
                   "woa23_all_o2sat00_01.nc")
  expect_true(all(c("woa23_all_o00_01.nc", "woa23_all_O00_01.nc") %in%
                    basename(log$urls)))
})

test_that("woa_download uses a cached file when the server gives no size", {
  log <- local_mocked_woa(remote = NA_real_)
  tmp <- tempfile("woa_")
  expect_message(
    path <- woa_download("temperature", resolution = "1", output_dir = tmp),
    "Downloading (unknown size): woa23_decav_t00_01.nc", fixed = TRUE
  )
  expect_message(
    woa_download("temperature", resolution = "1", output_dir = tmp),
    paste("Cached (the server gave no size, so the file wasn't checked):",
          "woa23_decav_t00_01.nc"), fixed = TRUE
  )
  expect_length(log$urls, 1)
  expect_identical(file.size(path), 1024)
})

test_that("woa_download downloads only the incomplete files again", {
  log <- local_mocked_woa(size = 3 * 1024^2)
  tmp <- tempfile("woa_")
  paths <- woa_download("temperature", period = 1:4, resolution = "1",
                        output_dir = tmp, quiet = TRUE)
  # One byte short is incomplete. A larger file isn't: the size may be that of
  # a notice page.
  writeBin(raw(3 * 1024^2 - 1), paths[2])
  writeBin(raw(1024^2), paths[3])
  writeBin(raw(3 * 1024^2 + 1), paths[4])
  log$urls <- character()
  expect_message(
    again <- woa_download("temperature", period = 1:4, resolution = "1",
                          output_dir = tmp),
    "incomplete (1.0 of 3.0 MB): woa23_decav_t03_01.nc", fixed = TRUE
  )
  expect_identical(again, paths)
  expect_identical(basename(log$urls),
                   c("woa23_decav_t02_01.nc", "woa23_decav_t03_01.nc"))
  expect_identical(file.size(paths), 3 * 1024^2 + c(0, 0, 0, 1))
})

test_that("a failed download saves nothing and keeps the cached file", {
  jan <- "woa23_decav_t01_01.nc"
  feb <- "woa23_decav_t02_01.nc"
  cases <- list(
    list(result = "stalled", pattern = "Operation too slow"),
    list(result = "short", pattern = "the file couldn't be written in full"),
    list(result = "page", pattern = "the server didn't send a netCDF file"),
    list(result = 404, pattern = "file not found on the server"),
    list(result = 503, pattern = "server error, HTTP status 503"),
    list(result = 403, pattern = "HTTP status 403")
  )
  for (case in cases) {
    label <- paste("result", case$result)
    local({
      local_mocked_woa(response = setNames(list(case$result), feb))
      tmp <- tempfile("woa_")
      download <- function(...) {
        woa_download("temperature", period = 1:2, resolution = "1",
                     output_dir = tmp, quiet = TRUE, ...)
      }
      error <- expect_error(download(), class = "ocean3d_error_woa_download",
                            label = label)
      expect_match(conditionMessage(error), "1 of 2 file", label = label)
      expect_match(conditionMessage(error),
                   paste0(feb, " (", case$pattern), fixed = TRUE,
                   label = label)
      expect_match(conditionMessage(error), "again to retry", label = label)
      # January is saved, and no temporary file is left.
      expect_identical(list.files(tmp), jan, label = label)

      # A complete cached file is kept when `force = TRUE` fails.
      writeBin(raw(1024), file.path(tmp, feb))
      expect_error(download(force = TRUE), feb,
                   class = "ocean3d_error_woa_download", label = label)
      expect_identical(file.size(file.path(tmp, feb)), 1024, label = label)
      expect_identical(list.files(tmp), c(jan, feb), label = label)
    })
  }
})

test_that("an incomplete cached file is kept but never returned as good", {
  name <- "woa23_decav_t00_01.nc"
  local_mocked_woa(response = setNames(list("stalled"), name))
  tmp <- tempfile("woa_")
  dir.create(tmp)
  writeBin(raw(500), file.path(tmp, name))
  # The second call finds the same incomplete file and stops again.
  for (call in 1:2) {
    expect_error(
      woa_download("temperature", resolution = "1", output_dir = tmp,
                   quiet = TRUE),
      "the cached copy is incomplete", class = "ocean3d_error_woa_download"
    )
    expect_identical(file.size(file.path(tmp, name)), 500)
  }
})

test_that("woa_download stops when a finished file can't be saved", {
  local_mocked_woa()
  tmp <- tempfile("woa_")
  # A folder with the file's name stands in for a file that is locked.
  dir.create(file.path(tmp, "woa23_decav_t00_01.nc", "x"), recursive = TRUE)
  expect_error(
    woa_download("temperature", resolution = "1", output_dir = tmp,
                 force = TRUE, quiet = TRUE),
    "couldn't be saved", class = "ocean3d_error_woa_download"
  )
  expect_identical(list.files(tmp), "woa23_decav_t00_01.nc")
})

test_that("finished files have their final name before the others end", {
  local_mocked_woa(response = list(woa23_decav_t02_01.nc = "killed"))
  tmp <- tempfile("woa_")
  expect_error(
    woa_download("temperature", period = 1:2, resolution = "1",
                 output_dir = tmp, quiet = TRUE),
    "R was killed"
  )
  expect_identical(list.files(tmp), "woa23_decav_t01_01.nc")
})

test_that("a download leaves another session's temporary file alone", {
  local_mocked_woa()
  tmp <- tempfile("woa_")
  dir.create(tmp)
  other <- file.path(tmp, "woa23_decav_t00_01.nc.part")
  writeLines("other session", other)
  woa_download("temperature", resolution = "1", output_dir = tmp, quiet = TRUE)
  expect_identical(readLines(other), "other session")
})

test_that("the size check reads only the size of a file that was found", {
  # A 404 page has its own Content-Length, which isn't the file's size.
  responses <- list(
    list(status_code = 200L, headers = "Content-Length: 3145728\r\n"),
    list(status_code = 404L, headers = "Content-Length: 431\r\n"),
    list(status_code = 200L, headers = "Content-Length: 0\r\n"),
    list(status_code = 200L, headers = "Content-Type: text/plain\r\n")
  )
  n <- 0L
  testthat::local_mocked_bindings(
    multi_add = function(handle, done, ...) {
      n <<- n + 1L
      resp <- responses[[n]]
      resp$headers <- charToRaw(paste0("HTTP/1.1 ", resp$status_code, " X\r\n",
                                       resp$headers, "\r\n"))
      done(resp)
    },
    multi_run = function(...) NULL,
    .package = "curl"
  )
  expect_identical(.woa_remote_size(paste0("http://localhost/", 1:4)),
                   c(3145728, NA, NA, NA))
})

test_that("the size check gives up on a server that never answers", {
  # The socket accepts connections but nothing ever replies.
  server <- NULL
  while (is.null(server)) {
    port <- sample(20000:40000, 1)
    server <- tryCatch(serverSocket(port), error = function(e) NULL)
  }
  on.exit(close(server))
  urls <- sprintf("http://127.0.0.1:%d/%d.nc", port, 1:3)
  elapsed <- system.time(
    sizes <- .woa_remote_size(urls, timeout = 0.3)
  )[["elapsed"]]
  expect_identical(sizes, rep(NA_real_, 3))
  # The files share one limit, rather than waiting for each in turn.
  expect_lt(elapsed, 5)
})

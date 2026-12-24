test_that("woa_cache_dir returns a writable path", {
  path <- woa_cache_dir()
  expect_true(dir.exists(path))
  test_file <- file.path(path, ".write_test")
  writeLines("ok", test_file)
  expect_true(file.exists(test_file))
  unlink(test_file)
})

test_that("woa_cache_dir is stable across calls", {
  expect_identical(woa_cache_dir(), woa_cache_dir())
})

test_that("woa_download errors on an unknown variable, resolution or period", {
  # `args` go to woa_download().
  cases <- list(
    list(label = "unknown variable",
         args = list("nonsense_variable", period = "annual"),
         pattern = "Unknown variable"),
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

# Stands in for curl::multi_download() and the HEAD requests, so no request
# reaches NCEI. Files listed in `status` (by name) get that HTTP status, or no
# response when it is NA. `size` is the size in bytes of every remote file.
local_mocked_woa <- function(size = 1024, status = NULL,
                             head_mb = size / 1024^2,
                             env = parent.frame()) {
  log <- new.env()
  log$urls <- character()
  log$options <- NULL
  testthat::local_mocked_bindings(
    multi_download = function(urls, destfiles, ...) {
      log$urls <- c(log$urls, urls)
      log$options <- list(...)
      code <- rep(200, length(urls))
      known <- basename(urls) %in% names(status)
      code[known] <- status[basename(urls)[known]]
      for (i in which(!is.na(code))) {
        writeBin(raw(if (code[i] == 200) size else 100), destfiles[i])
      }
      data.frame(success = !is.na(code), status_code = code,
                 error = ifelse(is.na(code), "Operation too slow", NA))
    },
    .package = "curl", .env = env
  )
  testthat::local_mocked_bindings(
    .woa_remote_size_mb = function(urls, ...) rep(head_mb, length(urls)),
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
  expect_false(any(c("timeout", "multi_timeout") %in% names(log$options)))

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

test_that("woa_download uses a cached file when the server gives no size", {
  log <- local_mocked_woa(size = 2 * 1024^2, head_mb = NA_real_)
  tmp <- tempfile("woa_")
  expect_message(
    path <- woa_download("temperature", resolution = "1", output_dir = tmp),
    "Downloading (unknown size): woa23_decav_t00_01.nc", fixed = TRUE
  )
  expect_message(
    woa_download("temperature", resolution = "1", output_dir = tmp),
    "Cached: woa23_decav_t00_01.nc", fixed = TRUE
  )
  expect_length(log$urls, 1)
  expect_identical(file.size(path), 2 * 1024^2)
})

test_that("woa_download downloads only the truncated files again", {
  log <- local_mocked_woa(size = 3 * 1024^2)
  tmp <- tempfile("woa_")
  paths <- woa_download("temperature", period = 1:3, resolution = "1",
                        output_dir = tmp, quiet = TRUE)
  writeBin(raw(1024^2), paths[2])
  log$urls <- character()
  expect_message(
    again <- woa_download("temperature", period = 1:3, resolution = "1",
                          output_dir = tmp),
    "truncated (1.0 / 3.0 MB); re-downloading: woa23_decav_t02_01.nc",
    fixed = TRUE
  )
  expect_identical(again, paths)
  expect_identical(basename(log$urls), "woa23_decav_t02_01.nc")
  expect_identical(file.size(paths), rep(3 * 1024^2, 3))
})

test_that("a failed download keeps cached files and saves no error page", {
  jan <- "woa23_decav_t01_01.nc"
  feb <- "woa23_decav_t02_01.nc"
  # `status` is what the server gives for each file, NA for no response.
  cases <- list(
    list(label = "one file, no response", period = 1,
         status = setNames(NA_real_, jan), saved = character(),
         pattern = "1 of 1 file.*t01_01.nc \\(Operation too slow\\)"),
    list(label = "one file, error page", period = 1,
         status = setNames(503, jan), saved = character(),
         pattern = "t01_01.nc \\(HTTP status 503\\)"),
    list(label = "two files, one error page", period = 1:2,
         status = setNames(503, feb), saved = jan,
         pattern = "1 of 2 file.*t02_01.nc \\(HTTP status 503\\)")
  )
  for (case in cases) {
    local({
      local_mocked_woa(status = case$status)
      tmp <- tempfile("woa_")
      download <- function() {
        woa_download("temperature", period = case$period, resolution = "1",
                     output_dir = tmp, force = TRUE, quiet = TRUE)
      }
      expect_error(download(), case$pattern,
                   class = "ocean3d_error_woa_download", label = case$label)
      expect_identical(list.files(tmp), case$saved, label = case$label)

      # With complete files already there, the ones that fail are kept.
      failing <- file.path(tmp, names(case$status))
      writeBin(raw(5000), failing)
      expect_error(download(), class = "ocean3d_error_woa_download",
                   label = case$label)
      expect_identical(file.size(failing), 5000, label = case$label)
    })
  }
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
  expect_identical(.woa_remote_size_mb(paste0("http://localhost/", 1:4)),
                   c(3, NA, NA, NA))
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
    sizes <- .woa_remote_size_mb(urls, timeout = 0.3)
  )[["elapsed"]]
  expect_identical(sizes, rep(NA_real_, 3))
  # The files share one limit, rather than waiting for each in turn.
  expect_lt(elapsed, 5)
})

# Test datasets are served from the netZoo S3 bucket. Each test file downloads
# its own data from the folder named after it: test-<method>.R reads
# netZooR/unittest_datasets/<method>/. A failed download raises instead of
# silently leaving an HTTP error page on disk in place of the data.
# Set NETZOOR_SKIP_DOWNLOADS=true to use files already in tests/testthat/
# instead of downloading them.
S3_BASE_URL <- "https://netzoo.s3.us-east-2.amazonaws.com/netZooR"

netzoo_download <- function(relative_path, dest_dir = ".") {
  url <- paste(S3_BASE_URL, relative_path, sep = "/")
  dest <- file.path(dest_dir, basename(relative_path))
  if (identical(Sys.getenv("NETZOOR_SKIP_DOWNLOADS"), "true")) {
    return(invisible(dest))
  }
  fail <- function(reason) {
    unlink(dest)
    stop("Could not download test data from ", url, ": ", reason, call. = FALSE)
  }
  status <- withCallingHandlers(
    tryCatch(
      utils::download.file(url, dest, quiet = TRUE, mode = "wb"),
      error = function(e) fail(conditionMessage(e))
    ),
    warning = function(w) fail(conditionMessage(w))
  )
  if (!identical(as.integer(status), 0L) || !file.exists(dest) ||
      file.size(dest) == 0) {
    fail("empty or incomplete response")
  }
  invisible(dest)
}

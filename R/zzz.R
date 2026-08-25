## zzz.R - Python backend setup for the eden package
## Stage 1 implementation: uses reticulate to find a Python with torch.
## (Stage 2 will swap this for basilisk for a fully self-contained install.)

.eden_env <- new.env(parent = emptyenv())

#' Set up the Python backend for EDEN
#'
#' Points the package at a Python installation that has torch, numpy and
#' scipy available. Call this once per session before \code{eden_normalize}
#' if automatic detection fails.
#'
#' @param python Optional path to a Python executable (e.g. a conda env's
#'   python). If NULL, reticulate attempts auto-detection.
#' @param required Logical; if TRUE error when Python/torch not found.
#' @return Invisibly TRUE if a working backend with torch is available.
#' @export
eden_setup_python <- function(python = NULL, required = TRUE) {
  if (!is.null(python)) {
    reticulate::use_python(python, required = required)
  }
  ok <- reticulate::py_module_available("torch") &&
        reticulate::py_module_available("numpy")
  if (!ok && required) {
    stop("EDEN needs a Python environment with 'torch' and 'numpy'.\n",
         "Install them (e.g. conda create -n eden python=3.11; ",
         "conda install pytorch numpy -c pytorch), then call\n",
         "  eden_setup_python('/path/to/eden/bin/python')")
  }
  .eden_env$ready <- ok
  invisible(ok)
}

## locate the bundled python source directory inside the installed package
.eden_python_dir <- function() {
  d <- system.file("python", package = "eden")
  if (!nzchar(d)) stop("Bundled EDEN python code not found in package.")
  d
}

## import a bundled module by adding inst/python to sys.path then importing
.eden_import <- function(module) {
  pd <- .eden_python_dir()
  sys <- reticulate::import("sys", convert = FALSE)
  sys$path$insert(0L, pd)
  reticulate::import(module, delay_load = FALSE)
}

## ensure backend is ready, attempting auto-setup once
.eden_require_python <- function() {
  if (isTRUE(.eden_env$ready)) return(invisible(TRUE))
  ok <- tryCatch(eden_setup_python(required = FALSE),
                 error = function(e) FALSE)
  if (!isTRUE(ok)) {
    stop("Python backend not ready. Call eden_setup_python('/path/to/python') ",
         "pointing at an environment with torch + numpy.")
  }
  invisible(TRUE)
}

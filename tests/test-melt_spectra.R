run_melt_spectra_example_test <- function() {
  env <- new.env(parent = globalenv())

  if (requireNamespace("spectacles", quietly = TRUE)) {
    library(spectacles)
    rd <- tools::Rd_db("spectacles")[["melt_spectra.Rd"]]
  } else {
    library(methods)
    library(ggplot2)
    library(reshape2)
    library(plyr)
    library(stringr)

    root <- if (file.exists("R/Spectra-methods.R")) "." else ".."
    r_files <- c(
      "R/spectacles-package.R",
      "R/AAA-Classes.R",
      "R/Spectra-methods.R",
      "R/SpectraDataFrame-methods.R",
      "R/setters.R",
      "R/big_head.R",
      "R/australia.R"
    )
    for (f in r_files) {
      source(file.path(root, f), local = env)
    }
    env$data <- function(..., envir = parent.frame()) {
      dots <- as.character(substitute(list(...)))[-1L]
      for (nm in dots) {
        rda <- file.path(root, "data", paste0(nm, ".rda"))
        if (file.exists(rda)) {
          load(rda, envir = envir)
        } else {
          utils::data(list = nm, envir = envir)
        }
      }
      invisible(dots)
    }
    rd <- file.path(root, "man", "melt_spectra.Rd")
  }

  ex_file <- tempfile(fileext = ".R")
  on.exit(unlink(ex_file), add = TRUE)
  tools::Rd2ex(rd, out = ex_file, commentDontrun = FALSE)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  source(ex_file, local = env)

  stopifnot(exists("p", envir = env))
  built <- ggplot2::ggplot_build(env$p)
  stopifnot(length(built$data) == 1L, nrow(built$data[[1L]]) > 0L)
}

run_melt_spectra_example_test()

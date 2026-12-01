# run.py sets absolute paths so that the same script works from any checkout.
reference_directory <- normalizePath("reference", mustWork = TRUE)
input_directory <- Sys.getenv("ATLAS_DISEASE_INPUT")
output_directory <- Sys.getenv("ATLAS_DISEASE_OUTPUT")
stopifnot(nzchar(input_directory), nzchar(output_directory))
ref <- function(name) file.path(reference_directory, name)
input <- function(name) file.path(input_directory, name)
output <- function(name) file.path(output_directory, name)
output_dir <- function(name) {
  path <- output(name)
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  stopifnot(dir.exists(path))
  path
}


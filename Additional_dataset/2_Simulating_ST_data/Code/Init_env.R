################################################################################
# Initialization file common to all the scripts in the directory
# This script should be included in all the other scripts
#
# loads R libraries, setup paths to different directories
#
# Implemented by Utkarsh Mahamune
# Bioinformatics Laboratory | Amsterdam UMC (Location AMC)
################################################################################

options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 20 * 1024^3)

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
  }
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE)) {
    p <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(p) && nzchar(p)) {
      return(normalizePath(p, winslash = "/", mustWork = TRUE))
    }
  }
  stop("Could not determine script path.")
}

script_path <- get_script_path()
script_dir  <- dirname(script_path)

module_dir  <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
project_dir <- normalizePath(file.path(script_dir, "..", "..", ".."), winslash = "/", mustWork = TRUE)

# Activate the existing project renv from the real project root
renv_activate <- file.path(project_dir, "renv", "activate.R")
if (!file.exists(renv_activate)) {
  stop("Existing renv/activate.R not found at: ", renv_activate)
}

# Activate the existing project-level renv first
old_wd <- getwd()
setwd(project_dir)
Sys.setenv(RENV_PROJECT = project_dir)

source(renv_activate)
renv::load(project = project_dir)

setwd(script_dir)

required_pkgs <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "reticulate",
  "dplyr",
  "purrr",
  "methods",
  "utils",
  "stats"
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))
}

for (pkg in required_pkgs) {
  suppressWarnings(suppressPackageStartupMessages(library(pkg, character.only = TRUE)))
}

Results <- file.path(module_dir, "Results")
Spatial_Data <- file.path(Results, "Spatial_Data")
Settings <- file.path(module_dir, "Settings")

dir.create(Results, recursive = TRUE, showWarnings = FALSE)
dir.create(Spatial_Data, recursive = TRUE, showWarnings = FALSE)
dir.create(Settings, recursive = TRUE, showWarnings = FALSE)

session_file <- file.path(Settings, "sessionInfo.txt")
if (!file.exists(session_file)) {
  utils::capture.output(utils::sessionInfo(), file = session_file)
}
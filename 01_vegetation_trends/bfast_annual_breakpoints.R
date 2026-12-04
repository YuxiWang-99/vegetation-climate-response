# Annual NDVI breakpoint analysis.

run_bfast_annual <- function(input_dir, output_dir, min_segment = 5L,
                             min_nobs = 10L, tol_slope = 1e-4, tol_jump = 1e-4,
                             mask_negative = TRUE, missing = "linear", overwrite = FALSE) {
  if (!exists("run_bfast_stack", mode = "function"))
    stop("Source bfast_trend_classification.R first")
  if (!requireNamespace("terra", quietly = TRUE)) stop("Install terra")
  paths <- list.files(input_dir, "[0-9]{4}_Annual\\.tif$", full.names = TRUE)
  years <- as.integer(sub(".*([0-9]{4})_Annual\\.tif$", "\\1", basename(paths)))
  idx <- order(years)
  paths <- paths[idx]
  years <- years[idx]
  if (length(years) < min_nobs || anyDuplicated(years) || any(diff(years) != 1))
    stop("Provide one file per consecutive year; represent missing years with an NA raster")
  r <- terra::rast(paths)
  if (terra::nlyr(r) != length(years)) stop("Each annual input must have one band")
  result <- run_bfast_stack(r, output_dir, min_segment, min_nobs, tol_slope, tol_jump,
                           missing = missing, nodata = -1, mask_negative = mask_negative,
                           flat_policy = "annual", endpoint_fallback = FALSE, overwrite = overwrite)
  bp <- result[[1]]
  # Index k means last year of the first segment; first post-break year is k+1.
  year_map <- terra::ifel(bp > 0, bp + years[1] - 1, NA)
  terra::writeRaster(year_map, file.path(output_dir, "breakpoint_year.tif"),
                    datatype = "INT4S", overwrite = overwrite)
  utils::write.csv(data.frame(band = seq_along(years), year = years),
                   file.path(output_dir, "year_index.csv"), row.names = FALSE)
  invisible(result)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript bfast_annual_breakpoints.R INPUT_DIR OUTPUT_DIR")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  source(file.path(dirname(normalizePath(script)), "bfast_trend_classification.R"))
  run_bfast_annual(args[1], args[2])
}

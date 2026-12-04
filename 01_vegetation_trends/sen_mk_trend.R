# Pixel-wise annual vegetation trends: Sen slope and Mann-Kendall test.

calc_sen_mk <- function(x, years, min_nobs = 10L) {
  stopifnot(length(x) == length(years), all(is.finite(years)),
            all(diff(years) > 0), min_nobs >= 3)
  keep <- is.finite(x)
  y <- x[keep]
  t <- years[keep]
  if (length(y) < min_nobs) return(c(slope = NA_real_, p_value = NA_real_))
  if (all(y == y[1])) return(c(slope = 0, p_value = 1))
  # Use actual year differences, not compressed observation indices.
  pairs <- utils::combn(seq_along(y), 2L)
  slope <- stats::median((y[pairs[2, ]] - y[pairs[1, ]]) /
                         (t[pairs[2, ]] - t[pairs[1, ]]))
  p <- trend::mk.test(y, continuity = TRUE)$p.value
  c(slope = slope, p_value = as.numeric(p))
}

run_sen_mk <- function(input_dir, output_dir, start_year = 2004L,
                       end_year = 2024L, min_nobs = 10L,
                       alpha = 0.05, tolerance = 1e-6, overwrite = FALSE) {
  stopifnot(start_year <= end_year, min_nobs >= 3, alpha > 0,
            alpha < 1, tolerance >= 0)
  for (p in c("terra", "trend")) if (!requireNamespace(p, quietly = TRUE))
    stop("Install required R package: ", p)
  paths <- list.files(input_dir, "^Clip_NDVI_[0-9]{4}_Annual\\.tif$", full.names = TRUE)
  years <- as.integer(sub("^Clip_NDVI_([0-9]{4})_Annual\\.tif$", "\\1", basename(paths)))
  keep <- years >= start_year & years <= end_year
  paths <- paths[keep]
  years <- years[keep]
  idx <- order(years)
  paths <- paths[idx]
  years <- years[idx]
  if (length(years) < min_nobs || anyDuplicated(years)) stop("Insufficient or duplicate years")
  r <- terra::rast(paths)
  if (terra::nlyr(r) != length(years)) stop("Each annual input must have one band")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  raw <- terra::app(r, function(x) calc_sen_mk(x, years, min_nobs),
                    cores = 1, filename = file.path(output_dir, "sen_mk.tif"),
                    overwrite = overwrite, wopt = list(names = c("slope", "p_value")))
  names(raw) <- c("slope", "p_value")
  s <- raw[[1]]
  p <- raw[[2]]
  cls <- terra::ifel(abs(s) <= tolerance, 3,
          terra::ifel(s < 0, terra::ifel(p < alpha, 1, 2),
                             terra::ifel(p < alpha, 5, 4)))
  cls <- terra::ifel(is.na(s) | is.na(p), NA, cls)
  names(cls) <- "trend_class"
  cls <- terra::writeRaster(cls, file.path(output_dir, "trend_final.tif"),
                             datatype = "INT1U", overwrite = overwrite)
  counts <- terra::freq(cls)
  summary <- data.frame(value = 1:5,
    label = c("Significant decrease", "Non-significant decrease", "Near-zero slope",
              "Non-significant increase", "Significant increase"), count = 0)
  if (!is.null(counts) && nrow(counts) > 0)
    summary$count[match(counts$value, summary$value)] <- counts$count
  summary$percentage <- if (sum(summary$count) > 0)
    100 * summary$count / sum(summary$count) else NA_real_
  utils::write.csv(summary, file.path(output_dir, "trend_stats.csv"), row.names = FALSE)
  invisible(list(statistics = raw, classes = cls, summary = summary))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(2L, 4L)) stop("Usage: Rscript sen_mk_trend.R INPUT_DIR OUTPUT_DIR [START_YEAR END_YEAR]")
  if (length(args) == 2L) run_sen_mk(args[1], args[2]) else
    run_sen_mk(args[1], args[2], as.integer(args[3]), as.integer(args[4]))
}

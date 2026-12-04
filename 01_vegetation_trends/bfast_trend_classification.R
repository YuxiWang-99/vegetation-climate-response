# Single-break BFAST trend analysis on a regularly spaced raster time series.

fit_piecewise <- function(y, bp) {
  n <- length(y)
  if (bp < 2L || bp > n - 2L) return(NULL)
  t <- seq_len(n)
  d <- as.integer(t > bp)
  hinge <- pmax(0, t - bp)
  co <- stats::coef(stats::lm(y ~ t + d + hinge))
  if (any(!is.finite(co))) return(NULL)
  # Jump is the intercept discontinuity at the breakpoint, not a one-step change.
  list(slope1 = unname(co["t"]), slope2 = unname(co["t"] + co["hinge"]),
       jump = unname(co["d"]))
}

classify_break <- function(s1, s2, jump, tol_slope = 1e-4, tol_jump = 1e-4,
                           flat_policy = c("general", "annual")) {
  flat_policy <- match.arg(flat_policy)
  sign_tol <- function(x, tol) if (abs(x) <= tol) 0L else sign(x)
  a <- sign_tol(s1, tol_slope)
  b <- sign_tol(s2, tol_slope)
  j <- sign_tol(jump, tol_jump)
  if (a == 1 && b == -1) return(7L)
  if (a == -1 && b == 1) return(8L)
  if (a == 1 && b == 1) return(if (j == -1) 5L else 3L)
  if (a == -1 && b == -1) return(if (j == 1) 6L else 4L)
  if (flat_policy == "general") {
    if ((a == 0 && b == 1) || (a == 1 && b == 0)) return(3L)
    if ((a == 0 && b == -1) || (a == -1 && b == 0)) return(4L)
  }
  0L
}

analyze_bfast <- function(x, min_segment = 37L, min_nobs = 10L,
                          tol_slope = 1e-4, tol_jump = 1e-4,
                          missing = c("mean", "linear", "reject"),
                          nodata = -1, mask_negative = FALSE,
                          flat_policy = c("general", "annual"),
                          endpoint_fallback = TRUE) {
  missing <- match.arg(missing)
  flat_policy <- match.arg(flat_policy)
  stopifnot(min_segment >= 3, min_nobs >= 3, tol_slope >= 0, tol_jump >= 0)
  invalid <- c(breakpoint = NA_real_, trend_class = NA_real_, slope_before = NA_real_,
               slope_after = NA_real_, jump = NA_real_, status = 1)
  n <- length(x)
  x[!is.finite(x) | x %in% nodata] <- NA_real_
  if (mask_negative) x[!is.na(x) & x < 0] <- NA_real_
  good <- which(!is.na(x))
  if (length(good) < min_nobs) return(invalid)
  if (anyNA(x)) {
    if (missing == "reject") return(invalid)
    if (missing == "mean") x[is.na(x)] <- mean(x, na.rm = TRUE)
    if (missing == "linear") x <- stats::approx(good, x[good], xout = seq_len(n), rule = 2)$y
  }
  # Retain the original h limits for short series.
  h_max <- if (flat_policy == "annual") 0.45 else 0.49
  h <- max(0.01, min(h_max, min_segment / n))
  no_break <- function(y) {
    s <- unname(stats::coef(stats::lm(y ~ seq_along(y)))[2])
    direction <- if (abs(s) <= tol_slope) 0 else sign(s)
    if (direction == 0 && endpoint_fallback) {
      delta <- y[n] - y[1]
      if (abs(delta) > tol_slope) direction <- sign(delta)
    }
    cls <- if (direction > 0) 1L else if (direction < 0) 2L else 0L
    c(breakpoint = 0, trend_class = cls, slope_before = s,
      slope_after = NA_real_, jump = NA_real_, status = 0)
  }
  if (all(x == x[1])) return(no_break(x))
  failed <- invalid
  failed["status"] <- 2
  fit <- tryCatch(suppressMessages(bfast::bfast(stats::ts(x), h = h,
                    season = "none", max.iter = 1, breaks = 1)), error = function(e) NULL)
  if (is.null(fit) || !length(fit$output)) return(failed)
  if (isTRUE(fit$nobp$Vt)) return(no_break(x))
  last <- fit$output[[length(fit$output)]]
  bp <- last$Vt.bp
  if (length(bp) != 1L || !is.finite(bp) || bp != as.integer(bp) ||
      bp < 2L || n - bp < 2L) return(failed)
  bp <- as.integer(bp)
  piece <- fit_piecewise(x, bp)
  if (is.null(piece)) return(failed)
  cls <- classify_break(piece$slope1, piece$slope2, piece$jump,
                        tol_slope, tol_jump, flat_policy)
  c(breakpoint = bp, trend_class = cls, slope_before = piece$slope1,
    slope_after = piece$slope2, jump = piece$jump, status = 0)
}

run_bfast_stack <- function(input, output_dir, min_segment = 37L, min_nobs = 10L,
                            tol_slope = 1e-4, tol_jump = 1e-4, missing = "mean",
                            nodata = -1, mask_negative = FALSE, flat_policy = "general",
                            endpoint_fallback = TRUE, overwrite = FALSE) {
  for (p in c("terra", "bfast")) if (!requireNamespace(p, quietly = TRUE))
    stop("Install required R package: ", p)
  r <- if (inherits(input, "SpatRaster")) input else terra::rast(input)
  if (terra::nlyr(r) < min_nobs) stop("Insufficient time steps")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  layer_names <- c("breakpoint", "trend_class", "slope_before", "slope_after", "jump", "status")
  out <- terra::app(r, function(x) analyze_bfast(x, min_segment, min_nobs,
                     tol_slope, tol_jump, missing, nodata, mask_negative,
                     flat_policy, endpoint_fallback), cores = 1,
                     filename = file.path(output_dir, "bfast_results.tif"), overwrite = overwrite,
                     wopt = list(names = layer_names, datatype = "FLT8S"))
  names(out) <- layer_names
  for (i in seq_along(layer_names)) {
    dtype <- if (i == 1L) "INT4S" else if (i %in% c(2L, 6L)) "INT1U" else "FLT4S"
    terra::writeRaster(out[[i]], file.path(output_dir, paste0(layer_names[i], ".tif")),
                        datatype = dtype, overwrite = overwrite)
  }
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(2L, 3L))
    stop("Usage: Rscript bfast_trend_classification.R STACK_TIF OUTPUT_DIR [MIN_SEGMENT]")
  min_segment <- if (length(args) == 3L) as.integer(args[3]) else 37L
  run_bfast_stack(args[1], args[2], min_segment = min_segment)
}

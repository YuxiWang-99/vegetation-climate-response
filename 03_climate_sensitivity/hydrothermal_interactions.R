library(mgcv)

fit_hydrothermal <- function(data, k = 5L) {
  variables <- c("gpp", "temperature", "vpd", "soil_moisture")
  if (!all(variables %in% names(data))) stop("Missing required columns.")
  optional <- intersect(c("radiation", "site"), names(data))
  numeric_vars <- c(variables, intersect("radiation", optional))
  if (!all(vapply(data[numeric_vars], is.numeric, logical(1)))) {
    stop("GPP and environmental variables must be numeric.")
  }
  keep <- complete.cases(data[c(variables, optional)]) &
    Reduce(`&`, lapply(data[numeric_vars], is.finite))
  d <- data[keep, , drop = FALSE]
  if (k < 3 || nrow(d) < 100 ||
      any(vapply(d[setdiff(numeric_vars, "gpp")], function(x) length(unique(x)) < k, logical(1)))) {
    stop("Insufficient observations or unique covariate values.")
  }
  if ("site" %in% optional) d$site <- factor(d$site)
  terms <- c(sprintf("s(temperature, k=%d)", k),
             sprintf("s(vpd, k=%d)", k),
             sprintf("s(soil_moisture, k=%d)", k),
             sprintf("ti(temperature, soil_moisture, k=c(%d,%d))", k, k),
             sprintf("ti(vpd, soil_moisture, k=c(%d,%d))", k, k),
             sprintf("ti(temperature, vpd, k=c(%d,%d))", k, k))
  if ("radiation" %in% optional) terms <- c(terms, sprintf("s(radiation, k=%d)", k))
  if ("site" %in% optional && nlevels(d$site) > 1L) terms <- c(terms, "s(site, bs='re')")
  model <- gam(reformulate(terms, response = "gpp"), data = d,
               family = gaussian(), method = "REML", select = TRUE)
  list(model = model, data = d)
}

local_sensitivity <- function(model, data, variable) {
  limits <- range(data[[variable]])
  h <- diff(limits) * 0.001
  if (h <= 0) return(rep(NA_real_, nrow(data)))
  lower <- upper <- data
  lower[[variable]] <- data[[variable]] - h
  upper[[variable]] <- data[[variable]] + h
  valid <- lower[[variable]] >= limits[1] & upper[[variable]] <= limits[2]
  out <- rep(NA_real_, nrow(data))
  if (any(valid)) {
    out[valid] <- (predict(model, upper[valid, , drop = FALSE], type = "response") -
                     predict(model, lower[valid, , drop = FALSE], type = "response")) / (2*h)
  }
  out
}

run <- function(input, output_dir, k = 5L) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_csv <- file.path(output_dir, "hydrothermal_effects.csv")
  if (normalizePath(input, mustWork = TRUE) == normalizePath(output_csv, mustWork = FALSE)) {
    stop("Output must differ from input.")
  }
  result <- fit_hydrothermal(read.csv(input), k)
  model <- result$model
  d <- result$data
  d$fitted_gpp <- predict(model, d, type = "response")
  for (variable in c("temperature", "vpd", "soil_moisture")) {
    d[[paste0("dGPP_d", variable)]] <- local_sensitivity(model, result$data, variable)
  }
  effects <- predict(model, result$data, type = "terms")
  write.csv(cbind(d, effects), output_csv, row.names = FALSE)
  writeLines(capture.output(summary(model), concurvity(model, full = TRUE)),
             file.path(output_dir, "model_summary.txt"))
  saveRDS(model, file.path(output_dir, "hydrothermal_gam.rds"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 3L) {
    stop("Usage: Rscript hydrothermal_interactions.R input.csv output_dir [k]")
  }
  run(args[1], args[2], if (length(args) == 3L) as.integer(args[3]) else 5L)
}

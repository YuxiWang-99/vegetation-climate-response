# Vegetation trends and breakpoints

Pixel-wise analysis of vegetation time series using Sen's slope, the Mann–Kendall test and BFAST.

| Script | Input |
| --- | --- |
| `sen_mk_trend.R` | Annual single-band GeoTIFFs named `Clip_NDVI_YYYY_Annual.tif` |
| `bfast_annual_breakpoints.R` | Consecutive annual single-band GeoTIFFs ending in `YYYY_Annual.tif` |
| `bfast_trend_classification.R` | A multiband GeoTIFF with regularly spaced observations in chronological order |

All rasters must share the same grid. BFAST is run without a seasonal model.

## Dependencies

```r
install.packages(c("terra", "trend", "bfast"))
```

## Usage

Run from this directory. Replace the example paths with local data and output directories.

```sh
Rscript sen_mk_trend.R data/annual outputs/sen_mk 2004 2024
Rscript bfast_annual_breakpoints.R data/annual outputs/bfast_annual
Rscript bfast_trend_classification.R data/vegetation_stack.tif outputs/bfast_stack 37
```

The annual BFAST script uses functions from `bfast_trend_classification.R`; keep both scripts in the same directory.

## Outputs

Sen–MK produces slope (vegetation units per year), p-value, trend class and class frequencies. Classes 1–5 represent significant decrease, non-significant decrease, near-zero slope, non-significant increase and significant increase, respectively. The default significance level is 0.05. Percentages refer to classified pixels, not area-weighted coverage.

BFAST produces breakpoint index, trend class, slopes before and after the breakpoint, fitted discontinuity and processing status. Slopes are per input time step. Breakpoint index 0 indicates no detected break; NA indicates an invalid or failed result. The annual workflow also exports the last year of the pre-break segment. Status: 0 = processed, 1 = insufficient or invalid observations, 2 = fitting failure.

| Class | Pattern |
| --- | --- |
| 0 | Flat or unclassified |
| 1 | Increasing, no break |
| 2 | Decreasing, no break |
| 3 | Increasing segments, non-negative or negligible jump |
| 4 | Decreasing segments, non-positive or negligible jump |
| 5 | Increasing segments, negative jump |
| 6 | Decreasing segments, positive jump |
| 7 | Increase to decrease |
| 8 | Decrease to increase |

The stack workflow also assigns transitions between flat and increasing segments to class 3, and between flat and decreasing segments to class 4. BFAST classes describe slope direction, not significance of individual segment slopes.

## Notes

Sen's slope uses actual year intervals. The near-zero slope class takes precedence over direction. BFAST retains mean filling for the stack workflow and linear interpolation with endpoint filling for the annual workflow. The annual workflow masks negative NDVI by default; the stack workflow treats -1 as missing. These settings can be changed through the functions. The requested segment length is converted to `h` and capped at 0.45 (annual) or 0.49 (stack), so it is not a strict minimum for short series. Missing-value handling and temporal autocorrelation may affect inference. These scripts are reorganized research workflows, not an exact reproduction of published results.

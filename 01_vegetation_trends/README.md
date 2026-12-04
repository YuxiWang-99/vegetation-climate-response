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

Sen's slope uses actual year intervals. The near-zero slope class takes precedence over direction. BFAST retains mean filling for the stack workflow and linear interpolation with endpoint filling for the annual workflow. 

## EEMD decomposition

```bash
pip install numpy scipy rasterio EMD-signal
python eemd_vegetation_decomposition.py monthly_ndvi.tif results/eemd --lower 12 --upper 48 --trials 100 --seed 42
```

The input is a chronologically ordered, regularly sampled multiband raster. Three stacks describe short-period (<12 samples), intermediate-period (12–48 samples), and long-period plus trend components (>48 samples). 

Wu, Z., & Huang, N. E. (2009). Ensemble empirical mode decomposition: A noise-assisted data analysis method. *Advances in Adaptive Data Analysis*, 1, 1–41. https://doi.org/10.1142/S1793536909000047

## Change-point analysis

```bash
pip install numpy pandas scipy matplotlib
python change_point_detection.py annual_ndvi.csv results/change_points --time year --value ndvi
```

The CSV must contain unique, regularly spaced time labels and complete observations. The script reports candidate breaks from sequential Mann–Kendall, Pettitt, Buishand U and SNHT, along with forward and backward MK statistics. 

References:

- Sneyers, R. (1990). *On the statistical analysis of series of observations*. WMO Technical Note No. 143.
- Pettitt, A. N. (1979). A non-parametric approach to the change-point problem. *Applied Statistics*, 28, 126–135.
- Buishand, T. A. (1982). Some methods for testing the homogeneity of rainfall records. *Journal of Hydrology*, 58, 11–27. https://doi.org/10.1016/0022-1694(82)90066-X
- Alexandersson, H. (1986). A homogeneity test applied to precipitation data. *Journal of Climatology*, 6, 661–675. https://doi.org/10.1002/joc.3370060607

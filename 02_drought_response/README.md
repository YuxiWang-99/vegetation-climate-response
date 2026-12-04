# Vegetation responses to drought

Monthly drought indices, vegetation anomalies, lagged and cumulative responses, drought events and recovery, and compound atmospheric–soil drought.

## Dependencies

```bash
pip install numpy pandas scipy rasterio climate-indices==3.1.0
```

## SPEI calculation

`calculate_spei.py` accepts precipitation and either temperature or potential evapotranspiration (PET). For temperature input, PET is estimated using the Thornthwaite method. SPEI is fitted using a Gamma distribution, as in the original workflow.

Inputs must cover consecutive complete calendar years, beginning in January. Precipitation and PET must be in mm/month and temperature in degrees Celsius. Raster inputs must have matching spatial grids, time coverage and band order. Missing values are read from raster metadata; additional sentinel values can be specified. Cells with incomplete input series are excluded. For PET input, set `climate_type="pet"` and adjust the missing-value parameters (e.g., `-1` if appropriate).

Edit the paths, accumulation scale, starting year and calibration period at the end of the script, then run from the repository root:

```bash
python 02_drought_response/calculate_spei.py
```

The output is a monthly GeoTIFF stack with SPEI values and a NoData value of -9999. The original 2015–2100 calibration period and 24-month scale are retained as configurable examples. For comparisons across historical and future scenarios, use a common historical calibration period and include that period in each input series. Separate scenario-specific calibration periods change the interpretation of anomalies.

For station data, call `spei_from_csv()` with a CSV containing `Pre` and either `Tas` or `PET`, ordered monthly from January. Supply latitude for temperature-based PET. CSV inputs should use blank fields for missing values.

## Monthly vegetation anomalies

`monthly_anomalies.py` calculates deviations from a calendar-month climatology over a specified reference period. Set `standardize=True` to divide each anomaly by the corresponding reference-period sample standard deviation. The input is a monthly multiband GeoTIFF beginning in January; use raster NoData metadata for missing values. Months with fewer than `min_years` valid reference observations, or zero variance when standardizing, are masked. This removes the mean seasonal cycle, not long-term trends.

## Lagged and cumulative responses

`drought_lag_accumulation.py` compares monthly vegetation anomalies with SPEI at different accumulation scales and lags. Prepare aligned raster stacks with identical monthly coverage beginning in January and matching CRS, transform, and dimensions. Edit the paths and parameters at the end of each script and run from the repository root:

```bash
python 02_drought_response/monthly_anomalies.py
python 02_drought_response/drought_lag_accumulation.py
```

The correlation for scale `s` and lag `l` compares vegetation at month `t` with SPEI-s at month `t-l`. The default search uses scales 1–12 months, lags 0–12 months, and April–October response months (an example for northern temperate vegetation; change for other regions). A common finite-observation mask is used for every candidate at each pixel, after excluding the initial months needed for the longest window. `min_obs` is the number of monthly pairs, not independent years. Selection is by maximum absolute Pearson correlation by default; `selection="positive"` instead selects the strongest strictly positive correlation. Ties retain the first candidate (shorter scale, then shorter lag).

The four output bands are `r_selected` (signed), `scale_months`, `lag_months`, and `n_obs`. For lag-only analysis supply SPEI-1 alone; for accumulation-only analysis set `max_lag=0`.

## Drought events and recovery

`drought_events_recovery.py` accepts a single-location CSV with `date`, `spei`, and `vegetation_anomaly` columns. Dates must be monthly, with no duplicate months. Missing months are inserted as missing observations; input missing values must be blank/NaN.

A drought event is defined as at least two consecutive months with SPEI <= -1 by default. Severity is the sum of the index deficit below the threshold. Mean and minimum vegetation anomalies describe responses during the event. Recovery is the first post-event month in a sequence of two consecutive months at or above the anomaly threshold (default zero); time is counted from the last drought month. 

## Compound drought

`compound_drought_response.py` takes a single-location monthly CSV with `date`, `vpd`, `soil_moisture`, and `vegetation_anomaly`. Thresholds are estimated separately for each calendar month from the reference period. The default atmospheric drought threshold is above the 90th percentile of VPD; soil drought is below the 10th percentile of soil moisture. 

```bash
python 02_drought_response/drought_events_recovery.py
python 02_drought_response/compound_drought_response.py
```

## Partial correlation

`partial_correlation.py` estimates pixel-wise Pearson partial correlations between vegetation and a specified drought index after removing the linear effects of one or more control variables. All inputs are aligned monthly GeoTIFF stacks starting in January. At each pixel, vegetation and lagged SPEI are separately regressed on the same controls, then their residuals are correlated. 

The output bands are `partial_r` and `n_obs` (complete-case sample size). An optional `p_iid` band (`iid_pvalue=True`) uses a Student t reference distribution with n-k-2 degrees of freedom for k controls. 

```bash
python 02_drought_response/partial_correlation.py
```

## Significance of the scale-lag search

`drought_response_significance.py` implements a maximum-statistic whole-block permutation procedure for the joint scale-lag search. It requires the same monthly vegetation and SPEI stacks as `drought_lag_accumulation.py`, containing consecutive complete calendar years beginning in January. It excludes the initial years needed for SPEI accumulation and lagging, and truncates incomplete trailing blocks. By default, consecutive two-year blocks of vegetation response months are shuffled as units while the complete set of lagged SPEI predictors stays fixed. This preserves month-of-year alignment and within-block vegetation dependence. The same permutation sequence is used at all pixels. 

For each of 999 random permutations (seed 42 by default), the entire scale-lag search is repeated and its maximum statistic is compared with the observed maximum. The Monte Carlo p-value is (1 + number of permuted statistics at least as large as observed)/(1 + number of permutations). `selection="absolute"` tests the maximum absolute correlation; `selection="positive"` uses the maximum signed correlation and assigns p=1 when no positive candidate exists. Constant predictor columns are excluded. The first four output bands are `r_selected`, `scale_months`, `lag_months`, and `n_obs`; the fifth is `p_max`. The search is recomputed on the inference period, so its selected results can differ from the exploratory lag-accumulation maps. Input SPEI may contain the usual initial warm-up missing values. Output metadata records the response interval, block size, number of permutations and seed.

```bash
python 02_drought_response/drought_response_significance.py
```

## Moving-window drought response

`moving_window_drought_response.py` repeats the joint accumulation-lag search within consecutive calendar-year response windows (15 years by default, advancing one year at a time). Inputs must start in January and cover complete years. The first window starts after the longest accumulation/lag warm-up. Earlier climate observations may contribute to lagged predictors of response months within a window. The SPEI reference period remains fixed across all windows; SPEI is not refitted separately for each window.

Each GeoTIFF is named `drought_response_START_END.tif` with four bands: `r_selected`, `scale_months`, `lag_months`, and `n_obs`. The signed correlation is retained even when selection is based on absolute magnitude. 

```bash
python 02_drought_response/moving_window_drought_response.py
```

## References

- Vicente-Serrano, S. M., Beguería, S., & López-Moreno, J. I. (2010). A multiscalar drought index sensitive to global warming: The standardized precipitation evapotranspiration index. *Journal of Climate*, 23, 1696–1718. https://doi.org/10.1175/2009JCLI2909.1
- [climate_indices](https://github.com/monocongo/climate_indices) — external implementation of PET and SPEI. The Gamma fit used here differs from the log-logistic distribution in the original SPEI formulation.
- Wang et al. (2023). Time-lagged and cumulative effects of drought and anthropogenic activities on China's vegetation greening from 1990 to 2018. *International Journal of Digital Earth*. https://doi.org/10.1080/17538947.2023.222408.

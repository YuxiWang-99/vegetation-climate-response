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

`drought_lag_accumulation.py` compares monthly vegetation anomalies with SPEI at different accumulation scales and lags. Prepare aligned raster stacks with identical monthly coverage beginning in January and matching CRS, transform, and dimensions. The script cannot verify chronological alignment from band counts alone. Edit the paths and parameters at the end of each script and run from the repository root:

```bash
python 02_drought_response/monthly_anomalies.py
python 02_drought_response/drought_lag_accumulation.py
```

The correlation for scale `s` and lag `l` compares vegetation at month `t` with SPEI-s at month `t-l`. The default search uses scales 1–12 months, lags 0–12 months, and April–October response months (an example for northern temperate vegetation; change for other regions). A common finite-observation mask is used for every candidate at each pixel, after excluding the initial months needed for the longest window. `min_obs` is the number of monthly pairs, not independent years. Selection is by maximum absolute Pearson correlation by default; `selection="positive"` instead selects the strongest strictly positive correlation. Ties retain the first candidate (shorter scale, then shorter lag).

The four output bands are `r_selected` (signed), `scale_months`, `lag_months`, and `n_obs`. For lag-only analysis supply SPEI-1 alone; for accumulation-only analysis set `max_lag=0`. Supply externally detrended inputs if appropriate to the research question. These are exploratory correlations, not causal estimates. No p-values are reported: time dependence and selection across many candidates require additional inference (e.g. a dependence-aware maximum-statistic resampling procedure). Growing-season months, fitting period, and selection rule should be specified before analysis.

## Drought events and recovery

`drought_events_recovery.py` accepts a single-location CSV with `date`, `spei`, and `vegetation_anomaly` columns. Dates must be monthly, with no duplicate months. Missing months are inserted as missing observations; input missing values must be blank/NaN rather than numeric sentinels.

A drought event is defined as at least two consecutive months with SPEI <= -1 by default. Severity is the sum of the index deficit below the threshold. Mean and minimum vegetation anomalies describe responses during the event. Recovery is the first post-event month in a sequence of two consecutive months at or above the anomaly threshold (default zero); time is counted from the last drought month. Unknown event boundaries, missing data, subsequent drought (including short threshold crossings), and the end of the follow-up window are flagged. No observed decline is distinguished from recovery. Events with unknown boundaries may have truncated duration/severity. This is a monthly, descriptive workflow, not a pentad-scale flash drought detector or a counterfactual estimate of legacy effects.

## Compound drought

`compound_drought_response.py` takes a single-location monthly CSV with `date`, `vpd`, `soil_moisture`, and `vegetation_anomaly`. Thresholds are estimated separately for each calendar month from the reference period. The default atmospheric drought threshold is above the 90th percentile of VPD; soil drought is below the 10th percentile of soil moisture. The output distinguishes compound, atmospheric-only, soil-only and neither conditions, with missing values kept separate. A second CSV summarizes the count and mean/median vegetation anomaly for each category. Use consistent physical units and a representative reference period. These conditional summaries do not isolate causal contributions or interaction effects.

```bash
python 02_drought_response/drought_events_recovery.py
python 02_drought_response/compound_drought_response.py
```

## Partial correlation

`partial_correlation.py` estimates pixel-wise Pearson partial correlations between vegetation and a specified drought index after removing the linear effects of one or more control variables. All inputs are aligned monthly GeoTIFF stacks starting in January. At each pixel, vegetation and lagged SPEI are separately regressed on the same controls, then their residuals are correlated. Controls are evaluated at the vegetation response month. Use anomalies or detrended variables where appropriate, and avoid redundant controls. Constant variables, rank-deficient control matrices and insufficient observations yield missing correlations.

The output bands are `partial_r` and `n_obs` (complete-case sample size). An optional `p_iid` band (`iid_pvalue=True`) uses a Student t reference distribution with n-k-2 degrees of freedom for k controls. It assumes independent observations and the usual linear-model conditions and is disabled by default for autocorrelated ecological series. A partial correlation is a conditional linear association, not proof of an independent causal effect. Specify the scale, lag and controls before inference; this script does not correct for data-driven selection or spatial multiple testing.

```bash
python 02_drought_response/partial_correlation.py
```

## Significance of the scale-lag search

`drought_response_significance.py` implements a maximum-statistic whole-block permutation procedure for the joint scale-lag search. It requires the same monthly vegetation and SPEI stacks as `drought_lag_accumulation.py`, containing consecutive complete calendar years beginning in January. It excludes the initial years needed for SPEI accumulation and lagging, and truncates incomplete trailing blocks. By default, consecutive two-year blocks of vegetation response months are shuffled as units while the complete set of lagged SPEI predictors stays fixed. This preserves month-of-year alignment and within-block vegetation dependence. The same permutation sequence is used at all pixels. At least five blocks are required; all selected observations and candidate predictors must be finite at a pixel. The complete-data restriction avoids changing the observation mask across permutations, but can exclude pixels with missing data.

For each of 999 random permutations (seed 42 by default), the entire scale-lag search is repeated and its maximum statistic is compared with the observed maximum. The Monte Carlo p-value is (1 + number of permuted statistics at least as large as observed)/(1 + number of permutations). `selection="absolute"` tests the maximum absolute correlation; `selection="positive"` uses the maximum signed correlation and assigns p=1 when no positive candidate exists. Constant predictor columns are excluded. The first four output bands are `r_selected`, `scale_months`, `lag_months`, and `n_obs`; the fifth is `p_max`. The search is recomputed on the inference period, so its selected results can differ from the exploratory lag-accumulation maps. Input SPEI may contain the usual initial warm-up missing values. Output metadata records the response interval, block size, number of permutations and seed.

The optional sixth band contains adjusted p-values (`q_bh` for Benjamini-Hochberg, `q_by` for Benjamini-Yekutieli). FDR is adjusted across all valid pixels in the output, not separately within spatial processing tiles. BH assumes independent or certain positively dependent tests; BY is more conservative and accommodates arbitrary dependence when the marginal p-values are valid. Set `fdr=None` to omit this step. The adjustment loads the p-value map into memory. Select the analysis domain in advance. The default number of permutations gives a minimum p-value of 0.001, which may be too coarse for large spatial testing families. Increase the number of permutations if needed, balancing computation and the number of distinct block arrangements.

Block permutation is not an exact correction for arbitrary autocorrelation: it relies on approximate exchangeability of the blocks under the null. Long-range dependence, trends, changes in variance and nonstationarity can invalidate this assumption. Use stationary anomalies or appropriately detrended series and examine sensitivity to block length. This is an unconditional correlation test, not a test of partial correlations or causal drought effects. The full search at every pixel is computationally intensive; run on a smaller domain first if scaling to global grids.

```bash
python 02_drought_response/drought_response_significance.py
```

## Moving-window drought response

`moving_window_drought_response.py` repeats the joint accumulation-lag search within consecutive calendar-year response windows (15 years by default, advancing one year at a time). Inputs must start in January and cover complete years. The first window starts after the longest accumulation/lag warm-up. Earlier climate observations may contribute to lagged predictors of response months within a window. The SPEI reference period remains fixed across all windows; SPEI is not refitted separately for each window.

Each GeoTIFF is named `drought_response_START_END.tif` with four bands: `r_selected`, `scale_months`, `lag_months`, and `n_obs`. The signed correlation is retained even when selection is based on absolute magnitude. The common observation mask and candidate tie-breaking follow the exploratory search. The same set of candidate scales, lags and response months is used across windows, but the valid observations may vary. Overlapping windows are not independent; changes in the selected scale or lag can arise from sampling variability or correlated predictors. This script does not test the significance of temporal changes or infer changes in ecological memory.

The partial correlation and significance scripts import common raster functions from this file. Keep all three files in the same directory. The existing scripts do not need to be replaced.

```bash
python 02_drought_response/moving_window_drought_response.py
```

## Scope

The seven additional scripts are new methodological implementations, not archived code from the related publications. They use standard algorithms and do not bundle source code from the reference repositories. Parameters are illustrative; the original research configuration and reproducibility have not been verified. No execution validation is claimed.

## References

- Vicente-Serrano, S. M., Beguería, S., & López-Moreno, J. I. (2010). A multiscalar drought index sensitive to global warming: The standardized precipitation evapotranspiration index. *Journal of Climate*, 23, 1696–1718. https://doi.org/10.1175/2009JCLI2909.1
- [climate_indices](https://github.com/monocongo/climate_indices) — external implementation of PET and SPEI. The Gamma fit used here differs from the log-logistic distribution in the original SPEI formulation.
- Wang et al. (2023). Time-lagged and cumulative effects of drought and anthropogenic activities on China's vegetation greening from 1990 to 2018. *International Journal of Digital Earth*. https://doi.org/10.1080/17538947.2023.2224086
- Fuentes, I., Padarian, J., & Vervoort, R. W. (2022). Spatial and temporal global patterns of drought propagation. *Frontiers in Environmental Science*. https://doi.org/10.3389/fenvs.2022.788248. [Code](https://github.com/IFuentesSR/FES_drought) (method reference; ARIMA prewhitening is not implemented here).
- [Vegetation drought-response analysis](https://github.com/mjh0421/vegetation-drought-response-analysis) (reference for Rmax/Topt and dependence-aware inference; no source code bundled).
- [droughtevents](https://github.com/ajpelu/droughtevents) (reference for event metrics).
- Flash droughts exacerbate global vegetation loss and delay recovery. *Nature Communications*. https://doi.org/10.1038/s41467-025-67173-x. [Code](https://github.com/Yuanchai1/Code-for-analyzing-drought-impacts-on-vegetation) (method reference only).
- Compound droughts slow down the greening of the Earth. *Global Change Biology*. https://doi.org/10.1111/gcb.16657 (conceptual reference for atmospheric and soil drought categories).

- Winkler, A. M., et al. (2014). Permutation inference for the general linear model. *NeuroImage*, 92, 381–397. https://doi.org/10.1016/j.neuroimage.2014.01.060 (exchangeability principles; not a validation of this ecological time-series procedure).
- Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
- Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *Annals of Statistics*, 29, 1165–1188. https://doi.org/10.1214/aos/1013699998

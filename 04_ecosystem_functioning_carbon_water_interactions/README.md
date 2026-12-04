# Ecosystem functioning

Carbon and water fluxes, productivity, resource-use efficiency and plant trait–climate relationships. These scripts complement the drought-response and climate-sensitivity modules by examining changes in carbon uptake, water loss and environmental constraints on ecosystem functioning.

The workflows are independent methodological implementations informed by the literature below. They are not the archived analysis code or an exact reproduction of published results.

## Scripts

| Script | Analysis |
| --- | --- |
| `calculate_water_use_efficiency.py` | Monthly, annual and selected-month GPP/ET ratios |
| `wue_drought_response.py` | Carbon and water flux responses to atmospheric, soil and compound drought |
| `carbon_water_coupling.py` | Moving-window association and elasticity of GPP and ET anomalies |
| `calculate_light_use_efficiency.py` | Absorbed PAR and light-use efficiency |
| `ecosystem_carbon_balance.py` | Carbon uptake, respiration, NEP and optional NPP-based diagnostics |
| `trait_productivity_relationships.R` | Climate and trait effects on productivity, with grouped cross-validation |
| `_flux_utils.py` | Shared raster I/O, aggregation and reference climatology functions |

## Dependencies and data

Python 3 with NumPy and Rasterio (`pip install numpy rasterio`); the trait analysis uses base R. Keep the Python scripts and `_flux_utils.py` in the same directory. Commands below are run from this directory. Paths are examples, not included datasets.

The Python workflows use aligned multi-band GeoTIFFs, one band per calendar month, beginning in January and ending in December. All input stacks must have identical grids, CRS, band counts and chronological coverage. The first year is specified using `--start-year`. Temporal alignment is assumed from band order; verify it against the original data metadata. Values must be physically decoded before export (scale factors, offsets, units and missing-value flags). Spatial alignment is checked but no resampling is performed. NoData is read from the source mask; non-finite values are treated as missing. Outputs are float32 GeoTIFFs with named bands and NaN NoData. Processing uses spatial tiles with complete monthly time series.

| Input | Required units and convention |
| --- | --- |
| GPP, NPP, RECO | g C m-2 per month; GPP and respiration positive; NPP signed |
| ET | mm per month (positive water loss, numerically kg H2O m-2) |
| PAR | mol photons m-2 per month, not total shortwave radiation |
| fAPAR | fraction from 0 to 1 |
| VPD | kPa, monthly mean, nonnegative |
| Soil moisture | consistent nonnegative volumetric or mass-based soil water metric |

**Monthly totals, not monthly mean flux rates.** For example, a monthly mean CMIP6 GPP in kg C m-2 s-1 must be multiplied by 1,000 and the number of seconds in the model month to obtain g C m-2 per month. An ET flux in kg H2O m-2 s-1 must be multiplied by the number of seconds in the month; confirm its sign convention. Do not apply these factors to data already accumulated. Convert fAPAR percentages to fractions. Derive PAR from a defensible radiation conversion or use a PAR product; no universal shortwave-to-PAR conversion is assumed.

The drought and coupling scripts convert monthly totals into mean daily fluxes for climatologies and anomalies, with `--calendar gregorian`, `noleap` or `360_day`. Select the actual calendar of the source. Other calendars require an upstream conversion or code extension. For CMIP6 comparisons, use each model's own calendar and a common historical reference period; do not recalculate thresholds separately for each future scenario.

## Usage

### Water-use efficiency

```bash
python calculate_water_use_efficiency.py data/gpp.tif data/et.tif outputs/wue.tif --start-year 1982 --period annual
```

WUE = sum(GPP) / sum(ET), in g C kg H2O-1. The ratio is calculated from paired valid fluxes, not from an arithmetic mean of monthly ratios. `--period monthly` returns individual months. For a fixed growing season use `--months 5 6 7 8 9`; annual aggregation always groups by calendar year, not a cross-year hydrological season. Default coverage is 1.0 (all selected months required); `--coverage 0.8` allows partial sums without extrapolation. The default ET denominator must exceed 0.1 mm per output period. Outputs per period: WUE, GPP sum, ET sum and valid month count. Zero counts indicate no paired observations. Ecosystem WUE includes non-transpirational evaporation and is not leaf intrinsic WUE or transpiration efficiency.

### Drought and carbon–water responses

```bash
python wue_drought_response.py data/gpp.tif data/et.tif data/vpd.tif data/sm.tif outputs/wue_drought.tif --start-year 1982 --baseline 1982 2014 --analysis-years 2015 2100 --months 5 6 7 8 9
```

This example assumes all input stacks span 1982–2100. For each pixel and calendar month, historical VPD P90 and soil moisture P10 thresholds classify the analysis period as:

| State | VPD | Soil moisture |
| --- | --- | --- |
| Neither | <= P90 | >= P10 |
| Atmospheric only | > P90 | >= P10 |
| Soil only | <= P90 | < P10 |
| Compound | > P90 | < P10 |

Reference thresholds use paired valid climate observations. Carbon and water reference rates use paired valid fluxes across all drought states, not only non-drought months. For each drought class, the output contains the matched month count, ratio of GPP and ET totals, mean daily GPP and ET (total flux divided by total days), and mean monthly relative GPP, ET and WUE anomalies (%). The WUE anomaly reference is the ratio of the corresponding monthly reference mean daily GPP and ET. Thus, the mean of monthly WUE anomalies and the ratio of cumulative fluxes are distinct statistics. Anomalies control for the average seasonal cycle, not for all environmental covariates.

Defaults: 10 valid reference years per calendar month, 5 matched analysis months per class, and ET > 0.001 mm day-1. Months lacking positive reference GPP or sufficient reference ET are excluded. Strict quantile inequalities avoid classifying ties as droughts. Quantiles, periods and months are configurable. Rare compound events may fail the sample threshold. The four class summaries are descriptive; they do not identify causal effects of VPD, soil moisture or stomatal closure. Consider radiation, temperature, phenology, land cover and soil moisture depth when interpreting results.

### Carbon–water coupling

```bash
python carbon_water_coupling.py data/gpp.tif data/et.tif outputs/carbon_water.tif --start-year 1982 --baseline 1982 2014 --window-years 15 --step-years 5 --detrend
```

GPP and ET are converted to daily rates, then the calendar-month climatology is removed using paired observations from the specified baseline. Each window returns Pearson correlation, OLS slope of GPP anomalies on ET anomalies (g C kg H2O-1), paired sample size, log-scale elasticity and its sample size. Elasticity is the slope of log-GPP anomalies on log-ET anomalies, using positive paired fluxes and their separate log climatologies. It describes relative covariation, not a perturbation-based elasticity or causal response. The `--detrend` option removes linear trends from the two series within each window, after deseasonalization. Use `--window-years 0` for the full record. Default: 15-year windows, 5-year step, at least 30 observations and 10 reference observations per calendar month. Overlapping windows are not independent; no IID p-values or causal claims are reported.

### Light-use efficiency

```bash
python calculate_light_use_efficiency.py data/gpp.tif data/par.tif data/fapar.tif outputs/lue.tif --start-year 1982 --period annual
```

APAR = PAR × fAPAR and LUE = sum(GPP) / sum(APAR), in g C mol photons-1. Monthly APAR uses monthly PAR totals and representative monthly fAPAR. This approximation does not resolve submonthly covariance of light and canopy absorption. Paired coverage, selected months and temporal aggregation follow the WUE script. The APAR denominator must exceed 0.1 mol photons m-2 per output period by default. Outputs per period: LUE, GPP sum, APAR sum and valid month count.

### Ecosystem carbon balance

```bash
python ecosystem_carbon_balance.py data/gpp.tif data/reco.tif outputs/carbon_balance.tif --start-year 1982 --npp data/npp.tif --period annual
```

NEP = GPP - RECO, with positive NEP denoting net biological carbon uptake. The derived atmosphere-positive NEE convention is RECO - GPP. This is a diagnostic identity, not an independent eddy-covariance NEE measurement. When NPP is provided, Ra = GPP - NPP, Rh = RECO - Ra and CUE = NPP/GPP. Ra and Rh are inferred residuals, not measured or independently modelled components. Negative inferred respiration at the output-period scale is flagged rather than silently clipped. Negative NPP and CUE outside the expected range can indicate inconsistent products or unusual conditions and require review. Carbon fluxes must refer to compatible system boundaries; all supplied variables share a common valid-data mask. Omit `--npp` when unavailable. Default coverage is complete; partial sums are not scaled up.

NEP is not net ecosystem carbon balance (NECB), which additionally requires lateral carbon transport, disturbance losses, harvest and other carbon transfers. These scripts quantify carbon fluxes; they do not estimate soil/vegetation carbon stocks or nutrient cycling without additional data.

### Trait–productivity relationships

```bash
Rscript trait_productivity_relationships.R data/site_traits.csv outputs/trait_models temperature,vpd,soil_moisture sla,ldmc,lnc,leaf_lifespan soil_moisture gpp site 5 42
```

The input CSV contains a response (default `gpp`), a grouping column (default `site`), numeric climate variables and numeric community-level trait variables. Use consistently scaled GPP and matched observation periods; for plot-to-pixel comparisons, match spatial support and canopy/vegetation type. Traits may be community-weighted SLA, LDMC, leaf N/P, leaf lifespan or other independently measured traits. Hydraulic traits can be included if measured and appropriately aggregated; leaf economic traits are not hydraulic measurements.

Three nested linear models compare climate alone, climate plus traits, and climate plus traits with interactions between a selected climate moderator and each trait. The same complete cases and group folds are used in all models. Predictors are standardized using training-fold statistics only; the final fitted models and full-data scaling parameters are saved together. Group labels can represent sites or preassigned spatial blocks. All observations from a group stay in one fold, with five folds by default. Group folds are randomly allocated with a fixed seed. This is not automatic geographic blocking: define meaningful blocks upstream if spatial extrapolation is the objective.

Outputs: `cv_predictions.csv`, `cv_metrics.csv`, `cv_fold_metrics.csv`, `model_coefficients.csv`, `trait_productivity_models.rds`. R2 is out-of-fold 1 - SSE/SST, and can be negative. Pooled metrics weight observations, not sites equally. Compare held-out RMSE and R2 to assess incremental predictive value. Rank-deficient and saturated models are rejected. Coefficients are in response units per standardized predictor; interactions are descriptive effect modification, not causal mediation. Repeated observations may require hierarchical models for inference, which is outside this workflow.

## References

- Chen, T., Peng, L., & Wang, Y. (2024). Prediction of global water use efficiency and its response to vapor pressure deficit and soil moisture coupling in the 21st century. *Journal of Hydrology*, 635, 131203. https://doi.org/10.1016/j.jhydrol.2024.131203
- Li, F., et al. (2023). Global water use efficiency saturation due to increased vapor pressure deficit. *Science*, 381, 672–677. https://doi.org/10.1126/science.adf5041
- Atmospheric dryness reduces photosynthesis along a large range of soil water deficits. (2022). *Nature Communications*, 13, 989. https://doi.org/10.1038/s41467-022-28652-7
- Compound droughts slow down the greening of the Earth. (2023). *Global Change Biology*. https://doi.org/10.1111/gcb.16657
- Monteith, J. L. (1977). Climate and the efficiency of crop production in Britain. *Philosophical Transactions of the Royal Society B*, 281, 277–294. https://doi.org/10.1098/rstb.1977.0140
- Chapin, F. S., III, et al. (2006). Reconciling carbon-cycle concepts, terminology, and methods. *Ecosystems*, 9, 1041–1050. https://doi.org/10.1007/s10021-005-0105-7
- Yan, P., et al. (2023). Integrating multiple plant functional traits to predict ecosystem productivity. *Communications Biology*, 6, 239. https://doi.org/10.1038/s42003-023-04626-3
- Roberts, D. R., et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40, 913–929. https://doi.org/10.1111/ecog.02881

The references provide scientific context and methodological guidance; the scripts do not reproduce their full algorithms or results. Default settings are exploratory and should be adjusted to the study design and source data. No study datasets or execution tests are included.

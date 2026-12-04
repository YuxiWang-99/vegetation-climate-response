# Vegetation climate sensitivity

Spatial and time-series analyses of vegetation responses to temperature, atmospheric dryness, soil moisture and other environmental drivers. The workflows cover linear sensitivities, conditional temperature optima and their temporal variation, and nonlinear hydrothermal interactions.

## Scripts

| Script | Method | Input |
|---|---|---|
| `spatiotemporal_climate_sensitivity.py` | Sequential spatial and temporal OLS | Annual raster stacks |
| `multivariate_climate_sensitivity.py` | Standardized multiple regression, optional vegetation persistence | Monthly raster stacks |
| `temperature_response_curve.py` | Quadratic temperature response with optional covariates | Monthly raster stacks |
| `thermal_optimum.py` | Interior temperature maximum and thermal margin | Fitted curve raster |
| `thermal_acclimation.py` | Moving-window apparent thermal adjustment | Monthly raster stacks |
| `hydrothermal_interactions.R` | GAM with tensor-product interactions and local derivatives | Site or plot observations (CSV) |

## Dependencies

Python 3 with NumPy, SciPy and rasterio:

```bash
pip install numpy scipy rasterio
```

R with mgcv:

```r
install.packages("mgcv")
```

Keep all Python scripts in the same directory. The new raster workflows share functions in `temperature_response_curve.py`; `thermal_acclimation.py` also imports `thermal_optimum.py`.

## Input data

Raster inputs must have identical CRS, extent, resolution, affine transform and band count. Monthly stacks must start in January, with one band per consecutive month; retain missing months as NoData bands. The scripts do not infer or validate calendar dates from raster metadata. Apply scale factors and quality masks before analysis and encode missing values in raster NoData metadata. Use temperature in degrees Celsius, VPD in kPa and consistent units for all other variables. Thermal adjustment requires complete calendar years.

For anomaly-based multiple regression, remove the seasonal cycle and, where appropriate, long-term trends beforehand (see `../02_drought_response/monthly_anomalies.py`). For temperature optima, use actual temperatures and absolute GPP or other vegetation measurements, not anomalies. Choose months appropriate to the study region; the examples use April–October only as an illustration, not a global growing-season definition. The default includes all months.

## 1. Spatiotemporal sensitivity

```bash
python spatiotemporal_climate_sensitivity.py temperature_annual.tif gpp_annual.tif results/sergs --start-year 1982 --spatial 7 --temporal 4 --mask vegetation_mask.tif
```

Aligned annual stacks are used in 7 × 7 pixel, four-year moving windows by default. Outputs include slope, intercept, Pearson correlation, nominal OLS p-value and paired observation count. The optional single-band mask uses 1 for valid vegetation. At least one third of the nominal window observations must be valid by default. Nominal p-values do not account for spatial or temporal dependence.

## 2. Multiple climate sensitivities

```bash
python multivariate_climate_sensitivity.py ndvi_anomaly.tif results/multivariate.tif --predictors temperature=tas_anomaly.tif vpd=vpd_anomaly.tif soil_moisture=sm_anomaly.tif radiation=rad_anomaly.tif --months 4 5 6 7 8 9 10 --memory
```

Fit a separate multiple linear regression at each pixel using complete cases. Predictors and the response are standardized within the selected observations. `--memory` includes the preceding calendar month's vegetation value, not the preceding selected growing-season month. `--iid-p` adds nominal two-sided coefficient p-values under independent-error OLS assumptions.

Outputs: standardized coefficients (`beta_*`), coefficients in original units (`slope_*`), in-sample `r2`, `n_obs`, and the standardized design matrix `condition_number`. Large condition numbers indicate potential instability due to collinearity. Rank-deficient designs are excluded. Default minimum sample size: 60.

Standardized coefficients are conditional associations, not percentages of contribution or the Vegetation Sensitivity Index (VSI). Vegetation persistence is not a causal legacy effect. Nominal p-values are not corrected for autocorrelation or multiple testing.

## 3. Temperature response and thermal optimum

```bash
python temperature_response_curve.py gpp.tif tas.tif results/temperature_curve.tif --controls vpd.tif sm.tif radiation.tif --months 4 5 6 7 8 9 10
python thermal_optimum.py results/temperature_curve.tif results/thermal_optimum.tif
```

At each pixel, the fitted model is:

`GPP = a + b*u + c*u^2 + sum(gamma_j*z_j) + error`

where `u = (T - mean(T))/sd(T)` and `z_j` are optional standardized covariates. The curve represents the fitted response with other covariates held at their complete-case means. The model assumes additive covariate effects and does not constrain predictions to be positive. It does not implement an upper-envelope estimator or a mechanistic photosynthesis model.

The curve raster contains mean and standard deviation of temperature, intercept, linear and quadratic coefficients in standardized temperature units, in-sample R², observation count, temperature 5th and 95th percentiles, and counts below and above the fitted vertex. The covariate coefficients are not exported. Use the curve parameters to evaluate the conditional temperature response at mean covariate values.

The optimum is `mean(T) - sd(T)*b/(2*c)`. A maximum is retained only if the curve is concave, the vertex lies strictly within the 5th–95th percentile interval of observed temperature, at least five observations occur on each side and R² is at least 0.1. `--min-side` and `--min-r2` change these exploratory screening criteria. A missing optimum does not imply an absence of temperature limitation.

Optimum raster bands:

- `temperature_optimum`: apparent ecosystem-level optimum (°C).
- `growth_temperature_mean`: complete-case mean temperature for selected months (°C).
- `thermal_margin`: optimum minus mean temperature (°C), not a lethal heat threshold.
- `response_at_optimum`: fitted response at the optimum and mean covariates.
- `r2`, `n_obs`: model fit and sample size.

These filters reduce unsupported extrapolation but do not establish statistical significance or adequate joint covariate support. Inspect temperature coverage, residuals and alternative response functions before interpreting an optimum. For sites that lack observations on the warm side of a curve, the optimum remains unidentified.

## 4. Apparent thermal adjustment

```bash
python thermal_acclimation.py gpp.tif tas.tif results/thermal_windows --start-year 1982 --controls vpd.tif sm.tif radiation.tif --months 4 5 6 7 8 9 10 --window-years 15 --step-years 5
```

Refit the temperature response in each complete moving window using the same month selection and optimum screening criteria. Each window yields the six bands described above. `windows.csv` records the start, end and midpoint of each period. `thermal_adjustment.tif` contains linear trends in optimum temperature, mean growth temperature and thermal margin (°C per year), the regression slope of optimum against mean growth temperature (°C per °C), and the number of valid windows. At least three valid windows are required for slopes; the observed range of window mean temperatures must be at least 0.5 °C for the optimum-versus-growth slope (`--min-warming-range`).

These are descriptive estimates. Overlapping windows are dependent, and no trend p-values or confidence intervals are provided. Complete-case temperature and covariate distributions can change between windows; the model does not enforce common environmental support across periods. Apparent adjustment may reflect phenology, species turnover, moisture limitation or sampling differences rather than physiological acclimation.

## 5. Hydrothermal interactions

```bash
Rscript hydrothermal_interactions.R site_observations.csv results/hydrothermal 5
```

Required columns: `gpp`, `temperature`, `vpd`, `soil_moisture`. Optional columns: `radiation` and `site`. Each row is one observation. Use consistent units and a biologically relevant observation period. The optional last argument is the marginal smooth basis dimension (default 5). The model uses a Gaussian GAM with REML, penalized main effects and `ti()` interactions for temperature–soil moisture, VPD–soil moisture and temperature–VPD. If provided, radiation is included as a smooth covariate and multiple sites receive random intercepts.

Outputs:

- `hydrothermal_effects.csv`: retained observations, fitted GPP, smooth term contributions and local partial derivatives with respect to temperature, VPD and soil moisture.
- `model_summary.txt`: model summary and concurvity diagnostics.
- `hydrothermal_gam.rds`: fitted model for subsequent analysis.

Derivatives use central finite differences at observed covariate combinations; estimates near the marginal limits are omitted. Joint covariate support is not explicitly assessed. Site intercepts do not account for all spatial or temporal dependence. The fitted model is observational and has not been evaluated using blocked validation. Model summaries and smooth p-values should be interpreted accordingly.

## References and provenance

- Abel, C., Horion, S., Tagesson, T., Brandt, M. & Fensholt, R. (2019). Towards improved remote sensing based monitoring of dryland ecosystem functioning using sequential linear regression slopes (SeRGS). *Remote Sensing of Environment*, 224, 317–332. https://doi.org/10.1016/j.rse.2019.02.010. Original repository: https://github.com/Frangi10ne/SeRGS.
- Seddon, A. W. R. et al. (2016). Sensitivity of global terrestrial ecosystems to climate variability. *Nature*, 531, 229–232. https://doi.org/10.1038/nature16986. Data and code: https://ora.ox.ac.uk/objects/uuid:896bf37f-a56b-4bc0-9595-8c9201161973.
- Huang, M. et al. (2019). Air temperature optima of vegetation productivity across global biomes. *Nature Ecology & Evolution*, 3, 772–779. https://doi.org/10.1038/s41559-019-0838-x.
- Wang, B. et al. (2023). Dryness limits vegetation pace to cope with temperature change in warm regions. *Global Change Biology*, 29, 4750–4757. https://doi.org/10.1111/gcb.16842.
- Atmospheric dryness reduces photosynthesis along a large range of soil water deficits (2022). *Nature Communications*, 13, 989. https://doi.org/10.1038/s41467-022-28652-7.
- Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*, 2nd ed. Chapman & Hall/CRC. https://doi.org/10.1201/9781315370279.
- Stocker, B. D. et al. (2020). P-model v1.0: an optimality-based light use efficiency model for simulating ecosystem gross primary production. *Geoscientific Model Development*, 13, 1545–1581. https://doi.org/10.5194/gmd-13-1545-2020. Related mechanistic framework for future comparisons; not implemented here.

The earlier local SeRGS script retained the author label `Christin`. The existing spatiotemporal workflow is a newly written implementation of the published moving-window method using rasterio and spatial sums, not a redistribution of the original source. The five additional scripts are new methodological implementations motivated by the literature, not exact reproductions of those papers or previously published research workflows. No third-party paper source code is bundled. Defaults are exploratory settings, not published study parameters. Runtime and scientific validation have not been performed for the new scripts.

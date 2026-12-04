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

Raster inputs must have identical CRS, extent, resolution, affine transform and band count. Monthly stacks must start in January, with one band per consecutive month; retain missing months as NoData bands. Apply scale factors and quality masks before analysis and encode missing values in raster NoData metadata. Use temperature in degrees Celsius, VPD in kPa and consistent units for all other variables. Thermal adjustment requires complete calendar years.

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

## 3. Temperature response and thermal optimum

```bash
python temperature_response_curve.py gpp.tif tas.tif results/temperature_curve.tif --controls vpd.tif sm.tif radiation.tif --months 4 5 6 7 8 9 10
python thermal_optimum.py results/temperature_curve.tif results/thermal_optimum.tif
```

At each pixel, the fitted model is:

`GPP = a + b*u + c*u^2 + sum(gamma_j*z_j) + error`

where `u = (T - mean(T))/sd(T)` and `z_j` are optional standardized covariates. The curve represents the fitted response with other covariates held at their complete-case means. The model assumes additive covariate effects and does not constrain predictions to be positive. It does not implement an upper-envelope estimator or a mechanistic photosynthesis model.

The curve raster contains mean and standard deviation of temperature, intercept, linear and quadratic coefficients in standardized temperature units, in-sample R², observation count, temperature 5th and 95th percentiles, and counts below and above the fitted vertex. The covariate coefficients are not exported.

The optimum is `mean(T) - sd(T)*b/(2*c)`. A maximum is retained only if the curve is concave, the vertex lies strictly within the 5th–95th percentile interval of observed temperature, at least five observations occur on each side and R² is at least 0.1.

Optimum raster bands:

- `temperature_optimum`: apparent ecosystem-level optimum (°C).
- `growth_temperature_mean`: complete-case mean temperature for selected months (°C).
- `thermal_margin`: optimum minus mean temperature (°C).
- `response_at_optimum`: fitted response at the optimum and mean covariates.
- `r2`, `n_obs`: model fit and sample size.

## 4. Apparent thermal adjustment

```bash
python thermal_acclimation.py gpp.tif tas.tif results/thermal_windows --start-year 1982 --controls vpd.tif sm.tif radiation.tif --months 4 5 6 7 8 9 10 --window-years 15 --step-years 5
```

Refit the temperature response in each complete moving window using the same month selection and optimum screening criteria. Each window yields the six bands described above. `windows.csv` records the start, end and midpoint of each period. `thermal_adjustment.tif` contains linear trends in optimum temperature, mean growth temperature and thermal margin (°C per year), the regression slope of optimum against mean growth temperature (°C per °C), and the number of valid windows. At least three valid windows are required for slopes; the observed range of window mean temperatures must be at least 0.5 °C for the optimum-versus-growth slope (`--min-warming-range`).

## 5. Hydrothermal interactions

```bash
Rscript hydrothermal_interactions.R site_observations.csv results/hydrothermal 5
```

Required columns: `gpp`, `temperature`, `vpd`, `soil_moisture`. Optional columns: `radiation` and `site`. Each row is one observation. Use consistent units and a biologically relevant observation period. The optional last argument is the marginal smooth basis dimension (default 5). The model uses a Gaussian GAM with REML, penalized main effects and `ti()` interactions for temperature–soil moisture, VPD–soil moisture and temperature–VPD. If provided, radiation is included as a smooth covariate and multiple sites receive random intercepts.

Outputs:

- `hydrothermal_effects.csv`: retained observations, fitted GPP, smooth term contributions and local partial derivatives with respect to temperature, VPD and soil moisture.
- `model_summary.txt`: model summary and concurvity diagnostics.
- `hydrothermal_gam.rds`: fitted model for subsequent analysis.

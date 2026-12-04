# Ecosystem functioning

Carbon and water fluxes, productivity, resource-use efficiency and plant trait–climate relationships. These scripts complement the drought-response and climate-sensitivity modules by examining changes in carbon uptake, water loss and environmental constraints on ecosystem functioning.


## Scripts

| Script | Analysis |
| --- | --- |
| `calculate_water_use_efficiency.py` | Monthly, annual and selected-month GPP/ET ratios |
| `wue_drought_response.py` | Carbon and water flux responses to atmospheric, soil and compound drought |
| `carbon_water_coupling.py` | Moving-window association and elasticity of GPP and ET anomalies |
| `calculate_light_use_efficiency.py` | Absorbed PAR and light-use efficiency |
| `ecosystem_carbon_balance.py` | Carbon uptake, respiration, NEP and NPP-based diagnostics |
| `_flux_utils.py` | Shared raster I/O, aggregation and reference climatology functions |

## Dependencies and data

The Python workflows use aligned multi-band GeoTIFFs, one band per calendar month, beginning in January and ending in December. All input stacks must have identical grids, CRS, band counts and chronological coverage. The first year is specified using `--start-year`. Temporal alignment is assumed from band order; verify it against the original data metadata. Values must be physically decoded before export (scale factors, offsets, units and missing-value flags). Spatial alignment is checked but no resampling is performed. NoData is read from the source mask; non-finite values are treated as missing. Outputs are float32 GeoTIFFs with named bands and NaN NoData.

| Input | Required units and convention |
| --- | --- |
| GPP, NPP, RECO | g C m-2 per month; GPP and respiration positive; NPP signed |
| ET | mm per month (positive water loss, numerically kg H2O m-2) |
| PAR | mol photons m-2 per month |
| fAPAR | fraction from 0 to 1 |
| VPD | kPa, monthly mean, nonnegative |
| Soil moisture | consistent nonnegative volumetric or mass-based soil water metric |

**Monthly totals.** For example, a monthly mean CMIP6 GPP in kg C m-2 s-1 must be multiplied by 1,000 and the number of seconds in the model month to obtain g C m-2 per month. An ET flux in kg H2O m-2 s-1 must be multiplied by the number of seconds in the month; confirm its sign convention.

The drought and coupling scripts convert monthly totals into mean daily fluxes for climatologies and anomalies, with `--calendar gregorian`, `noleap` or `360_day`. 

## Usage

### Water-use efficiency

```bash
python calculate_water_use_efficiency.py data/gpp.tif data/et.tif outputs/wue.tif --start-year 1982 --period annual
```

WUE = sum(GPP) / sum(ET), in g C kg H2O-1. 

### Drought and carbon–water responses

```bash
python wue_drought_response.py data/gpp.tif data/et.tif data/vpd.tif data/sm.tif outputs/wue_drought.tif --start-year 1982 --baseline 1982 2014 --analysis-years 2015 2100 --months 5 6 7 8 9
```

For each pixel and calendar month, historical VPD P90 and soil moisture P10 thresholds classify the analysis period as:

| State | VPD | Soil moisture |
| --- | --- | --- |
| Neither | <= P90 | >= P10 |
| Atmospheric only | > P90 | >= P10 |
| Soil only | <= P90 | < P10 |
| Compound | > P90 | < P10 |

### Carbon–water coupling

```bash
python carbon_water_coupling.py data/gpp.tif data/et.tif outputs/carbon_water.tif --start-year 1982 --baseline 1982 2014 --window-years 15 --step-years 5 --detrend
```

GPP and ET are converted to daily rates, then the calendar-month climatology is removed using paired observations from the specified baseline. Each window returns Pearson correlation, OLS slope of GPP anomalies on ET anomalies (g C kg H2O-1), paired sample size, log-scale elasticity and its sample size. Elasticity is the slope of log-GPP anomalies on log-ET anomalies, using positive paired fluxes and their separate log climatologies.

### Light-use efficiency

```bash
python calculate_light_use_efficiency.py data/gpp.tif data/par.tif data/fapar.tif outputs/lue.tif --start-year 1982 --period annual
```

APAR = PAR × fAPAR and LUE = sum(GPP) / sum(APAR), in g C mol photons-1. Monthly APAR uses monthly PAR totals and representative monthly fAPAR. This approximation does not resolve submonthly covariance of light and canopy absorption. Paired coverage, selected months and temporal aggregation follow the WUE script. The APAR denominator must exceed 0.1 mol photons m-2 per output period by default. Outputs per period: LUE, GPP sum, APAR sum and valid month count.

### Ecosystem carbon balance

```bash
python ecosystem_carbon_balance.py data/gpp.tif data/reco.tif outputs/carbon_balance.tif --start-year 1982 --npp data/npp.tif --period annual
```

NEP = GPP - RECO, with positive NEP denoting net biological carbon uptake. 

## References

- Chen, T., Peng, L., & Wang, Y. (2024). Prediction of global water use efficiency and its response to vapor pressure deficit and soil moisture coupling in the 21st century. *Journal of Hydrology*, 635, 131203. https://doi.org/10.1016/j.jhydrol.2024.131203
- Li, F., et al. (2023). Global water use efficiency saturation due to increased vapor pressure deficit. *Science*, 381, 672–677. https://doi.org/10.1126/science.adf5041

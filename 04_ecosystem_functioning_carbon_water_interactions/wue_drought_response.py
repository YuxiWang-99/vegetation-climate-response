import argparse

import numpy as np

from _flux_utils import (calendar_days, divide, mean, monthly_reference,
                         period_mask, raster_blocks, read)


STATES = ('neither', 'atmospheric_only', 'soil_only', 'compound')
METRICS = ('n_months', 'wue_gC_kgH2O', 'gpp_gC_m2_day', 'et_mm_day',
           'gpp_anomaly_pct', 'et_anomaly_pct', 'wue_anomaly_pct')


def run(gpp, et, vpd, soil_moisture, output, start_year, baseline, analysis_years,
        months=range(1, 13), vpd_quantile=0.9, sm_quantile=0.1,
        min_years=10, min_obs=5, min_et=0.001, calendar='gregorian', tile=32):
    if not (0 < sm_quantile < vpd_quantile < 1 and min_years >= 2 and min_obs >= 1 and min_et >= 0):
        raise ValueError('Invalid thresholds or sample sizes.')
    if not months or not all(1 <= m <= 12 for m in months):
        raise ValueError('Months must be in 1–12.')
    bands = [f'{state}_{metric}' for state in STATES for metric in METRICS]
    tags = dict(start_year=start_year, baseline=baseline, analysis_years=analysis_years,
                months=list(months), vpd_quantile=vpd_quantile, sm_quantile=sm_quantile,
                min_years=min_years, min_obs=min_obs, calendar=calendar, min_et_mm_day=min_et)
    with raster_blocks([gpp, et, vpd, soil_moisture], output, bands, tile, tags) as (src, dst, windows):
        n = src[0].count
        ref = period_mask(n, start_year, baseline)
        target = period_mask(n, start_year, analysis_years)
        target &= np.isin(np.arange(n)%12+1, months)
        if ref.sum() < 12*min_years:
            raise ValueError('Baseline is shorter than min_years.')
        days = calendar_days(n, start_year, calendar)
        for win in windows:
            c, e, d, s = [read(x, win) for x in src]
            g, w = c/days, e/days
            climate = (d >= 0) & np.isfinite(s) & (s >= 0)
            flux = (g >= 0) & (w > min_et)
            # Reference distributions are calculated separately for each calendar month.
            high = monthly_reference(np.where(climate, d, np.nan), ref, min_years, vpd_quantile)
            low = monthly_reference(np.where(climate, s, np.nan), ref, min_years, sm_quantile)
            g0 = monthly_reference(np.where(flux, g, np.nan), ref, min_years)
            w0 = monthly_reference(np.where(flux, w, np.nan), ref, min_years)
            ratio = divide(g, w, min_et)
            ratio0 = divide(g0, w0, min_et)
            valid = (target[:, None, None] & climate & flux & np.isfinite(high)
                     & np.isfinite(low) & (g0 > 0) & (w0 > min_et))
            state = (d > high).astype(int) + 2*(s < low).astype(int)
            anomalies = [100*(divide(g, g0)-1), 100*(divide(w, w0)-1),
                         100*(divide(ratio, ratio0)-1)]
            result = []
            for k in range(4):
                mask = valid & (state == k)
                count = mask.sum(axis=0)
                enough = count >= min_obs
                total_c = np.sum(np.where(mask, c, 0), axis=0)
                total_e = np.sum(np.where(mask, e, 0), axis=0)
                total_days = np.sum(np.where(mask, days, 0), axis=0)
                values = [divide(total_c, total_e), divide(total_c, total_days),
                          divide(total_e, total_days)]
                values += [mean(np.where(mask, a, np.nan)) for a in anomalies]
                result.append(np.where(valid.any(axis=0), count, np.nan))
                result.extend(np.where(enough, x, np.nan) for x in values)
            dst.write(np.asarray(result, dtype='float32'), window=win)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    for name in ('gpp', 'et', 'vpd', 'soil_moisture', 'output'):
        p.add_argument(name)
    p.add_argument('--start-year', type=int, required=True)
    p.add_argument('--baseline', nargs=2, type=int, required=True)
    p.add_argument('--analysis-years', nargs=2, type=int, required=True)
    p.add_argument('--months', nargs='+', type=int, default=list(range(1, 13)))
    p.add_argument('--vpd-quantile', type=float, default=0.9)
    p.add_argument('--sm-quantile', type=float, default=0.1)
    p.add_argument('--min-years', type=int, default=10)
    p.add_argument('--min-obs', type=int, default=5)
    p.add_argument('--min-et', type=float, default=0.001)
    p.add_argument('--calendar', choices=['gregorian', 'noleap', '360_day'], default='gregorian')
    p.add_argument('--tile', type=int, default=32)
    run(**vars(p.parse_args()))

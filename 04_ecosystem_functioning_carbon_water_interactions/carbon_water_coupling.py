import argparse

import numpy as np

from _flux_utils import (band_count, calendar_days, mean, monthly_reference,
                         period_mask, raster_blocks, read)


def association(x, y, min_obs, detrend=False):
    mask = np.isfinite(x) & np.isfinite(y)
    n = mask.sum(axis=0)
    x, y = np.where(mask, x, np.nan), np.where(mask, y, np.nan)
    x, y = x-mean(x), y-mean(y)
    if detrend:
        t = np.where(mask, np.arange(len(x))[:, None, None], np.nan)
        t -= mean(t)
        tt = np.nansum(t*t, axis=0)
        with np.errstate(divide='ignore', invalid='ignore'):
            x -= t*(np.nansum(t*x, axis=0)/tt)
            y -= t*(np.nansum(t*y, axis=0)/tt)
    xx, yy, xy = [np.nansum(a, axis=0) for a in (x*x, y*y, x*y)]
    valid = (n >= min_obs) & (xx > 0) & (yy > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(valid, np.clip(xy/np.sqrt(xx*yy), -1, 1), np.nan)
        slope = np.where(valid, xy/xx, np.nan)
    return r, slope, n


def run(gpp, et, output, start_year, baseline, window_years=15, step_years=5,
        months=range(1, 13), min_years=10, min_obs=30, detrend=False,
        calendar='gregorian', tile=32):
    n = band_count(gpp)
    if (n % 12 or window_years < 0 or step_years < 1 or min_years < 2 or min_obs < 3
            or not months or not all(1 <= m <= 12 for m in months)):
        raise ValueError('Invalid window or sampling settings.')
    years = n//12
    width = window_years or years
    if width > years:
        raise ValueError('Window exceeds the input record.')
    starts = list(range(0, years-width+1, step_years))
    labels = [f'{start_year+i}_{start_year+i+width-1}' for i in starts]
    metrics = ('r_gpp_et', 'slope_gpp_on_et_gC_kgH2O', 'n_obs', 'log_elasticity', 'n_log_obs')
    bands = [f'{m}_{label}' for label in labels for m in metrics]
    ref = period_mask(n, start_year, baseline)
    if ref.sum() < 12*min_years:
        raise ValueError('Baseline is shorter than min_years.')
    days = calendar_days(n, start_year, calendar)
    season = np.isin(np.arange(n)%12+1, months)
    tags = dict(start_year=start_year, baseline=baseline, months=list(months),
                window_years=width, step_years=step_years, detrend=detrend, calendar=calendar,
                min_years=min_years, min_obs=min_obs)
    with raster_blocks([gpp, et], output, bands, tile, tags) as (src, dst, windows):
        for win in windows:
            c, e = [read(s, win)/days for s in src]
            good = (c >= 0) & (e >= 0)
            c, e = np.where(good, c, np.nan), np.where(good, e, np.nan)
            c_anom = c-monthly_reference(c, ref, min_years)
            e_anom = e-monthly_reference(e, ref, min_years)
            positive = (c > 0) & (e > 0)
            with np.errstate(divide='ignore', invalid='ignore'):
                lc = np.log(np.where(positive, c, np.nan))
                le = np.log(np.where(positive, e, np.nan))
            lc -= monthly_reference(lc, ref, min_years)
            le -= monthly_reference(le, ref, min_years)
            result = []
            for i in starts:
                ix = slice(i*12, (i+width)*12)
                mask = season[ix, None, None]
                # Preserve the monthly time axis when removing linear trends.
                r, slope, count = association(np.where(mask, e_anom[ix], np.nan),
                                              np.where(mask, c_anom[ix], np.nan), min_obs, detrend)
                _, elasticity, nlog = association(np.where(mask, le[ix], np.nan),
                                                  np.where(mask, lc[ix], np.nan), min_obs, detrend)
                result.extend([r, slope, count, elasticity, nlog])
            dst.write(np.asarray(result, dtype='float32'), window=win)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    for name in ('gpp', 'et', 'output'):
        p.add_argument(name)
    p.add_argument('--start-year', type=int, required=True)
    p.add_argument('--baseline', nargs=2, type=int, required=True)
    p.add_argument('--window-years', type=int, default=15)
    p.add_argument('--step-years', type=int, default=5)
    p.add_argument('--months', nargs='+', type=int, default=list(range(1, 13)))
    p.add_argument('--min-years', type=int, default=10)
    p.add_argument('--min-obs', type=int, default=30)
    p.add_argument('--detrend', action='store_true')
    p.add_argument('--calendar', choices=['gregorian', 'noleap', '360_day'], default='gregorian')
    p.add_argument('--tile', type=int, default=32)
    run(**vars(p.parse_args()))

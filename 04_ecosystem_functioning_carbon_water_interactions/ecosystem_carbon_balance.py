import argparse

import numpy as np

from _flux_utils import aggregate, band_count, divide, groups, raster_blocks, read


def run(gpp, reco, output, start_year, npp=None, period='annual', months=range(1, 13),
        coverage=1.0, tile=32):
    if not 0 < coverage <= 1:
        raise ValueError('Invalid coverage.')
    periods = groups(band_count(gpp), start_year, period, list(months))
    metrics = ['gpp', 'reco', 'nep', 'nee_atmosphere_positive']
    if npp:
        metrics += ['npp', 'ra_inferred', 'rh_inferred', 'cue', 'negative_respiration_flag']
    metrics += ['n_months']
    bands = [f'{name}_{label}' for label, _ in periods for name in metrics]
    with raster_blocks([gpp, reco] + ([npp] if npp else []), output, bands, tile,
                       dict(start_year=start_year, coverage=coverage, carbon_units='gC m-2 per period')) as (src, dst, windows):
        for win in windows:
            arrays = [read(s, win) for s in src]
            valid = (arrays[0] >= 0) & (arrays[1] >= 0)
            if npp:
                valid &= np.isfinite(arrays[2])
            result = []
            for _, ix in periods:
                totals, count = aggregate(arrays, ix, valid, coverage)
                g, r = totals[:2]
                result.extend([g, r, g-r, r-g])
                if npp:
                    n = totals[2]
                    ra, rh = g-n, r-g+n
                    flag = np.where(np.isfinite(ra) & np.isfinite(rh), (ra < 0) | (rh < 0), np.nan)
                    result.extend([n, ra, rh, divide(n, g), flag])
                result.append(count)
            dst.write(np.asarray(result, dtype='float32'), window=win)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    for name in ('gpp', 'reco', 'output'):
        p.add_argument(name)
    p.add_argument('--npp')
    p.add_argument('--start-year', type=int, required=True)
    p.add_argument('--period', choices=['monthly', 'annual'], default='annual')
    p.add_argument('--months', nargs='+', type=int, default=list(range(1, 13)))
    p.add_argument('--coverage', type=float, default=1.0)
    p.add_argument('--tile', type=int, default=32)
    run(**vars(p.parse_args()))

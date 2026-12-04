import argparse

import numpy as np

from _flux_utils import aggregate, band_count, divide, groups, raster_blocks, read


def run(gpp, et, output, start_year, period='annual', months=range(1, 13),
        min_et=0.1, coverage=1.0, tile=32):
    if min_et < 0 or not 0 < coverage <= 1:
        raise ValueError('Invalid ET threshold or coverage.')
    periods = groups(band_count(gpp), start_year, period, list(months))
    metrics = ('wue_gC_kgH2O', 'gpp_gC_m2', 'et_mm', 'n_months')
    bands = [f'{name}_{label}' for label, _ in periods for name in metrics]
    with raster_blocks([gpp, et], output, bands, tile,
                       dict(start_year=start_year, coverage=coverage, min_et_mm=min_et)) as (src, dst, windows):
        for win in windows:
            carbon, water = [read(s, win) for s in src]
            valid = (carbon >= 0) & (water >= 0)
            result = []
            for _, ix in periods:
                (c, w), count = aggregate([carbon, water], ix, valid, coverage)
                result.extend([divide(c, w, min_et), c, w, count])
            dst.write(np.asarray(result, dtype='float32'), window=win)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('gpp')
    p.add_argument('et')
    p.add_argument('output')
    p.add_argument('--start-year', type=int, required=True)
    p.add_argument('--period', choices=['monthly', 'annual'], default='annual')
    p.add_argument('--months', nargs='+', type=int, default=list(range(1, 13)))
    p.add_argument('--min-et', type=float, default=0.1)
    p.add_argument('--coverage', type=float, default=1.0)
    p.add_argument('--tile', type=int, default=32)
    run(**vars(p.parse_args()))

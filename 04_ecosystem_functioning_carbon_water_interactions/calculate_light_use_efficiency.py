import argparse

import numpy as np

from _flux_utils import aggregate, band_count, divide, groups, raster_blocks, read


def run(gpp, par, fapar, output, start_year, period='annual', months=range(1, 13),
        min_apar=0.1, coverage=1.0, tile=32):
    if min_apar < 0 or not 0 < coverage <= 1:
        raise ValueError('Invalid APAR threshold or coverage.')
    periods = groups(band_count(gpp), start_year, period, list(months))
    metrics = ('lue_gC_mol_photons', 'gpp_gC_m2', 'apar_mol_m2', 'n_months')
    bands = [f'{name}_{label}' for label, _ in periods for name in metrics]
    with raster_blocks([gpp, par, fapar], output, bands, tile,
                       dict(start_year=start_year, coverage=coverage, min_apar=min_apar)) as (src, dst, windows):
        for win in windows:
            carbon, light, fraction = [read(s, win) for s in src]
            valid = (carbon >= 0) & (light >= 0) & (fraction >= 0) & (fraction <= 1)
            apar = light * fraction
            result = []
            for _, ix in periods:
                (c, a), count = aggregate([carbon, apar], ix, valid, coverage)
                result.extend([divide(c, a, min_apar), c, a, count])
            dst.write(np.asarray(result, dtype='float32'), window=win)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    for name in ('gpp', 'par', 'fapar', 'output'):
        p.add_argument(name)
    p.add_argument('--start-year', type=int, required=True)
    p.add_argument('--period', choices=['monthly', 'annual'], default='annual')
    p.add_argument('--months', nargs='+', type=int, default=list(range(1, 13)))
    p.add_argument('--min-apar', type=float, default=0.1)
    p.add_argument('--coverage', type=float, default=1.0)
    p.add_argument('--tile', type=int, default=32)
    run(**vars(p.parse_args()))

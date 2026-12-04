from contextlib import ExitStack, contextmanager
from pathlib import Path
import calendar
import warnings

import numpy as np
import rasterio
from rasterio.windows import Window


@contextmanager
def raster_blocks(paths, output, bands, tile=32, tags=None):
    if tile < 1 or not bands:
        raise ValueError('Invalid tile size or output bands.')
    output = Path(output)
    if output.resolve() in {Path(p).resolve() for p in paths}:
        raise ValueError('Output must differ from all inputs.')
    with ExitStack() as stack:
        srcs = [stack.enter_context(rasterio.open(p)) for p in paths]
        ref = srcs[0]
        if ref.count % 12 or ref.crs is None:
            raise ValueError('Expected complete calendar years and a defined CRS.')
        for src in srcs[1:]:
            if (src.shape, src.count, src.crs, src.transform) != (ref.shape, ref.count, ref.crs, ref.transform):
                raise ValueError('Inputs must have identical grids and band counts.')
        output.parent.mkdir(parents=True, exist_ok=True)
        profile = dict(driver='GTiff', width=ref.width, height=ref.height,
                       count=len(bands), crs=ref.crs, transform=ref.transform,
                       dtype='float32', nodata=np.nan, compress='deflate',
                       BIGTIFF='IF_SAFER')
        dst = stack.enter_context(rasterio.open(output, 'w', **profile))
        for i, name in enumerate(bands, 1):
            dst.set_band_description(i, name)
        if tags:
            dst.update_tags(**{k: str(v) for k, v in tags.items()})
        windows = (Window(c, r, min(tile, ref.width-c), min(tile, ref.height-r))
                   for r in range(0, ref.height, tile)
                   for c in range(0, ref.width, tile))
        yield srcs, dst, windows


def read(src, win):
    a = src.read(window=win, masked=True, out_dtype='float64').filled(np.nan)
    return np.where(np.isfinite(a), a, np.nan)


def divide(a, b, minimum=0):
    a, b = np.broadcast_arrays(a, b)
    valid = np.isfinite(a) & np.isfinite(b) & (b > minimum)
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=valid)


def mean(a, axis=0):
    return divide(np.nansum(a, axis=axis), np.isfinite(a).sum(axis=axis))


def groups(n, start_year, period, months):
    if n % 12 or not months or len(set(months)) != len(months) or not all(1 <= m <= 12 for m in months):
        raise ValueError('Use complete January–December years and unique months 1–12.')
    if period == 'monthly':
        return [(f'{start_year+i//12:04d}-{i%12+1:02d}', np.array([i]))
                for i in range(n) if i%12+1 in months]
    return [(str(start_year+y), y*12+np.array(sorted(months))-1) for y in range(n//12)]


def band_count(path):
    with rasterio.open(path) as src:
        return src.count


def aggregate(arrays, indices, valid, coverage):
    mask = valid[indices]
    count = mask.sum(axis=0)
    enough = count >= np.ceil(len(indices)*coverage)
    totals = [np.where(enough, np.sum(np.where(mask, a[indices], 0), axis=0), np.nan)
              for a in arrays]
    return totals, count.astype(float)


def calendar_days(n, start_year, kind):
    days = [30 if kind == '360_day' else
            calendar.monthrange(2001 if kind == 'noleap' else start_year+i//12, i%12+1)[1]
            for i in range(n)]
    return np.asarray(days, dtype=float)[:, None, None]


def period_mask(n, start_year, years):
    y = start_year + np.arange(n)//12
    if years[0] > years[1] or years[0] < y[0] or years[1] > y[-1]:
        raise ValueError('Requested years fall outside the input record.')
    return (y >= years[0]) & (y <= years[1])


def monthly_reference(a, ref, min_years, q=None):
    result = np.full((12, *a.shape[1:]), np.nan)
    for m in range(12):
        subset = a[ref & (np.arange(len(a))%12 == m)]
        if len(subset) < min_years:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            value = mean(subset) if q is None else np.nanquantile(subset, q, axis=0)
        result[m] = np.where(np.isfinite(subset).sum(axis=0) >= min_years, value, np.nan)
    return result[np.arange(len(a))%12]

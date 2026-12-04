import argparse
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window
from scipy.ndimage import uniform_filter
from scipy.special import stdtr


def local_sum(a, size):
    return uniform_filter(a, size=size, mode="constant", cval=0) * size**2


def sensitivity(x, y, size, min_fraction):
    valid = np.isfinite(x) & np.isfinite(y)
    x = np.where(valid, x, 0.0)
    y = np.where(valid, y, 0.0)

    def total(a):
        return local_sum(a.sum(axis=0, dtype=np.float64), size)

    n = np.rint(total(valid))
    sx, sy = total(x), total(y)
    sxx, syy, sxy = total(x*x), total(y*y), total(x*y)
    with np.errstate(divide="ignore", invalid="ignore"):
        vx = sxx - sx*sx/n
        vy = syy - sy*sy/n
        cov = sxy - sx*sy/n
        slope = cov/vx
        intercept = (sy - slope*sx)/n
        r = np.clip(cov/np.sqrt(vx*vy), -1, 1)
        t = np.abs(r)*np.sqrt((n-2)/(1-r*r))
        p = 2*stdtr(n-2, -t)
    good = (n >= max(3, np.ceil(min_fraction*x.shape[0]*size**2))) & (vx > 0)
    correlation_ok = good & (vy > 0)
    return np.stack([np.where(good, slope, np.nan),
                     np.where(good, intercept, np.nan),
                     np.where(correlation_ok, r, np.nan),
                     np.where(correlation_ok, p, np.nan),
                     np.where(good, n, np.nan)])


def run(climate, vegetation, output, start_year, spatial=7, temporal=4,
        min_fraction=1/3, mask=None, tile=128):
    if spatial < 1 or spatial % 2 == 0 or temporal < 1 or tile < 1:
        raise ValueError("Use an odd positive spatial window and positive temporal window and tile size.")
    if not 0 < min_fraction <= 1:
        raise ValueError("min_fraction must be in (0, 1].")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        x = stack.enter_context(rasterio.open(climate))
        y = stack.enter_context(rasterio.open(vegetation))
        m = stack.enter_context(rasterio.open(mask)) if mask else None
        grid = (x.crs, x.transform, x.width, x.height)
        if grid != (y.crs, y.transform, y.width, y.height) or x.count != y.count:
            raise ValueError("Climate and vegetation stacks must share grid and time dimensions.")
        if m and (grid != (m.crs, m.transform, m.width, m.height) or m.count != 1):
            raise ValueError("Mask must be a single-band raster on the input grid.")
        if temporal > x.count:
            raise ValueError("Temporal window exceeds the time series length.")
        profile = x.profile.copy()
        profile.update(driver="GTiff", count=5, dtype="float32", nodata=np.nan,
                       compress="deflate")
        radius = spatial//2
        for first in range(x.count-temporal+1):
            years = range(first+1, first+temporal+1)
            path = output / f"sensitivity_{start_year+first}_{start_year+first+temporal-1}.tif"
            with rasterio.open(path, "w", **profile) as dst:
                for b, label in enumerate(("slope", "intercept", "r", "p_nominal", "n"), 1):
                    dst.set_band_description(b, label)
                # Read a halo around each tile to retain complete spatial neighborhoods.
                for row in range(0, x.height, tile):
                    for col in range(0, x.width, tile):
                        h, w = min(tile, x.height-row), min(tile, x.width-col)
                        win = Window(col-radius, row-radius, w+2*radius, h+2*radius)
                        a = x.read(list(years), window=win, boundless=True,
                                   masked=True, out_dtype="float64").filled(np.nan)
                        b = y.read(list(years), window=win, boundless=True,
                                   masked=True, out_dtype="float64").filled(np.nan)
                        if m:
                            keep = m.read(1, window=win, boundless=True, masked=True).filled(0) == 1
                            a[:, ~keep] = np.nan
                            b[:, ~keep] = np.nan
                        result = sensitivity(a, b, spatial, min_fraction)
                        result = result[:, radius:radius+h, radius:radius+w]
                        if m:
                            result[:, ~keep[radius:radius+h, radius:radius+w]] = np.nan
                        dst.write(result.astype("float32"), window=Window(col, row, w, h))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("climate")
    parser.add_argument("vegetation")
    parser.add_argument("output")
    parser.add_argument("--start-year", type=int, required=True)
    parser.add_argument("--spatial", type=int, default=7)
    parser.add_argument("--temporal", type=int, default=4)
    parser.add_argument("--min-fraction", type=float, default=1/3)
    parser.add_argument("--mask")
    parser.add_argument("--tile", type=int, default=128)
    run(**vars(parser.parse_args()))

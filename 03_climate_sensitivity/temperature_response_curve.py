import argparse
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window


CURVE_BANDS = ("temperature_mean", "temperature_sd", "intercept", "linear",
               "quadratic", "r2", "n_obs", "temperature_p05", "temperature_p95",
               "n_below_peak", "n_above_peak")


def read_block(src, window, times):
    return src.read((times + 1).tolist(), window=window, masked=True,
                    out_dtype="float64").filled(np.nan)


def open_inputs(stack, files):
    sources = [stack.enter_context(rasterio.open(p)) for p in files]
    ref = sources[0]
    grid = (ref.crs, ref.transform, ref.width, ref.height, ref.count)
    for src in sources[1:]:
        if (src.crs, src.transform, src.width, src.height, src.count) != grid:
            raise ValueError("Inputs must have identical spatial grids and time dimensions.")
    return sources


def windows(src, tile):
    if tile < 1:
        raise ValueError("Tile size must be positive.")
    for row in range(0, src.height, tile):
        for col in range(0, src.width, tile):
            yield Window(col, row, min(tile, src.width-col), min(tile, src.height-row))


def output_raster(stack, ref, path, names, inputs=()):
    path = Path(path)
    if path.resolve() in {Path(p).resolve() for p in inputs}:
        raise ValueError("Output must differ from inputs.")
    path.parent.mkdir(parents=True, exist_ok=True)
    profile = dict(driver="GTiff", width=ref.width, height=ref.height,
                   crs=ref.crs, transform=ref.transform, count=len(names),
                   dtype="float32", nodata=np.nan, compress="deflate", BIGTIFF="IF_SAFER")
    dst = stack.enter_context(rasterio.open(path, "w", **profile))
    for i, name in enumerate(names, 1):
        dst.set_band_description(i, name)
    return dst


def month_indices(n, months, first=0, stop=None):
    months = tuple(months)
    if not months or not set(months) <= set(range(1, 13)):
        raise ValueError("Months must be in 1–12.")
    times = np.arange(first, n if stop is None else stop)
    return times[np.isin(times % 12 + 1, months)]


def fit_curve(y, temperature, controls, min_obs=60):
    good = np.isfinite(y) & np.isfinite(temperature) & np.isfinite(controls).all(axis=1)
    y, t, z = y[good], temperature[good], controls[good]
    n, k = z.shape
    out = np.full(len(CURVE_BANDS), np.nan)
    out[6] = n
    if n < max(min_obs, k+4) or np.unique(t).size < 5:
        return out
    center, scale = t.mean(), t.std()
    if scale == 0 or y.std() == 0:
        return out
    u = (t-center)/scale
    if k:
        sd = z.std(axis=0)
        if np.any(sd == 0):
            return out
        z = (z-z.mean(axis=0))/sd
    design = np.column_stack((np.ones(n), u, u*u, z))
    coef, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
    if rank < design.shape[1]:
        return out
    a, b, c = coef[:3]
    r2 = 1 - np.sum((y-design@coef)**2)/np.sum((y-y.mean())**2)
    lo, hi = np.quantile(t, [0.05, 0.95])
    out[:9] = center, scale, a, b, c, r2, n, lo, hi
    if c < 0:
        peak = center - scale*b/(2*c)
        out[9:] = np.sum(t < peak), np.sum(t > peak)
    return out


def fit_block(arrays, min_obs):
    y, t, *controls = arrays
    z = np.stack(controls, axis=-1) if controls else np.empty((*y.shape, 0))
    result = np.full((len(CURVE_BANDS), *y.shape[1:]), np.nan)
    for i, j in np.ndindex(y.shape[1:]):
        result[:, i, j] = fit_curve(y[:, i, j], t[:, i, j], z[:, i, j], min_obs)
    return result


def run(vegetation, temperature, output, controls=(), months=range(1, 13),
        min_obs=60, tile=32):
    if min_obs < 5:
        raise ValueError("min_obs must be at least five.")
    files = [vegetation, temperature, *controls]
    with ExitStack() as stack:
        sources = open_inputs(stack, files)
        ref = sources[0]
        times = month_indices(ref.count, months)
        if len(times) < max(min_obs, len(controls)+4):
            raise ValueError("Too few selected months.")
        dst = output_raster(stack, ref, output, CURVE_BANDS, files)
        dst.update_tags(model="quadratic_temperature_additive_controls",
                        months=",".join(map(str, months)), controls=";".join(map(str, controls)),
                        temperature_unit="degC")
        for win in windows(ref, tile):
            arrays = [read_block(src, win, times) for src in sources]
            dst.write(fit_block(arrays, min_obs).astype("float32"), window=win)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("vegetation")
    parser.add_argument("temperature")
    parser.add_argument("output")
    parser.add_argument("--controls", nargs="*", default=[])
    parser.add_argument("--months", nargs="+", type=int, default=list(range(1, 13)))
    parser.add_argument("--min-obs", type=int, default=60)
    parser.add_argument("--tile", type=int, default=32)
    run(**vars(parser.parse_args()))

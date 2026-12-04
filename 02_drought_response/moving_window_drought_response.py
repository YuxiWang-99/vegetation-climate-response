from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window


def check_grid(reference, source):
    if (source.shape != reference.shape or source.count != reference.count
            or source.crs != reference.crs
            or not source.transform.almost_equals(reference.transform)):
        raise ValueError("Raster grids and time dimensions must match.")


def open_inputs(stack, vegetation_file, spei_files):
    veg = stack.enter_context(rasterio.open(vegetation_file))
    sources = {s: stack.enter_context(rasterio.open(p))
               for s, p in sorted(spei_files.items())}
    for src in sources.values():
        check_grid(veg, src)
    return veg, sources


def check_parameters(spei_files, max_lag, months, min_obs, block_size, selection):
    months = tuple(sorted(set(months)))
    if (not spei_files or any(not isinstance(s, int) or s < 1 for s in spei_files)
            or max_lag < 0 or min_obs < 3 or block_size < 1):
        raise ValueError("Invalid scale, lag, sample size or block size.")
    if not months or not set(months) <= set(range(1, 13)):
        raise ValueError("Months must be between 1 and 12.")
    if selection not in ("absolute", "positive"):
        raise ValueError("Use absolute or positive selection.")
    return months


def spatial_windows(src, block_size):
    for row in range(0, src.height, block_size):
        for col in range(0, src.width, block_size):
            yield Window(col, row, min(block_size, src.width - col),
                         min(block_size, src.height - row))


def read_data(src, window, indexes=None):
    return src.read(indexes=indexes, window=window, masked=True).astype(float).filled(np.nan)


def output_profile(src, count):
    profile = src.profile.copy()
    profile.update(count=count, dtype="float32", nodata=-9999,
                   compress="deflate", BIGTIFF="IF_SAFER")
    return profile


def write_block(dst, result, window):
    dst.write(np.where(np.isfinite(result), result, -9999).astype("float32"), window=window)


def common_correlations(y, x, valid, min_obs):
    n = valid.sum(axis=0)
    y, x = np.where(valid, y, 0), np.where(valid, x, 0)
    dy = np.where(valid, y - y.sum(axis=0) / np.maximum(n, 1), 0)
    dx = np.where(valid, x - x.sum(axis=0) / np.maximum(n, 1), 0)
    denom = np.sqrt((dy ** 2).sum(axis=0) * (dx ** 2).sum(axis=0))
    r = np.divide((dy * dx).sum(axis=0), denom, out=np.full(n.shape, np.nan),
                  where=(n >= min_obs) & (denom > 0))
    return np.clip(r, -1, 1)


def select_response(y, climate, times, max_lag, min_obs, selection):
    valid = np.isfinite(y)
    for x in climate.values():
        for lag in range(max_lag + 1):
            valid &= np.isfinite(x[times - lag])
    best = np.full(y.shape[1:], -np.inf)
    result = np.full((4, *y.shape[1:]), np.nan)
    for scale, x in climate.items():
        for lag in range(max_lag + 1):
            r = common_correlations(y, x[times - lag], valid, min_obs)
            score = np.abs(r) if selection == "absolute" else np.where(r > 0, r, np.nan)
            update = np.isfinite(score) & (score > best)
            best[update] = score[update]
            result[0, update] = r[update]
            result[1, update] = scale
            result[2, update] = lag
    result[3] = np.where(np.isfinite(result[0]), valid.sum(axis=0), np.nan)
    return result


def moving_window_response(vegetation_file, spei_files, output_dir, start_year,
                           window_years=15, step_years=1, max_lag=12,
                           months=range(4, 11), min_obs=30,
                           selection="absolute", block_size=16):
    months = check_parameters(spei_files, max_lag, months, min_obs, block_size, selection)
    if window_years < 1 or step_years < 1:
        raise ValueError("Window and step must be positive whole years.")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    inputs = {Path(p).resolve() for p in [vegetation_file, *spei_files.values()]}
    with ExitStack() as stack:
        veg, sources = open_inputs(stack, vegetation_file, spei_files)
        if veg.count % 12:
            raise ValueError("Input must contain complete calendar years starting in January.")
        # Keep the full response window after the longest lag and SPEI warm-up.
        first_year = (max_lag + max(sources) - 1 + 11) // 12
        starts = range(first_year, veg.count // 12 - window_years + 1, step_years)
        if not starts or window_years * len(months) < min_obs:
            raise ValueError("Not enough observations for a complete response window.")
        for first in starts:
            last = first + window_years
            times = np.arange(first * 12, last * 12)
            times = times[np.isin(times % 12 + 1, months)]
            lo, hi = times[0] - max_lag, times[-1] + 1
            path = output_dir / f"drought_response_{start_year + first}_{start_year + last - 1}.tif"
            if path.resolve() in inputs:
                raise ValueError("Output must differ from inputs.")
            with rasterio.open(path, "w", **output_profile(veg, 4)) as dst:
                for window in spatial_windows(veg, block_size):
                    y = read_data(veg, window, (times + 1).tolist())
                    climate = {s: read_data(src, window, list(range(lo + 1, hi + 1)))
                               for s, src in sources.items()}
                    result = select_response(y, climate, times - lo, max_lag, min_obs, selection)
                    write_block(dst, result, window)
                for i, name in enumerate(("r_selected", "scale_months", "lag_months", "n_obs"), 1):
                    dst.set_band_description(i, name)
                dst.update_tags(start_year=str(start_year + first), end_year=str(start_year + last - 1),
                                response_months=",".join(map(str, months)), selection=selection)
            print(path)


if __name__ == "__main__":
    spei_files = {s: f"outputs/spei_{s:02d}.tif" for s in range(1, 13)}
    moving_window_response("outputs/ndvi_anomalies.tif", spei_files,
                           "outputs/moving_window", start_year=1982)

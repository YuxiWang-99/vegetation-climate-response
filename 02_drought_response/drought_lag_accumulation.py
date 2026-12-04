from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window


def correlation(x, y, valid, min_obs):
    n = valid.sum(axis=0)
    x, y = np.where(valid, x, 0), np.where(valid, y, 0)
    mx = x.sum(axis=0) / np.maximum(n, 1)
    my = y.sum(axis=0) / np.maximum(n, 1)
    dx, dy = np.where(valid, x - mx, 0), np.where(valid, y - my, 0)
    denom = np.sqrt((dx ** 2).sum(axis=0) * (dy ** 2).sum(axis=0))
    r = np.divide((dx * dy).sum(axis=0), denom, out=np.full(n.shape, np.nan),
                  where=(n >= min_obs) & (denom > 0))
    return np.clip(r, -1, 1)


def lag_accumulation(vegetation_file, spei_files, output_file, max_lag=12,
                     months=range(1, 13), min_obs=30, selection="absolute", block_size=16):
    if not spei_files or min(spei_files) < 1 or max_lag < 0 or min_obs < 3 or block_size < 1:
        raise ValueError("Invalid scales, lag, sample size or block size.")
    if selection not in ("absolute", "positive"):
        raise ValueError("Use absolute or positive selection.")
    months = tuple(months)
    if not months or not set(months) <= set(range(1, 13)):
        raise ValueError("Months must be between 1 and 12.")
    output_file = Path(output_file)
    if output_file.resolve() in {Path(p).resolve() for p in [vegetation_file, *spei_files.values()]}:
        raise ValueError("Output must differ from inputs.")
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        veg = stack.enter_context(rasterio.open(vegetation_file))
        sources = {s: stack.enter_context(rasterio.open(p)) for s, p in sorted(spei_files.items())}
        for src in sources.values():
            if (src.shape != veg.shape or src.count != veg.count or src.crs != veg.crs
                    or not src.transform.almost_equals(veg.transform)):
                raise ValueError("All raster grids and time dimensions must match.")
        # Every input begins in January and represents the same monthly period.
        start = max_lag + max(sources) - 1
        times = np.arange(start, veg.count)
        times = times[np.isin(times % 12 + 1, months)]
        if len(times) < min_obs:
            raise ValueError("Too few candidate months for the requested windows.")
        profile = veg.profile.copy()
        profile.update(count=4, dtype="float32", nodata=-9999, compress="deflate", BIGTIFF="IF_SAFER")
        dst = stack.enter_context(rasterio.open(output_file, "w", **profile))
        for row in range(0, veg.height, block_size):
            for col in range(0, veg.width, block_size):
                h, w = min(block_size, veg.height - row), min(block_size, veg.width - col)
                window = Window(col, row, w, h)
                y = veg.read((times + 1).tolist(), window=window, masked=True).astype(float).filled(np.nan)
                valid = np.isfinite(y)
                # A common observation mask makes correlations comparable across all candidates.
                for src in sources.values():
                    x = src.read(window=window, masked=True).astype(float).filled(np.nan)
                    for lag in range(max_lag + 1):
                        valid &= np.isfinite(x[times - lag])
                best = np.full((h, w), -np.inf)
                result = np.full((4, h, w), np.nan)
                for scale, src in sources.items():
                    x = src.read(window=window, masked=True).astype(float).filled(np.nan)
                    for lag in range(max_lag + 1):
                        r = correlation(x[times - lag], y, valid, min_obs)
                        score = np.abs(r) if selection == "absolute" else np.where(r > 0, r, np.nan)
                        update = np.isfinite(score) & (score > best)
                        best[update] = score[update]
                        result[0, update] = r[update]
                        result[1, update] = scale
                        result[2, update] = lag
                result[3] = np.where(np.isfinite(result[0]), valid.sum(axis=0), np.nan)
                dst.write(np.where(np.isfinite(result), result, -9999).astype("float32"), window=window)
        for i, name in enumerate(("r_selected", "scale_months", "lag_months", "n_obs"), 1):
            dst.set_band_description(i, name)


if __name__ == "__main__":
    spei_files = {s: f"outputs/spei_{s:02d}.tif" for s in range(1, 13)}
    lag_accumulation("outputs/ndvi_anomalies.tif", spei_files,
                     "outputs/drought_response.tif", max_lag=12, months=range(4, 11))

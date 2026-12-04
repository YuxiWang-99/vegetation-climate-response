from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio

from moving_window_drought_response import (check_parameters, open_inputs, spatial_windows,
                                           read_data, output_profile, write_block)


def max_statistic(y, x, candidates, permutations, selection):
    result = np.full(5, np.nan)
    if not np.isfinite(y).all() or not np.isfinite(x).all():
        return result
    y = y - y.mean()
    x = x - x.mean(axis=0)
    yn, xn = np.linalg.norm(y), np.linalg.norm(x, axis=0)
    keep = xn > 0
    if yn == 0 or not keep.any():
        return result
    y = y / yn
    x = x[:, keep] / xn[keep]
    candidates = candidates[keep]
    r = np.clip(y @ x, -1, 1)
    scores = np.abs(r) if selection == "absolute" else r
    idx = np.argmax(scores)
    observed = scores[idx]
    if selection == "positive" and observed <= 0:
        return np.array([np.nan, np.nan, np.nan, len(y), 1.0])
    exceed = 0
    # Repeat the full scale-lag search for each block permutation.
    for offset in range(0, len(permutations), 128):
        simulated = np.clip(y[permutations[offset:offset + 128]] @ x, -1, 1)
        if selection == "absolute":
            simulated = np.abs(simulated)
        exceed += np.count_nonzero(simulated.max(axis=1) >= observed - 1e-12)
    p = (exceed + 1) / (len(permutations) + 1)
    result[:] = r[idx], *candidates[idx], len(y), p
    return result


def adjust_fdr(p, method="bh"):
    if method not in ("bh", "by"):
        raise ValueError("Use bh or by.")
    q = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    values = p[valid]
    m = len(values)
    if not m:
        return q
    order = np.argsort(values)
    factor = np.sum(1.0 / np.arange(1, m + 1)) if method == "by" else 1.0
    ranked = values[order] * m * factor / np.arange(1, m + 1)
    adjusted = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    values[order] = adjusted
    q[valid] = values
    return q


def drought_significance(vegetation_file, spei_files, output_file, max_lag=12,
                         months=range(4, 11), min_obs=30, selection="absolute",
                         block_years=2, n_permutations=999, seed=42,
                         fdr="bh", block_size=8):
    months = check_parameters(spei_files, max_lag, months, min_obs, block_size, selection)
    if block_years < 1 or n_permutations < 1 or fdr not in (None, "bh", "by"):
        raise ValueError("Invalid permutation or FDR parameters.")
    path = Path(output_file)
    if path.resolve() in {Path(p).resolve() for p in [vegetation_file, *spei_files.values()]}:
        raise ValueError("Output must differ from inputs.")
    path.parent.mkdir(parents=True, exist_ok=True)
    names = ["r_selected", "scale_months", "lag_months", "n_obs", "p_max"]
    if fdr is not None:
        names.append(f"q_{fdr}")
    with ExitStack() as stack:
        veg, sources = open_inputs(stack, vegetation_file, spei_files)
        if veg.count % 12:
            raise ValueError("Input must contain complete calendar years starting in January.")
        first = (max_lag + max(sources) - 1 + 11) // 12
        n_blocks = (veg.count // 12 - first) // block_years
        if n_blocks < 5:
            raise ValueError("At least five complete time blocks are required.")
        stop = first + n_blocks * block_years
        times = np.arange(first * 12, stop * 12)
        times = times[np.isin(times % 12 + 1, months)]
        if len(times) < min_obs:
            raise ValueError("Too few candidate months.")
        # Whole-year blocks preserve calendar-month alignment during shuffling.
        groups = np.arange(len(times)).reshape(n_blocks, -1)
        rng = np.random.default_rng(seed)
        permutations = np.stack([groups[rng.permutation(n_blocks)].ravel()
                                 for _ in range(n_permutations)])
        candidates = np.array([(s, lag) for s in sources for lag in range(max_lag + 1)])
        with rasterio.open(path, "w", **output_profile(veg, len(names))) as dst:
            for window in spatial_windows(veg, block_size):
                y = read_data(veg, window, (times + 1).tolist())
                climate = {s: read_data(src, window) for s, src in sources.items()}
                result = np.full((len(names), *y.shape[1:]), np.nan)
                for row in range(y.shape[1]):
                    for col in range(y.shape[2]):
                        x = np.column_stack([climate[s][times - lag, row, col]
                                             for s, lag in candidates])
                        result[:5, row, col] = max_statistic(y[:, row, col], x, candidates,
                                                            permutations, selection)
                write_block(dst, result, window)
            for i, name in enumerate(names, 1):
                dst.set_band_description(i, name)
            dst.update_tags(block_years=str(block_years), n_blocks=str(n_blocks),
                            n_permutations=str(n_permutations), seed=str(seed), selection=selection,
                            first_response_band=str(first * 12 + 1), last_response_band=str(stop * 12),
                            response_months=",".join(map(str, months)))
    if fdr is not None:
        with rasterio.open(path, "r+") as dst:
            p = dst.read(5, masked=True).astype(float).filled(np.nan)
            q = adjust_fdr(p, fdr)
            dst.write(np.where(np.isfinite(q), q, -9999).astype("float32"), 6)


if __name__ == "__main__":
    spei_files = {s: f"outputs/spei_{s:02d}.tif" for s in range(1, 13)}
    drought_significance("outputs/ndvi_anomalies.tif", spei_files,
                         "outputs/drought_response_significance.tif")

import argparse
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from PyEMD import EEMD
from scipy.signal import find_peaks


def decompose(series, lower=12, upper=48, trials=100, seed=42):
    if not np.isfinite(series).all():
        return np.full((3, len(series)), np.nan)
    if np.ptp(series) == 0:
        return np.stack([np.zeros_like(series), np.zeros_like(series), series])
    eemd = EEMD(trials=trials, noise_width=0.05, parallel=False,
                separate_trends=True)
    eemd.noise_seed(seed)
    eemd.eemd(series)
    modes, residue = eemd.get_imfs_and_residue()
    components = np.zeros((3, len(series)))
    # Periods are measured in sampling intervals, not calendar years.
    for i, mode in enumerate(modes):
        if i == len(modes)-1:
            components[2] += mode
            continue
        extrema = len(find_peaks(mode, distance=3)[0]) + len(find_peaks(-mode)[0])
        period = 2*len(series)/extrema if extrema else np.inf
        group = 0 if period < lower else 1 if period <= upper else 2
        components[group] += mode
    components[2] += residue
    return components


def run(input, output, lower=12, upper=48, trials=100, seed=42, invalid=None):
    if not 0 < lower < upper or trials < 1 or seed < 0:
        raise ValueError("Invalid period limits, trials or seed.")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        src = stack.enter_context(rasterio.open(input))
        if src.count < 4:
            raise ValueError("At least four time steps are required.")
        profile = src.profile.copy()
        profile.update(driver="GTiff", dtype="float32", nodata=np.nan, compress="deflate")
        targets = [stack.enter_context(rasterio.open(output / f"{name}.tif", "w", **profile))
                   for name in ("short_period", "intermediate_period", "long_period_trend")]
        for _, window in src.block_windows(1):
            data = src.read(window=window, masked=True, out_dtype="float64").filled(np.nan)
            if invalid is not None:
                data[np.isclose(data, invalid, rtol=0, atol=1e-6)] = np.nan
            result = np.full((3, *data.shape), np.nan, dtype=np.float32)
            for row, col in np.argwhere(np.isfinite(data).all(axis=0)):
                result[:, :, row, col] = decompose(data[:, row, col], lower, upper, trials, seed)
            for dst, component in zip(targets, result):
                dst.write(component, window=window)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--lower", type=float, default=12)
    parser.add_argument("--upper", type=float, default=48)
    parser.add_argument("--trials", type=int, default=100)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--invalid", type=float)
    run(**vars(parser.parse_args()))

from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from scipy.stats import t

from moving_window_drought_response import (check_grid, spatial_windows, read_data,
                                           output_profile, write_block)


def partial_r(y, x, controls, min_obs=30, iid_pvalue=False):
    valid = np.isfinite(y) & np.isfinite(x) & np.isfinite(controls).all(axis=1)
    y, x, z = y[valid], x[valid], controls[valid]
    n, k = z.shape
    result = np.full(3 if iid_pvalue else 2, np.nan)
    result[1] = n
    if n < max(min_obs, k + 3):
        return result
    z = z - z.mean(axis=0)
    sd = z.std(axis=0)
    if np.any(sd == 0):
        return result
    design = np.column_stack((np.ones(n), z / sd))
    values = np.column_stack((y, x))
    coef, _, rank, _ = np.linalg.lstsq(design, values, rcond=None)
    if rank != k + 1:
        return result
    residuals = values - design @ coef
    norms = np.linalg.norm(residuals, axis=0)
    raw_norms = np.linalg.norm(values - values.mean(axis=0), axis=0)
    if np.any(norms <= 1e-12 * raw_norms) or np.any(norms == 0):
        return result
    r = float(np.clip(residuals[:, 0] @ residuals[:, 1] / np.prod(norms), -1, 1))
    result[0] = r
    if iid_pvalue:
        df = n - k - 2
        result[2] = 0.0 if abs(r) == 1 else 2 * t.sf(abs(r) * np.sqrt(df / (1 - r*r)), df)
    return result


def partial_correlation(vegetation_file, drought_file, control_files, output_file,
                        lag=0, months=range(1, 13), min_obs=30,
                        iid_pvalue=False, block_size=32):
    control_files = list(control_files)
    months = tuple(sorted(set(months)))
    if (lag < 0 or min_obs < 3 or block_size < 1 or not control_files
            or not months or not set(months) <= set(range(1, 13))):
        raise ValueError("Invalid lag, controls, months or sample size.")
    path = Path(output_file)
    if path.resolve() in {Path(p).resolve() for p in [vegetation_file, drought_file, *control_files]}:
        raise ValueError("Output must differ from inputs.")
    path.parent.mkdir(parents=True, exist_ok=True)
    names = ["partial_r", "n_obs"] + (["p_iid"] if iid_pvalue else [])
    with ExitStack() as stack:
        veg = stack.enter_context(rasterio.open(vegetation_file))
        drought = stack.enter_context(rasterio.open(drought_file))
        controls = [stack.enter_context(rasterio.open(p)) for p in control_files]
        for src in [drought, *controls]:
            check_grid(veg, src)
        times = np.arange(lag, veg.count)
        times = times[np.isin(times % 12 + 1, months)]
        if len(times) < max(min_obs, len(controls) + 3):
            raise ValueError("Too few candidate months.")
        dst = stack.enter_context(rasterio.open(path, "w", **output_profile(veg, len(names))))
        for window in spatial_windows(veg, block_size):
            bands = (times + 1).tolist()
            y = read_data(veg, window, bands)
            x = read_data(drought, window, (times - lag + 1).tolist())
            # Controls are evaluated at the vegetation response month.
            z = np.stack([read_data(src, window, bands) for src in controls], axis=-1)
            result = np.full((len(names), *y.shape[1:]), np.nan)
            for row in range(y.shape[1]):
                for col in range(y.shape[2]):
                    result[:, row, col] = partial_r(y[:, row, col], x[:, row, col],
                                                     z[:, row, col, :], min_obs, iid_pvalue)
            write_block(dst, result, window)
        for i, name in enumerate(names, 1):
            dst.set_band_description(i, name)
        dst.update_tags(lag_months=str(lag), response_months=",".join(map(str, months)))


if __name__ == "__main__":
    partial_correlation("outputs/ndvi_anomalies.tif", "outputs/spei_03.tif",
                        ["outputs/temperature_anomalies.tif", "outputs/radiation_anomalies.tif"],
                        "outputs/partial_drought_correlation.tif", months=range(4, 11))

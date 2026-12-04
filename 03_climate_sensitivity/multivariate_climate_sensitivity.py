import argparse
from contextlib import ExitStack

import numpy as np
from scipy.stats import t as student_t

from temperature_response_curve import (open_inputs, output_raster, windows,
                                        read_block, month_indices)


def fit_sensitivity(y, x, min_obs=60, iid_p=False):
    good = np.isfinite(y) & np.isfinite(x).all(axis=1)
    y, x = y[good], x[good]
    n, k = x.shape
    result = np.full(k*2 + 3 + k*iid_p, np.nan)
    result[2*k+1] = n
    if n < max(min_obs, k+2):
        return result
    sx, sy = x.std(axis=0), y.std()
    if np.any(sx == 0) or sy == 0:
        return result
    z = (x-x.mean(axis=0))/sx
    v = (y-y.mean())/sy
    design = np.column_stack((np.ones(n), z))
    coef, _, rank, singular = np.linalg.lstsq(design, v, rcond=None)
    if rank != k+1:
        return result
    residual = v-design@coef
    sse = residual@residual
    result[:k] = coef[1:]
    result[k:2*k] = coef[1:]*sy/sx
    result[2*k] = 1-sse/(v@v)
    result[2*k+2] = singular[0]/singular[-1]
    if iid_p:
        df = n-k-1
        _, s, vt = np.linalg.svd(design, full_matrices=False)
        se = np.sqrt(np.sum((vt.T/s)**2, axis=1)*sse/df)[1:]
        with np.errstate(divide="ignore", invalid="ignore"):
            result[2*k+3:] = 2*student_t.sf(np.abs(coef[1:]/se), df)
    return result


def run(vegetation, output, predictors, months=range(1, 13), min_obs=60,
        memory=False, iid_p=False, tile=32):
    pairs = [p.split("=", 1) for p in predictors]
    if any(len(p) != 2 or not all(p) for p in pairs):
        raise ValueError("Predictors must be name=path pairs.")
    names, paths = map(list, zip(*pairs))
    if len(set(names)) != len(names) or "vegetation_lag1" in names or min_obs < 3:
        raise ValueError("Invalid predictor names or minimum sample size.")
    files = [vegetation, *paths]
    if memory:
        names.append("vegetation_lag1")
    bands = ([f"beta_{name}" for name in names] + [f"slope_{name}" for name in names]
             + ["r2", "n_obs", "condition_number"])
    if iid_p:
        bands += [f"p_iid_{name}" for name in names]
    with ExitStack() as stack:
        srcs = open_inputs(stack, files)
        ref = srcs[0]
        times = month_indices(ref.count, months, first=int(memory))
        if len(times) < max(min_obs, len(names)+2):
            raise ValueError("Too few selected months.")
        dst = output_raster(stack, ref, output, bands, files)
        dst.update_tags(months=",".join(map(str, months)), vegetation_lag1=str(memory))
        for win in windows(ref, tile):
            y = read_block(ref, win, times)
            x = [read_block(src, win, times) for src in srcs[1:]]
            if memory:
                x.append(read_block(ref, win, times-1))
            x = np.stack(x, axis=-1)
            result = np.full((len(bands), *y.shape[1:]), np.nan)
            for i, j in np.ndindex(y.shape[1:]):
                result[:, i, j] = fit_sensitivity(y[:, i, j], x[:, i, j], min_obs, iid_p)
            dst.write(result.astype("float32"), window=win)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("vegetation")
    parser.add_argument("output")
    parser.add_argument("--predictors", nargs="+", required=True)
    parser.add_argument("--months", nargs="+", type=int, default=list(range(1, 13)))
    parser.add_argument("--min-obs", type=int, default=60)
    parser.add_argument("--memory", action="store_true")
    parser.add_argument("--iid-p", action="store_true")
    parser.add_argument("--tile", type=int, default=32)
    run(**vars(parser.parse_args()))

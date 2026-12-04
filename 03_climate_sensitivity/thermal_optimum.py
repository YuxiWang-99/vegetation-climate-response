import argparse
from contextlib import ExitStack

import numpy as np
import rasterio

from temperature_response_curve import CURVE_BANDS, output_raster, windows


OPTIMUM_BANDS = ("temperature_optimum", "growth_temperature_mean", "thermal_margin",
                 "response_at_optimum", "r2", "n_obs")


def estimate_optimum(curve, min_side=5, min_r2=0.1):
    center, scale, a, b, c, r2, n, lo, hi, below, above = curve
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        u = -b/(2*c)
        peak = center + scale*u
        response = a + b*u + c*u*u
    # Do not report a maximum outside the supported temperature range.
    valid = (np.isfinite(curve).all(axis=0) & (c < 0) & (scale > 0)
             & (peak > lo) & (peak < hi) & (below >= min_side)
             & (above >= min_side) & (r2 >= min_r2) & np.isfinite(response))
    return np.stack((np.where(valid, peak, np.nan), center,
                     np.where(valid, peak-center, np.nan),
                     np.where(valid, response, np.nan), r2, n))


def run(curve_file, output, min_side=5, min_r2=0.1, tile=128):
    if min_side < 1 or not 0 <= min_r2 <= 1:
        raise ValueError("Invalid support or R-squared threshold.")
    with ExitStack() as stack:
        src = stack.enter_context(rasterio.open(curve_file))
        if tuple(src.descriptions) != CURVE_BANDS:
            raise ValueError("Use the output of temperature_response_curve.py.")
        dst = output_raster(stack, src, output, OPTIMUM_BANDS, [curve_file])
        dst.update_tags(min_side=str(min_side), min_r2=str(min_r2),
                        temperature_unit="degC")
        for win in windows(src, tile):
            curve = src.read(window=win, masked=True, out_dtype="float64").filled(np.nan)
            dst.write(estimate_optimum(curve, min_side, min_r2).astype("float32"), window=win)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("curve_file")
    parser.add_argument("output")
    parser.add_argument("--min-side", type=int, default=5)
    parser.add_argument("--min-r2", type=float, default=0.1)
    parser.add_argument("--tile", type=int, default=128)
    run(**vars(parser.parse_args()))

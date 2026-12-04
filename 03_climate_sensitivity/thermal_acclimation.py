import argparse
import csv
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from temperature_response_curve import (open_inputs, output_raster, windows,
                                        read_block, month_indices, fit_block)
from thermal_optimum import OPTIMUM_BANDS, estimate_optimum


def slope(x, y):
    x = x-x.mean()
    den = x@x
    return (x@(y-y.mean()))/den if den > 0 else np.nan


def adjustment(optimum, growth, years, min_windows=3, min_warming_range=0.5):
    result = np.full((5, *optimum.shape[1:]), np.nan)
    for i, j in np.ndindex(optimum.shape[1:]):
        t, g = optimum[:, i, j], growth[:, i, j]
        good = np.isfinite(t) & np.isfinite(g)
        n = good.sum()
        result[4, i, j] = n
        if n < min_windows:
            continue
        t, g, year = t[good], g[good], years[good]
        result[0, i, j] = slope(year, t)
        result[1, i, j] = slope(year, g)
        result[2, i, j] = slope(year, t-g)
        if np.ptp(g) >= min_warming_range:
            result[3, i, j] = slope(g, t)
    return result


def run(vegetation, temperature, output, start_year, controls=(), months=range(1, 13),
        window_years=15, step_years=5, min_obs=60, min_side=5, min_r2=0.1,
        min_windows=3, min_warming_range=0.5, tile=32):
    if (min(window_years, step_years, min_side, tile) < 1 or min_obs < 5
            or min_windows < 3 or min_warming_range <= 0 or not 0 <= min_r2 <= 1):
        raise ValueError("Invalid window or fit settings.")
    files = [vegetation, temperature, *controls]
    output = Path(output)
    with ExitStack() as stack:
        sources = open_inputs(stack, files)
        ref = sources[0]
        if ref.count % 12:
            raise ValueError("Supply complete calendar years starting in January.")
        starts = list(range(0, ref.count//12-window_years+1, step_years))
        years = np.array(starts, dtype=float)+start_year+(window_years-1)/2
        if len(starts) < min_windows:
            raise ValueError("Too few windows; adjust the window length or step.")
        periods = [month_indices(ref.count, months, a*12, (a+window_years)*12)
                   for a in starts]
        if len(periods[0]) < max(min_obs, len(controls)+4):
            raise ValueError("Too few selected months per window.")
        names = [f"thermal_{start_year+a}_{start_year+a+window_years-1}.tif" for a in starts]
        # Write one stack of optimum estimates per period, then descriptive trends.
        paths = [output/name for name in names]
        summary_path = output/"thermal_adjustment.tif"
        summary_bands = ("topt_trend_degC_per_year", "growth_trend_degC_per_year",
                         "margin_trend_degC_per_year", "topt_vs_growth_slope", "n_windows")
        all_outputs = [*paths, summary_path, output/"windows.csv"]
        if {p.resolve() for p in all_outputs} & {Path(p).resolve() for p in files}:
            raise ValueError("Outputs must differ from inputs.")
        dsts = [output_raster(stack, ref, p, OPTIMUM_BANDS, files) for p in paths]
        summary = output_raster(stack, ref, summary_path, summary_bands, files)
        for dst, a in zip(dsts, starts):
            dst.update_tags(start_year=str(start_year+a), end_year=str(start_year+a+window_years-1),
                            min_side=str(min_side), min_r2=str(min_r2), months=",".join(map(str, months)))
        summary.update_tags(window_years=str(window_years), step_years=str(step_years),
                            min_warming_range=str(min_warming_range))
        for win in windows(ref, tile):
            arrays = [read_block(src, win, np.arange(ref.count)) for src in sources]
            optima, growth = [], []
            for times, dst in zip(periods, dsts):
                curve = fit_block([a[times] for a in arrays], min_obs)
                result = estimate_optimum(curve, min_side, min_r2)
                dst.write(result.astype("float32"), window=win)
                optima.append(result[0])
                growth.append(result[1])
            result = adjustment(np.stack(optima), np.stack(growth), years,
                                min_windows, min_warming_range)
            summary.write(result.astype("float32"), window=win)
    with (output/"windows.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["start_year", "end_year", "mid_year", "file"])
        for a, year, name in zip(starts, years, names):
            writer.writerow([start_year+a, start_year+a+window_years-1, year, name])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("vegetation")
    parser.add_argument("temperature")
    parser.add_argument("output")
    parser.add_argument("--start-year", type=int, required=True)
    parser.add_argument("--controls", nargs="*", default=[])
    parser.add_argument("--months", nargs="+", type=int, default=list(range(1, 13)))
    parser.add_argument("--window-years", type=int, default=15)
    parser.add_argument("--step-years", type=int, default=5)
    parser.add_argument("--min-obs", type=int, default=60)
    parser.add_argument("--min-side", type=int, default=5)
    parser.add_argument("--min-r2", type=float, default=0.1)
    parser.add_argument("--min-windows", type=int, default=3)
    parser.add_argument("--min-warming-range", type=float, default=0.5)
    parser.add_argument("--tile", type=int, default=32)
    run(**vars(parser.parse_args()))

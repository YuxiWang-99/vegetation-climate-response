import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata


def progressive_mk(y):
    z = np.zeros(len(y))
    score = 0.0
    for k in range(1, len(y)):
        score += np.sign(y[k] - y[:k]).sum()
        n = k+1
        _, counts = np.unique(y[:n], return_counts=True)
        variance = (n*(n-1)*(2*n+5) - np.sum(counts*(counts-1)*(2*counts+5)))/18
        if variance > 0:
            z[k] = score/np.sqrt(variance)
    return z


def detect(y, min_segment=2):
    y = np.asarray(y, dtype=float)
    n = len(y)
    if min_segment < 2 or n < 2*min_segment or not np.isfinite(y).all():
        raise ValueError("A complete series with two sufficiently long segments is required.")
    if np.ptp(y) == 0:
        raise ValueError("Change-point statistics are undefined for a constant series.")
    k = np.arange(min_segment, n-min_segment+1)
    uf = progressive_mk(y)
    ub = -progressive_mk(y[::-1])[::-1]
    ranks = rankdata(y)
    u = np.abs(2*np.cumsum(ranks)[k-1]-k*(n+1))
    pettitt = k[np.argmax(u)]
    p = min(1.0, 2*np.exp(-6*float(u.max())**2/(n**3+n**2)))
    z = (y-y.mean())/y.std(ddof=1)
    s = np.cumsum(z)
    buishand = k[np.argmax(np.abs(s[k-1]))]
    snht_stat = s[k-1]**2*(1/k+1/(n-k))
    snht = k[np.argmax(snht_stat)]
    # A split at k lies between observations k-1 and k (zero-based indices).
    splits = [("Pettitt", pettitt, u.max(), p),
              ("Buishand U", buishand, np.sum(s[:-1]**2)/(n*(n+1)), np.nan),
              ("SNHT", snht, snht_stat.max(), np.nan)]
    diff = uf-ub
    for i in k:
        if diff[i-1]*diff[i] < 0 or (diff[i] == 0 and diff[i-1] != 0):
            splits.append(("Sequential MK", i, np.nan, np.nan))
    return uf, ub, splits


def run(input, output, time="year", value="value", min_segment=2):
    df = pd.read_csv(input).sort_values(time)
    if df[time].isna().any() or df[time].duplicated().any():
        raise ValueError("Time labels must be unique and non-missing.")
    uf, ub, splits = detect(df[value].to_numpy(), min_segment)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    labels = df[time].to_numpy()
    pd.DataFrame([(method, labels[k-1], labels[k], stat, p) for method, k, stat, p in splits],
                 columns=["method", "last_before", "first_after", "statistic", "p_approx"]).to_csv(
                     output / "change_points.csv", index=False)
    df.assign(UF=uf, UB=ub).to_csv(output / "sequential_mk.csv", index=False)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(labels, uf, label="UF")
    ax.plot(labels, ub, label="UB")
    for level in (-1.96, 1.96):
        ax.axhline(level, color="0.5", linestyle="--", linewidth=0.8)
    ax.axhline(0, color="0.7", linewidth=0.8)
    ax.set(xlabel=time, ylabel="Sequential MK statistic")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output / "sequential_mk.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--time", default="year")
    parser.add_argument("--value", default="value")
    parser.add_argument("--min-segment", type=int, default=2)
    run(**vars(parser.parse_args()))

from pathlib import Path

import numpy as np
import pandas as pd


def compound_response(data, baseline, vpd_quantile=0.90, sm_quantile=0.10, min_years=10):
    if not 0 < sm_quantile < 1 or not 0 < vpd_quantile < 1 or min_years < 2 or baseline[0] > baseline[1]:
        raise ValueError("Invalid quantiles or baseline.")
    data = data.copy()
    dates = pd.to_datetime(data["date"])
    if dates.dt.to_period("M").duplicated().any():
        raise ValueError("Provide one observation per month for a single location.")
    data["month"] = dates.dt.month
    data[["vpd", "soil_moisture", "vegetation_anomaly"]] = data[["vpd", "soil_moisture", "vegetation_anomaly"]].replace([np.inf, -np.inf], np.nan)
    ref = data.loc[dates.dt.year.between(*baseline)].dropna(subset=["vpd", "soil_moisture"])
    groups = ref.groupby("month")
    limits = pd.DataFrame({"vpd_threshold": groups["vpd"].quantile(vpd_quantile),
                           "sm_threshold": groups["soil_moisture"].quantile(sm_quantile)})
    limits.loc[groups.size() < min_years] = np.nan
    data = data.join(limits, on="month")
    valid = data[["vpd", "soil_moisture", "vpd_threshold", "sm_threshold"]].notna().all(axis=1)
    high_vpd = data["vpd"] > data["vpd_threshold"]
    low_sm = data["soil_moisture"] < data["sm_threshold"]
    data["drought_type"] = np.select([high_vpd & low_sm, high_vpd, low_sm],
                                     ["compound", "atmospheric_only", "soil_only"], default="neither")
    data.loc[~valid, "drought_type"] = pd.NA
    summary = data.groupby("drought_type")["vegetation_anomaly"].agg(
        n_months="size", n_vegetation="count", mean_anomaly="mean", median_anomaly="median")
    return data, summary.reset_index()


if __name__ == "__main__":
    data = pd.read_csv("data/monthly_vpd_sm_vegetation.csv")
    classified, summary = compound_response(data, baseline=(1982, 2010))
    output = Path("outputs")
    output.mkdir(exist_ok=True)
    classified.to_csv(output / "compound_drought_months.csv", index=False)
    summary.to_csv(output / "compound_drought_summary.csv", index=False)

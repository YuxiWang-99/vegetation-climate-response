from pathlib import Path

import numpy as np
import pandas as pd


def drought_events(data, threshold=-1.0, min_duration=2, recovery_threshold=0.0,
                   recovery_months=2, max_followup=24):
    if min(min_duration, recovery_months, max_followup) < 1:
        raise ValueError("Durations must be positive.")
    data = data.copy()
    data.index = pd.to_datetime(data.pop("date")).dt.to_period("M")
    if data.index.has_duplicates or data.empty:
        raise ValueError("Provide one observation per month.")
    data = data.sort_index().reindex(pd.period_range(data.index.min(), data.index.max(), freq="M"))
    spei, veg = data["spei"].to_numpy(float), data["vegetation_anomaly"].to_numpy(float)
    dry = np.isfinite(spei) & (spei <= threshold)
    edges = np.diff(np.r_[False, dry, False].astype(int))
    starts, ends = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    records = []
    for start, end in zip(starts, ends):
        if end - start < min_duration:
            continue
        x = spei[start:end]
        y = veg[start:end]
        complete = np.isfinite(y).all()
        loss = float(y.min()) if complete else np.nan
        record = dict(start=str(data.index[start]), end=str(data.index[end - 1]),
                      duration=end - start, severity=float(np.sum(threshold - x)),
                      min_spei=float(x.min()), mean_spei=float(x.mean()),
                      mean_vegetation_anomaly=float(y.mean()) if complete else np.nan,
                      min_vegetation_anomaly=loss, recovery_time=np.nan,
                      observed_followup=0, recovery_status="not_assessed")
        if start == 0 or not np.isfinite(spei[start - 1]):
            record["recovery_status"] = "unknown_event_start"
        elif end == len(data) or not np.isfinite(spei[end]):
            record["recovery_status"] = "unknown_event_end"
        elif not complete:
            record["recovery_status"] = "missing_vegetation"
        elif loss >= recovery_threshold:
            record["recovery_status"] = "no_observed_decline"
        else:
            run = 0
            record["recovery_status"] = "right_censored"
            for k in range(end, min(end + max_followup, len(data))):
                if not np.isfinite(spei[k]) or not np.isfinite(veg[k]):
                    record["recovery_status"] = "missing_followup"
                    break
                if dry[k]:
                    record["recovery_status"] = "subsequent_drought"
                    break
                record["observed_followup"] = k - end + 1
                run = run + 1 if veg[k] >= recovery_threshold else 0
                if run >= recovery_months:
                    record["recovery_time"] = k - end - recovery_months + 2
                    record["recovery_status"] = "recovered"
                    break
        records.append(record)
    return pd.DataFrame(records, columns=["start", "end", "duration", "severity", "min_spei", "mean_spei",
                                          "mean_vegetation_anomaly", "min_vegetation_anomaly", "recovery_time",
                                          "observed_followup", "recovery_status"])


if __name__ == "__main__":
    result = drought_events(pd.read_csv("data/monthly_vegetation_spei.csv"))
    output = Path("outputs/drought_events.csv")
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)

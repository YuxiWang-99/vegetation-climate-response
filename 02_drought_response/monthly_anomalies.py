from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window


def monthly_anomalies(input_file, output_file, start_year, baseline,
                      standardize=False, min_years=10, block_size=32):
    output_file = Path(output_file)
    if output_file.resolve() == Path(input_file).resolve():
        raise ValueError("Input and output must differ.")
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(input_file) as src:
        if src.count % 12 or not start_year <= baseline[0] <= baseline[1] <= start_year + src.count // 12 - 1:
            raise ValueError("Use complete calendar years and a baseline within the record.")
        if not 2 <= min_years <= baseline[1] - baseline[0] + 1 or block_size < 1:
            raise ValueError("Invalid minimum years or block size.")
        first, last = baseline[0] - start_year, baseline[1] - start_year + 1
        profile = src.profile.copy()
        profile.update(dtype="float32", nodata=-9999, compress="deflate", BIGTIFF="IF_SAFER")
        with rasterio.open(output_file, "w", **profile) as dst:
            for row in range(0, src.height, block_size):
                for col in range(0, src.width, block_size):
                    h, w = min(block_size, src.height - row), min(block_size, src.width - col)
                    window = Window(col, row, w, h)
                    data = src.read(window=window, masked=True).astype(float).filled(np.nan)
                    data[~np.isfinite(data)] = np.nan
                    data = data.reshape(-1, 12, h, w)
                    ref = data[first:last]
                    n = np.isfinite(ref).sum(axis=0)
                    mean = np.divide(np.nansum(ref, axis=0), n,
                                     out=np.full(n.shape, np.nan), where=n >= min_years)
                    anomalies = data - mean
                    if standardize:
                        variance = np.divide(np.nansum((ref - mean) ** 2, axis=0), n - 1,
                                             out=np.full(n.shape, np.nan), where=n >= min_years)
                        sd = np.sqrt(variance)
                        anomalies = np.divide(anomalies, sd, out=np.full_like(anomalies, np.nan), where=sd > 0)
                    result = anomalies.reshape(src.count, h, w)
                    dst.write(np.where(np.isfinite(result), result, -9999).astype("float32"), window=window)
            for i in range(src.count):
                dst.set_band_description(i + 1, f"{start_year + i // 12}-{i % 12 + 1:02d}")


if __name__ == "__main__":
    monthly_anomalies("data/ndvi_monthly.tif", "outputs/ndvi_anomalies.tif",
                      start_year=1982, baseline=(1982, 2010), standardize=True)

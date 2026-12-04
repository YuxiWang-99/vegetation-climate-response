from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from rasterio.warp import transform
from climate_indices import compute, indices


def calculate_spei(precip, pet, scale, start_year, calibration):
    precip = np.asarray(precip, dtype=float)
    pet = np.asarray(pet, dtype=float)
    if precip.ndim != 1 or precip.shape != pet.shape:
        raise ValueError("Precipitation and PET must be matching monthly series.")
    n = precip.size
    if not n or n % 12 or not 1 <= scale <= n:
        raise ValueError("Use complete calendar years and a valid monthly scale.")
    if not start_year <= calibration[0] <= calibration[1] <= start_year + n // 12 - 1:
        raise ValueError("Calibration years must fall within the input period.")
    if not (np.isfinite(precip).all() and np.isfinite(pet).all()):
        return np.full(n, np.nan)
    if (precip < 0).any() or (pet < 0).any():
        return np.full(n, np.nan)
    return indices.spei(
        precips_mm=precip, pet_mm=pet, scale=scale,
        distribution=indices.Distribution.gamma,
        periodicity=compute.Periodicity.monthly,
        data_start_year=start_year,
        calibration_year_initial=calibration[0],
        calibration_year_final=calibration[1],
    )


def thornthwaite(temperature, latitude, start_year):
    return indices.pet(
        temperature_celsius=temperature,
        latitude_degrees=latitude,
        data_start_year=start_year,
    )


def spei_from_csv(input_file, output_file, scale, start_year, calibration,
                  latitude=None):
    data = pd.read_csv(input_file)
    precip = data["Pre"].to_numpy(dtype=float)
    if "PET" in data:
        pet = data["PET"].to_numpy(dtype=float)
    else:
        temperature = data["Tas"].to_numpy(dtype=float)
        if latitude is None or not -90 < latitude < 90:
            raise ValueError("A valid latitude is required for Thornthwaite PET.")
        if not np.isfinite(temperature).all() or (temperature == -100).any():
            raise ValueError("Temperature contains missing observations.")
        pet = thornthwaite(temperature, latitude, start_year)
    result = calculate_spei(precip, pet, scale, start_year, calibration)
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"date": pd.date_range(f"{start_year}-01-01", periods=len(result), freq="MS"),
                  f"SPEI_{scale}": result}).to_csv(output_file, index=False)


def read_window(src, window, missing):
    values = src.read(window=window, masked=True).astype(float).filled(np.nan)
    if missing is not None:
        values[values == missing] = np.nan
    return values


def spei_from_rasters(precip_file, climate_file, output_file, scale,
                      start_year, calibration, climate_type="temperature",
                      precip_missing=-100, climate_missing=-100, block_size=32):
    if climate_type not in ("temperature", "pet"):
        raise ValueError("climate_type must be 'temperature' or 'pet'.")
    if block_size < 1:
        raise ValueError("block_size must be positive.")
    output_file = Path(output_file)
    if output_file.resolve() in (Path(precip_file).resolve(), Path(climate_file).resolve()):
        raise ValueError("Output must differ from the input files.")
    output_file.parent.mkdir(parents=True, exist_ok=True)

    with rasterio.open(precip_file) as p, rasterio.open(climate_file) as c:
        if (p.shape != c.shape or p.count != c.count or p.crs != c.crs
                or not p.transform.almost_equals(c.transform)):
            raise ValueError("Input raster grids and time dimensions must match.")
        if p.count % 12 or not 1 <= scale <= p.count:
            raise ValueError("Input bands must cover complete calendar years.")
        if not start_year <= calibration[0] <= calibration[1] <= start_year + p.count // 12 - 1:
            raise ValueError("Calibration years must fall within the input period.")
        if climate_type == "temperature" and p.crs is None:
            raise ValueError("A CRS is required to calculate latitude.")

        profile = p.profile.copy()
        profile.update(driver="GTiff", dtype="float32", nodata=-9999.0,
                       compress="deflate", BIGTIFF="IF_SAFER")
        with rasterio.open(output_file, "w", **profile) as dst:
            for row in range(0, p.height, block_size):
                for col in range(0, p.width, block_size):
                    height = min(block_size, p.height - row)
                    width = min(block_size, p.width - col)
                    window = Window(col, row, width, height)
                    precip = read_window(p, window, precip_missing)
                    climate = read_window(c, window, climate_missing)
                    result = np.full(precip.shape, -9999.0, dtype=np.float32)

                    valid = np.isfinite(precip).all(axis=0) & np.isfinite(climate).all(axis=0)
                    valid &= (precip >= 0).all(axis=0)
                    if climate_type == "pet":
                        valid &= (climate >= 0).all(axis=0)
                    rr, cc = np.where(valid)

                    if climate_type == "temperature" and rr.size:
                        # Geographic coordinates of pixel centres, including projected grids.
                        xs, ys = rasterio.transform.xy(p.transform, rr + row, cc + col)
                        _, latitudes = transform(p.crs, "EPSG:4326", xs, ys)
                    else:
                        latitudes = np.zeros(rr.size)

                    for i, j, latitude in zip(rr, cc, latitudes):
                        if climate_type == "temperature":
                            if not -90 < latitude < 90:
                                continue
                            pet = thornthwaite(climate[:, i, j], latitude, start_year)
                        else:
                            pet = climate[:, i, j]
                        values = calculate_spei(precip[:, i, j], pet, scale,
                                                start_year, calibration)
                        result[:, i, j] = np.where(np.isfinite(values), values, -9999.0)
                    dst.write(result, window=window)
            dst.update_tags(index="SPEI", scale_months=scale, distribution="gamma",
                            calibration_start=calibration[0], calibration_end=calibration[1])
            for band in range(1, p.count + 1):
                year, month = divmod(band - 1, 12)
                dst.set_band_description(band, f"{start_year + year:04d}-{month + 1:02d}")


if __name__ == "__main__":
    # Monthly bands start in January and follow chronological order.
    spei_from_rasters(
        precip_file="data/input/precipitation_monthly.tif",
        climate_file="data/input/temperature_monthly.tif",
        output_file="outputs/spei_24.tif",
        scale=24,
        start_year=2015,
        calibration=(2015, 2100),
        climate_type="temperature",
    )

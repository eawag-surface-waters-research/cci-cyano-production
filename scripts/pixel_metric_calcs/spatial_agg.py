import os
from pathlib import Path
import sys
sys.path.append(os.path.abspath('../'))
sys.path.append(os.path.abspath('./scripts/'))
import netCDF4
import numpy as np
import multiprocessing
from functools import partial
import warnings
from contextlib import contextmanager
import functions as f
from pixel_metric_calcs.base import PixelCalcBase

class SpatialAgg(PixelCalcBase):
    def __init__(self, *args, **kwargs):

        kwargs = kwargs | {'metric_name': "background_median"}
        super().__init__(*args, **kwargs)
        
    def build_path(self):
        out_dir = os.path.join(
                self.out_folder,
                "calculated_values",
                "spatial_aggregation_values",
                self.variable,
            )
        os.makedirs(out_dir, exist_ok=True)
        self.save_fp = os.path.join(out_dir, f"ID{self.lakeID}_background_agg.nc")

    def read_input(self):
        self.data_path = os.path.join(self.out_folder,'extract',self.variable,f"{self.lakeID}.nc")
    
    def _get_spatial_inputs(self, nc):
        """Return time values, valid interior coordinates, and pixel locations."""
        lat = np.asarray(nc.variables["lat"][:])
        lon = np.asarray(nc.variables["lon"][:])

        t_all = f.unix_to_datenum(nc.variables["time"][:])
        nlat = len(nc.dimensions["lat"])
        nlon = len(nc.dimensions["lon"])

        coords = np.asarray(self.valid_coords, dtype=int).reshape(-1,2)
        interior = (
            (coords[:, 0] >= 1)
            & (coords[:, 0] < nlat - 1)
            & (coords[:, 1] >= 1)
            & (coords[:, 1] < nlon - 1)
        )
        coords = coords[interior]

        return (
            t_all,
            coords,
            lat[coords[:, 0]],
            lon[coords[:, 1]],
        )

    @staticmethod
    def _nanmedian_last_axis(windows):
        """NaN-ignoring median over the last axis; same values as np.nanmedian, ~10x faster
        for the short (9-element) windows used here. All-NaN windows give NaN."""
        ordered = np.sort(windows, axis=-1)                 # NaNs sort to the end
        n_valid = np.count_nonzero(~np.isnan(windows), axis=-1)
        lo = np.take_along_axis(ordered, np.maximum((n_valid - 1) // 2, 0)[..., None], axis=-1)[..., 0]
        hi = np.take_along_axis(ordered, np.maximum(n_valid // 2, 0)[..., None], axis=-1)[..., 0]
        median = np.where(n_valid % 2 == 1, lo, (lo + hi) / 2).astype(windows.dtype)
        median[n_valid == 0] = np.nan
        return median

    @staticmethod
    def _calculate_block(data_var, qa_var, coords, start, stop, time_step=16):
        """Calculate spatial aggregation values for time indices [start, stop).

        Reads time_step slices at a time, so the (time, pixel, 9) window array stays bounded
        (~80 MB for the largest lakes) whatever the size of [start, stop).
        """
        n_pixels = len(coords)
        values = np.full((stop - start, n_pixels), np.nan, dtype=np.float32)
        if n_pixels == 0:
            return values

        offsets_i = np.array([-1, -1, -1, 0, 0, 0, 1, 1, 1], dtype=int)
        offsets_j = np.array([-1, 0, 1, -1, 0, 1, -1, 0, 1], dtype=int)
        rows = coords[:, 0, None] + offsets_i              # (n_pixels, 9)
        cols = coords[:, 1, None] + offsets_j

        for t0 in range(start, stop, time_step):
            t1 = min(t0 + time_step, stop)
            data = np.asarray(data_var[t0:t1], dtype=np.float32)   # (T, lat, lon)
            qa = np.asarray(qa_var[t0:t1])

            windows = data[:, rows, cols]                    # (T, n_pixels, 9)
            windows[(windows == -9999) | (qa[:, rows, cols] != 0)] = np.nan
            values[t0 - start:t1 - start] = SpatialAgg._nanmedian_last_axis(windows)

        return values

    def calculate(self):
        """Calculate and retain the complete result in memory."""
        with netCDF4.Dataset(self.data_path) as nc:
            (
                self.datenum_arr,
                self.coords,
                self.lat_vals,
                self.lon_vals,
            ) = self._get_spatial_inputs(nc)

            data_var = nc.variables[getattr(nc, "variable")]
            qa_var = nc.variables[getattr(nc, "qa")]
            ntime = len(nc.dimensions["time"])

            self.values = self._calculate_block(
                data_var,
                qa_var,
                self.coords,
                0,
                ntime,
            )

    def _create_output(self, ds, t_all, coords, lat_vals, lon_vals, block_size):
        """Create dimensions and variables for a spatial aggregation cache."""
        n_pixels = len(coords)
        ntime = len(t_all)

        ds.createDimension("time", ntime)
        ds.createDimension("pixel", n_pixels)

        ds.createVariable("time", "f8", ("time",))[:] = t_all
        ds.createVariable("pixel_i", "i4", ("pixel",))[:] = coords[:, 0]
        ds.createVariable("pixel_j", "i4", ("pixel",))[:] = coords[:, 1]
        ds.createVariable("lat", "f8", ("pixel",))[:] = lat_vals
        ds.createVariable("lon", "f8", ("pixel",))[:] = lon_vals

        chunksizes = None
        if n_pixels > 0 and ntime > 0:
            chunksizes = (
                min(block_size, ntime),
                min(256, n_pixels),
            )

        return ds.createVariable(
            "MA_value",
            "f4",
            ("time", "pixel"),
            fill_value=np.nan,
            zlib=True,
            complevel=4,
            chunksizes=chunksizes,
        )

    def write_output(self):
        """Write the complete in-memory result for a small lake."""
        with netCDF4.Dataset(self.save_fp, "w") as ds:
            ma_var = self._create_output(
                ds,
                self.datenum_arr,
                self.coords,
                self.lat_vals,
                self.lon_vals,
                block_size=len(self.datenum_arr),
            )
            ma_var[:, :] = self.values

    def calculate_and_write_chunked(self, block_size=64):
        """Calculate and write aggregation values without retaining all results."""
        with netCDF4.Dataset(self.data_path) as src:
            (
                t_all,
                coords,
                lat_vals,
                lon_vals,
            ) = self._get_spatial_inputs(src)

            data_var = src.variables[getattr(src, "variable")]
            qa_var = src.variables[getattr(src, "qa")]
            ntime = len(src.dimensions["time"])

            with netCDF4.Dataset(self.save_fp, "w") as dst:
                ma_var = self._create_output(
                    dst,
                    t_all,
                    coords,
                    lat_vals,
                    lon_vals,
                    block_size=block_size,
                )

                for start in range(0, ntime, block_size):
                    stop = min(start + block_size, ntime)

                    values = self._calculate_block(
                        data_var,
                        qa_var,
                        coords,
                        start,
                        stop,
                    )
                    ma_var[start:stop, :] = values


    @contextmanager
    def open_cache(self):
        ds = netCDF4.Dataset(self.save_fp, "r")
        try:
            pixel_i = np.asarray(ds.variables["pixel_i"][:])
            pixel_j = np.asarray(ds.variables["pixel_j"][:])

            self._aggregation_pixel_index = {
                (i, j): idx
                for idx, (i, j) in enumerate(zip(pixel_i, pixel_j))
            }

            yield ds

        finally:
            ds.close()

if __name__ == '__main__':
    test_bloom = SpatialAgg(lakeID = 3500,
                            out_folder = "C:/Users/schelian/cci-cyano-production/data/v3.0",
                            variable = 'chla',
                            version = '3.0')
    test_bloom.run_chunked()

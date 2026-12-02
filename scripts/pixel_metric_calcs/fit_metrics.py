import os
from pathlib import Path
import sys
sys.path.append(os.path.abspath('../'))
sys.path.append(os.path.abspath('./scripts/'))
import netCDF4
import numpy as np
import multiprocessing
from scipy.stats import pearsonr
from sklearn.metrics import mean_squared_error, r2_score
from csaps import csaps
import warnings
import functions as f
from pixel_metric_calcs.base import PixelCalcBase

_GLOBALS = {}

METRICS = [
    "values_per_pixel",
    "r2",
    "MAD",
    "RMSE",
    "correlation",
]


def _pixel_metrics(values_m, time_m, smoothing, coord):
    """Refit the smoothing spline for one pixel's valid observations and score the fit."""
    i, j = coord
    smoothing = float(smoothing)

    if not np.isfinite(smoothing):
        warnings.warn(f"Check data for lat, lon indices:{(i, j)}, perhaps smoothing parameter is nan or duplicates in time axis.")

    results = {
        "values_per_pixel": np.nan,
        "r2": np.nan,
        "MAD": np.nan,
        "RMSE": np.nan,
        "correlation": np.nan,
    }

    results["values_per_pixel"] = len(values_m)

    if len(values_m) < 2:
        return results

    try:
        y_pred = csaps(
            time_m,
            values_m,
            time_m,
            smooth=smoothing,
        )
    except Exception as e:
        warnings.warn(f"csaps failed at {(i,j)}: {e}")
        return results

    valid = (
        np.isfinite(values_m)
        & np.isfinite(y_pred)
    )

    if valid.sum() < 2:
        return results

    y_true = values_m[valid]
    y_pred = y_pred[valid]

    results["r2"] = r2_score(y_true, y_pred)
    results["MAD"] = np.median(np.abs(y_true - y_pred))
    results["RMSE"] = np.sqrt(mean_squared_error(y_true, y_pred))

    try:
        results["correlation"], _ = pearsonr(y_true, y_pred)
    except Exception:
        pass

    return results


def _init_worker(t_all):
    """Per-process initialiser: only the (small) time axis is shared; pixel data arrives in batches."""
    _GLOBALS["t_all"] = t_all


def _metrics_batch(batch):
    """Compute metrics for a batch of pixels given in packed (CSR) form.

    batch = (values, time_idx, offsets, smoothing, coords): pixel k's valid observations are
    values[offsets[k]:offsets[k+1]] at time indices time_idx[offsets[k]:offsets[k+1]].
    """
    values, time_idx, offsets, smoothing, coords = batch
    t_all = _GLOBALS["t_all"]
    return [
        _pixel_metrics(values[offsets[k]:offsets[k + 1]], t_all[time_idx[offsets[k]:offsets[k + 1]]],
                       smoothing[k], coords[k])
        for k in range(len(smoothing))
    ]


class FitMetric(PixelCalcBase):
    def __init__(self, *args, **kwargs):

        kwargs = kwargs | {'metric_name': "fit_metrics"}
        super().__init__(*args, **kwargs)

    def build_path(self,):
        """Return the cache path for one lake and one time window."""

        out_dir = os.path.join(
            self.out_folder,
            "calculated_values",
            "metrics",
            self.variable,
        )
        os.makedirs(out_dir, exist_ok=True)
        filename = f"ID{self.lakeID}_{self.start_year}_{self.end_year}.nc"
        self.save_fp = os.path.join(out_dir, filename)

    def read_input(self):
        self.p_path = Path(self.p_path).resolve()
        self.e_path = Path(self.e_path).resolve()
        if not self.p_path.is_file():
            raise FileNotFoundError(f"Invalid extract data_path {self.p_path}")

        if not self.e_path.is_file():
            raise FileNotFoundError(f"Invalid extract data_path {self.e_path}")
        return self.p_path, self.e_path

    def _load_valid_observations(self, coords, time_block=256):
        """Gather each pixel's valid observations (value != -9999, QA == 0, year in window).

        Reads the extract cube in blocks of time steps and keeps only valid observations of the
        given pixels, packed per pixel in time order, so memory scales with the number of valid
        observations rather than with the full (time, lat, lon) cube.

        Returns t_all, values, time_idx, offsets (CSR layout, see _metrics_batch).
        """
        ii, jj = coords[:, 0], coords[:, 1]
        with netCDF4.Dataset(self.e_path) as nc:
            t_all = f.unix_to_datenum(nc.variables["time"][:])
            years_all = np.array([d.year for d in f.datenum_to_datetime(t_all)])
            year_mask = (years_all >= self.start_year) & (years_all <= self.end_year)

            data_var = nc.variables[getattr(nc, "variable")]
            qa_var = nc.variables[getattr(nc, "qa")]
            data_var.set_auto_mask(False)
            qa_var.set_auto_mask(False)

            values, time_idx, pixel = [], [], []
            for start in range(0, len(t_all), time_block):
                stop = min(start + time_block, len(t_all))
                v = np.asarray(data_var[start:stop])[:, ii, jj]
                q = np.asarray(qa_var[start:stop])[:, ii, jj]
                keep = (v != -9999) & (q == 0) & year_mask[start:stop, None]
                t_loc, p = np.nonzero(keep)
                values.append(v[t_loc, p])
                time_idx.append((t_loc + start).astype(np.int32))
                pixel.append(p.astype(np.int32))

        pixel = np.concatenate(pixel) if pixel else np.empty(0, np.int32)
        order = np.argsort(pixel, kind="stable")          # group by pixel, keeping time order
        values = np.concatenate(values)[order] if values else np.empty(0, np.float32)
        time_idx = np.concatenate(time_idx)[order] if time_idx else np.empty(0, np.int32)
        offsets = np.concatenate([[0], np.cumsum(np.bincount(pixel, minlength=len(coords)))])
        return t_all, values, time_idx, offsets

    def _compute_metrics(self, coords, batch_size=500):
        """Return a list of per-pixel metric dicts, in the order of coords."""
        t_all, values, time_idx, offsets = self._load_valid_observations(coords)
        with netCDF4.Dataset(self.p_path) as nc:
            smoothing = np.ma.filled(nc.variables["smoothing_parameter"][:], np.nan)[coords[:, 0], coords[:, 1]]

        def batches():
            for a in range(0, len(coords), batch_size):
                b = min(a + batch_size, len(coords))
                lo, hi = offsets[a], offsets[b]
                yield (values[lo:hi], time_idx[lo:hi], offsets[a:b + 1] - lo, smoothing[a:b], coords[a:b])

        if self.n_workers == 1:
            _init_worker(t_all)
            return [r for batch in batches() for r in _metrics_batch(batch)]

        with multiprocessing.Pool(self.n_workers, initializer=_init_worker, initargs=(t_all,)) as pool:
            return [r for batch in pool.imap(_metrics_batch, batches()) for r in batch]

    def _metric_grids(self, nlat, nlon):
        """Run the metric calculation and return {metric: (nlat, nlon) float32 grid, -9999 = not computed}."""
        coords = np.asarray(self.valid_coords, dtype=int).reshape(-1, 2)
        results = self._compute_metrics(coords)
        grids = {}
        for metric in METRICS:
            grid = np.full((nlat, nlon), -9999.0, dtype=np.float32)
            grid[coords[:, 0], coords[:, 1]] = [r[metric] for r in results]
            grids[metric] = grid
        return grids

    def calculate(self):
        """Compute fit metrics for every valid pixel, kept in memory.

        Returns
        -------
        dict
            {metric_name: {(i, j): value}} for metric_name in METRICS.
        """
        with netCDF4.Dataset(self.e_path) as src:
            nlat, nlon = len(src.dimensions["lat"]), len(src.dimensions["lon"])
        self.metric_grids = self._metric_grids(nlat, nlon)
        self.metric_data = {
            metric: {(int(i), int(j)): grid[i, j] for i, j in self.valid_coords}
            for metric, grid in self.metric_grids.items()
        }
        return self.metric_data

    def write_output(self):

        if not hasattr(self, "metric_grids"):
            raise ValueError(
                "calculate() must be run first."
            )

        with netCDF4.Dataset(self.save_fp, "w") as ds:
            self._create_output(ds)
            for metric in METRICS:
                ds.variables[metric][:] = self.metric_grids[metric]

    def read_cached_metric(self, metric_name):
        """Read one metric from a lake/window NetCDF cache."""
        with netCDF4.Dataset(self.save_fp, "r") as ds:
            if metric_name not in ds.variables:
                raise KeyError(
                    f"Metric {metric_name!r} is not present in {self.save_fp}"
                )

            ds.set_auto_mask(False)
            grid = np.asarray(ds.variables[metric_name][:, :])

        computed = np.argwhere(grid != -9999.0)

        return {(int(i), int(j)): grid[i, j] for i, j in computed}

    def _create_output(self, ds, block_size=1000):

        with netCDF4.Dataset(self.e_path) as src:

            lat = np.asarray(
                src.variables["lat"][:]
            )

            lon = np.asarray(
                src.variables["lon"][:]
            )

        ds.createDimension("lat", len(lat))
        ds.createDimension("lon", len(lon))

        ds.createVariable(
            "lat",
            "f8",
            ("lat",),
        )[:] = lat

        ds.createVariable(
            "lon",
            "f8",
            ("lon",),
        )[:] = lon

        for metric in METRICS:

            ds.createVariable(
                metric,
                "f4",
                ("lat", "lon"),
                fill_value=-9999.0,
                zlib=True,
                complevel=4,
                chunksizes=(
                    min(block_size, len(lat)),
                    min(block_size, len(lon)),
                ),
            )

        ds.lake_id = str(self.lakeID)
        ds.version = str(self.version)
        ds.variable = str(self.variable)
        ds.metric_name = "fit_metrics"
        ds.start_year = self.start_year
        ds.end_year = self.end_year

        return lat, lon

    def calculate_and_write_chunked(
        self,
        block_size=1000,
    ):
        """
        Calculate all fit metrics and write them to disk.

        The outputs are 2D (lat, lon) grids, so they are filled in memory and written once per
        metric; per-pixel writes into the compressed variables cost ~0.5 ms each.

        Parameters
        ----------
        block_size : int, optional
            NetCDF chunk size along lat and lon.
        """

        with netCDF4.Dataset(self.save_fp, "w") as ds:
            lat, lon = self._create_output(ds, block_size=block_size)
            grids = self._metric_grids(len(lat), len(lon))
            for metric in METRICS:
                ds.variables[metric][:] = grids[metric]

        return self.save_fp



if __name__ == '__main__':
    test_bloom = FitMetric(lakeID = 3500,
                            out_folder = "C:/Users/schelian/cci-cyano-production/data/v3.0",
                            variable = 'chla',
                            version = '3.0')
    test_bloom.run_chunked()

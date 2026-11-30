import os
import sys
sys.path.append(os.path.abspath('../'))
sys.path.append(os.path.abspath('./scripts/'))
from pathlib import Path
import logging
import netCDF4
import re
import numpy as np
import pandas as pd
import datetime
import multiprocessing
from functools import partial
from scipy.stats import gaussian_kde
from scipy.signal import fftconvolve
import warnings
from contextlib import contextmanager
import functions as f
from pixel_metric_calcs.base import PixelCalcBase
from pixel_metric_calcs.bloom_assemble import BloomAssemble

_GLOBALS = {}

OUTPUT_COLS = [
    "x_low",
    "x_high",
    "y_low",
    "y_high",
    "probability",
]

def _evaluate_probability_rows(kde, xi, y_rows):
    """Evaluate KDE density for a block of grid rows."""
    Xi, Yi = np.meshgrid(xi, y_rows)

    return kde(
        np.vstack([Xi.ravel(), Yi.ravel()])
    ).reshape(Xi.shape)


def _evaluate_density_on_unit_grid(kde, x, y, xi, yi):
    """Evaluate a fitted gaussian_kde on the grid (yi, xi) by FFT convolution.

    Exact (to floating-point rounding, ~1e-17) when the data x, y are integers and xi, yi are
    integer grids with unit spacing: the KDE is then the 2D histogram of the data convolved with
    the Gaussian kernel (kde.covariance). Cost no longer depends on the number of blooms
    (lake 310: 0.4 s vs 192 s for direct evaluation).

    Returns None when those conditions don't hold, so callers can fall back to direct evaluation.
    """
    if not (np.all(np.diff(xi) == 1) and np.all(np.diff(yi) == 1)
            and float(xi[0]).is_integer() and float(yi[0]).is_integer()):
        return None
    col = np.asarray(x) - int(xi[0])
    row = np.asarray(y) - int(yi[0])
    if col.min() < 0 or row.min() < 0 or col.max() >= len(xi) or row.max() >= len(yi):
        return None

    hist = np.zeros((len(yi), len(xi)))
    np.add.at(hist, (row, col), 1.0)
    hist /= hist.sum()

    dx, dy = np.meshgrid(np.arange(-(len(xi) - 1), len(xi)), np.arange(-(len(yi) - 1), len(yi)))
    cov = kde.covariance                              # order: [x, y]
    inv = np.linalg.inv(cov)
    kernel = np.exp(-0.5 * (inv[0, 0] * dx**2 + 2 * inv[0, 1] * dx * dy + inv[1, 1] * dy**2))
    kernel /= 2 * np.pi * np.sqrt(np.linalg.det(cov))

    return fftconvolve(hist, kernel, mode="same")


def pair_bloom_events(assembly_df):
    """Pair each peak with the closest preceding primary and following secondary event, per pixel.

    Vectorised equivalent of grouping by (i, j) and applying functions.find_preceding_and_following.
    Events on the same date are ordered primary, then peak, then secondary, so a green-up on the
    peak's date counts as preceding it and a green-down on that date as following it.

    Returns
    -------
    pandas.DataFrame
        Index year.DOY of the peak; columns prev_var1_time, next_var2_time, qa_column.
        Only fully bracketed peaks are returned.
    """
    df = assembly_df.copy()
    is_primary = df["primary"].fillna(False).astype(bool)
    is_secondary = df["secondary"].fillna(False).astype(bool)
    is_peak = df["qa_column"].notna()
    df["_rank"] = np.where(is_primary, 0, np.where(is_peak, 1, 2))
    df["var1_time"] = df["year.DOY"].where(is_primary)
    df["var2_time"] = df["year.DOY"].where(is_secondary)
    df = df.sort_values(["i", "j", "year.DOY", "_rank"], kind="stable")

    groups = [df["i"], df["j"]]
    df["prev_var1_time"] = df["var1_time"].groupby(groups).ffill()
    df["next_var2_time"] = df["var2_time"].groupby(groups).bfill()

    peaks = df.loc[df["qa_column"].notna(), ["year.DOY", "prev_var1_time", "next_var2_time", "qa_column"]]
    return peaks.set_index("year.DOY").dropna()


class BloomProb(PixelCalcBase):

    def __init__(
        self,
        *args,
        qa_value=None,
        bloom_prob_threshold=0.05,
        start_year=0,
        end_year=9999,
        interval=21,
        resolution=1,
        x_max=400,
        y_max=730,
        **kwargs,
    ):

        kwargs = kwargs | {"metric_name": "bloom_probability"}
        # start/end year go to the base class too, so self.start_year/end_year are the split
        # clipped to the data's year range (used for filtering, the filename and attributes).
        super().__init__(*args, start_year=start_year, end_year=end_year, **kwargs)

        self.qa_value = qa_value
        self.start_year_filter = start_year
        self.end_year_filter = end_year

        self.bloom_prob_threshold = bloom_prob_threshold
        self.interval = interval
        self.resolution = resolution
        self.x_max = x_max
        self.y_max = y_max


    def build_path(self):
        start_label = max(self.start_year, self.start_year_filter)
        end_label = min(self.end_year, self.end_year_filter)

        qa_label = (
            "all"
            if self.qa_value is None
            else "qa" + "".join(map(str, sorted(self.qa_value)))
        )

        out_dir = f.construct_bloom_prob_dirpath(
            self.out_folder,
            self.variable
        )
        os.makedirs(out_dir, exist_ok=True)

        filename = f.construct_bloom_prob_filename(
            lakeID = self.lakeID, start_year = start_label, end_year = end_label, qa_label = qa_label,
            interval = self.interval, resolution = self.resolution, x_max = self.x_max, y_max = self.y_max
        )

        self.save_fp = os.path.join(out_dir, filename)
        return out_dir, self.save_fp


    def read_input(self):
        """Locate bloom assembly cache file.
        Checks in 'kde_data' folder (legacy name for the data), 
        if not found in 'bloom_assembly_data' folder."""

        filename = f.construct_bloom_assembly_filename(self.lakeID)

        self.bloom_assembly_fp = f.construct_bloom_assembly_dirpath(self.out_folder, self.variable) /filename

        if not os.path.isfile(self.bloom_assembly_fp):

            self.bloom_assembly_fp = os.path.join(
                self.out_folder,
                "calculated_values",
                "kde_data",
                self.variable,
                filename,
            )

            if not os.path.isfile(self.bloom_assembly_fp):
                raise FileNotFoundError(
                    f"Could not find bloom assembly file: {filename}"
                )

        return self.bloom_assembly_fp


    def calculate(self):
        """Calculate and retain the complete result in memory."""

        fit = self._fit_bloom_kde()

        if fit is None:
            self.bloom_prob_df = pd.DataFrame()
            return self.bloom_prob_df

        self.kde, self.result_qa, x, y = fit
        self.result_start_year, self.result_end_year = self.start_year, self.end_year
        self.bloom_prob_df = self._calculate_probability_grid(self.kde, x, y)

        return self.bloom_prob_df

    @staticmethod
    def _probability_dataframe(
        density,
        y_rows,
        xi,
        interval,
        resolution,
        first_window_row=0,
    ):
        """Convert a density block into probability-window rows."""
        n_cells = int(round(interval / resolution))

        if n_cells < 1:
            raise ValueError("interval/resolution must be at least one cell.")

        density = np.vstack(density) * resolution**2

        integral = np.cumsum(np.cumsum(density, axis=0),axis=1)
        integral = np.pad(integral, ((1, 0), (1, 0)))

        window_sum = (
            integral[n_cells:, n_cells:]
            - integral[:-n_cells, n_cells:]
            - integral[n_cells:, :-n_cells]
            + integral[:-n_cells, :-n_cells]
        )
        window_sum = np.clip(window_sum, 0, None)

        n_y, n_x = window_sum.shape
        y_low = np.asarray(y_rows)[
            first_window_row:first_window_row + n_y
        ]
        x_low, y_low = np.meshgrid(xi[:n_x], y_low)

        return pd.DataFrame({
            "x_low": x_low.ravel(),
            "x_high": (x_low + interval).ravel(),
            "y_low": y_low.ravel(),
            "y_high": (y_low + interval).ravel(),
            "probability": window_sum.ravel(),
        })


    def _calculate_probability_grid(self, kde, x=None, y=None):
        """Calculate the complete probability grid in memory.

        Uses the FFT evaluation when the KDE's data (x, y) are given and lie on the unit grid,
        otherwise evaluates the KDE directly at every grid point.
        """
        xi = np.arange(-self.interval, self.x_max + self.interval, self.resolution)
        yi = np.arange(-self.interval, self.y_max + self.interval, self.resolution)

        density = None
        if x is not None and y is not None:
            density = _evaluate_density_on_unit_grid(kde, x, y, xi, yi)
        if density is None:
            density = _evaluate_probability_rows(kde, xi, yi)

        return self._probability_dataframe(
            density=density,
            y_rows=yi,
            xi=xi,
            interval=self.interval,
            resolution=self.resolution,
        )


    def _create_output(self, ds, n_events=None, block_size=64):
        """Create the BloomProbability output schema."""
        ds.createDimension("event", n_events)

        output_vars = {}

        for column in OUTPUT_COLS:
            output_vars[column] = ds.createVariable(
                column,
                "f8",
                ("event",),
                zlib=True,
                complevel=4,
                chunksizes=(
                    (min(block_size, n_events),)
                    if n_events not in (None, 0)
                    else None
                ),
            )

        ds.lake_id = str(self.lakeID)
        ds.version = str(self.version)
        ds.variable = str(self.variable)
        ds.metric_name = self.metric_name

        return output_vars

    def write_bloom_region_csv(self, region_df):
        """
        Write bloom region statistics to a CSV with metadata stored
        in commented header lines.

        Parameters
        ----------
        region_df : pandas.DataFrame
            Region summary table. Typically contains columns such as:
            region_id, area_cells, centroid_x, centroid_y.
        """
        region_dir = f.construct_recurring_bloom_dirpath(self.out_folder, self.variable)
        os.makedirs(region_dir, exist_ok=True)

        region_fp = region_dir / f.construct_recurring_bloom_filename(self.lakeID)

        region_df = region_df.assign(
            lake_id=self.lakeID,
            variable=self.variable,
            version=self.version,
            qa_value=(
                "all"
                if self.qa_value is None
                else "qa" + "".join(map(str, sorted(self.qa_value)))
            ),
            start_year=self.start_year,
            end_year=self.end_year,
            bloom_prob_threshold=self.bloom_prob_threshold,
            interval=self.interval,
            resolution=self.resolution,
            timestamp=pd.Timestamp.now(),
        )

        region_df.to_csv(
            region_fp,
            mode="a",
            header=not region_fp.exists(),
            index=False,
        )

        return region_fp
    

    def write_output(self):
        """Write the complete in-memory result."""
        if not hasattr(self, "bloom_prob_df"):
            raise ValueError("calculate() must be called before write_output().")

        with netCDF4.Dataset(self.save_fp, "w") as ds:
            output_vars = self._create_output(
                ds,
                n_events=len(self.bloom_prob_df),
            )

            for column, variable in output_vars.items():
                variable[:] = self.bloom_prob_df[column].to_numpy()

            ds.start_year = self.result_start_year
            ds.end_year = self.result_end_year
            ds.qa_value = (
                ""
                if self.result_qa is None
                else ",".join(map(str, sorted(self.result_qa)))
            )
            ds.bloom_count, region_df = f.count_probability_regions(
                self.bloom_prob_df,
                threshold=self.bloom_prob_threshold,
            )

            ds.bloom_prob_threshold = float(self.bloom_prob_threshold)
        self.write_bloom_region_csv(region_df)
        print('Used write_output for calcution. Bloom values should be saved.')

    def calculate_and_write_chunked(self, block_size=64):
        """Calculate the probability grid and write it.

        The density grid is small (772 x 442 for the defaults) and the FFT evaluation needs the
        whole grid at once, so this computes in memory and writes once. Writes nothing when there
        are too few blooms to fit a KDE.
        """
        self.calculate()
        if self.bloom_prob_df.empty:
            return None
        self.write_output()
        return self.save_fp


    def read_full_cache(self, file_path):
        """Read a bloom-probability cache and return its data and filename metadata."""
        return f.read_bloom_probability_with_metadata(file_path)


    def _fit_bloom_kde(self):
        """
        Load/filter cached bloom events and fit a 2D gaussian_kde on
        (green-up advance DOY, green-down onset DOY).

        Blooms are paired using all events, then kept when the peak's year is within
        [self.start_year, self.end_year] and (if qa_value is set) its QA flag is in qa_value.

        Returns
        -------
        tuple or None
            (kde, qa_filtered_set, x, y) where x, y are the integer DOYs the KDE was fitted on,
            or None if there isn't enough data to fit a KDE.
        """
        assembly_df = BloomAssemble.read_cached_metric(fp=self.bloom_assembly_fp)
        paired_df = pair_bloom_events(assembly_df)

        peak_year = paired_df.index.astype(int)
        paired_df = paired_df[(peak_year >= self.start_year) & (peak_year <= self.end_year)]

        qa_filtered_set = None
        if self.qa_value is not None:
            paired_df = paired_df[paired_df['qa_column'].isin(self.qa_value)]
            qa_filtered_set = self.qa_value
        print("Number of blooms considered:",paired_df.shape[0])

        if len(paired_df) < 2:
            warnings.warn("Not enough data to plot kde")
            return None

        x = np.round((paired_df["prev_var1_time"] % 1) * 1000).astype(int).to_numpy(copy=True)
        y = np.round((paired_df["next_var2_time"] % 1) * 1000).astype(int).to_numpy(copy=True)
        y[y < x] += 365
        try:
            kde = gaussian_kde(np.vstack([x, y]))
        except np.linalg.LinAlgError:
            # too few / too degenerate (collinear or duplicate) points for a 2D KDE -
            # e.g. can happen with a restrictive qa_value filter that leaves very few events
            warnings.warn(f"Not enough distinct {self.variable} events to plot KDE for lake ID {self.lakeID}.")
            return None

        return kde, qa_filtered_set, x, y

if __name__ == "__main__":
    test_bloom = BloomProb(lakeID = 3500,
                               out_folder = "C:/Users/schelian/cci-cyano-production/data/v3.0",
                               variable = 'chla',
                               version = '3.0',
                               qa_value = None)
    test_bloom.build_path()
    print(test_bloom.read_input())
    test_bloom.calculate_and_write_chunked()


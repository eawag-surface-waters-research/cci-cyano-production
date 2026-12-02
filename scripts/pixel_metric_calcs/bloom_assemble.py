import os
import sys
sys.path.append(os.path.abspath('../'))
sys.path.append(os.path.abspath('./scripts/'))
from pathlib import Path
import netCDF4
import numpy as np
import pandas as pd
import functions as f
from pixel_metric_calcs.base import PixelCalcBase, read_record_variable

REQ_COLS = ["primary", "qa_column", "secondary", "i", "j", "year.DOY"]


DTYPES = {
    "primary": "i1",
    "secondary": "i1",
    "i": "i4",
    "j": "i4",
    "qa_column": "f8",
    "year.DOY": "f8",
}


class BloomAssemble(PixelCalcBase):
    """Everything here used to be called 'KDE calculations'.
    If you run into a 'KDE' reference somewhere,
    it is (likely) related to bloom assembly."""
    def __init__(self, *args, **kwargs):

        kwargs = kwargs | {'metric_name': "bloom_assembly"}
        super().__init__(*args, **kwargs)

    def build_path(self):
        """Return the bloom cache directory and file path."""
        out_dir = os.path.join(
            self.out_folder,
            "calculated_values",
            "bloom_assembly_data",
            self.variable,
        )
        os.makedirs(out_dir, exist_ok=True)

        filename = f"ID{self.lakeID}_bloom_assembly.nc"
        self.save_fp = os.path.join(out_dir, filename)

    def read_input(self):
        """Resolve the source files used to calculate bloom events."""
        self.p_path = Path(self.p_path).resolve()

        if not self.p_path.is_file():
            raise FileNotFoundError(f"Phenology file not found: {self.p_path}")

        return self.p_path


    def calculate(
        self,
        primary_vars=None,
        secondary_vars=None,
        qa_var="pks",
    ):
        """Collect bloom events for all valid pixels."""
        self.bloom_assembly_df = self.assemble_bloom_data(
            primary_vars=primary_vars,
            secondary_vars=secondary_vars,
            qa_var=qa_var,
        )
        return self.bloom_assembly_df


    def _create_output(self, ds, n_events=None, block_size=1000):
        """
        Create bloom event output schema.

        Parameters
        ----------
        ds : netCDF4.Dataset
            Open output dataset.
        n_events : int or None
            Number of events. Use None for unlimited dimension.
        block_size : int
            Chunk size along event dimension.
        """

        ds.createDimension("event", n_events)

        output_vars = {}

        for column in REQ_COLS:

            chunksizes = None
            if n_events != 0:
                chunksizes = (block_size,)

            output_vars[column] = ds.createVariable(
                column,
                DTYPES[column],
                ("event",),
                zlib=True,
                complevel=4,
                chunksizes=chunksizes,
            )

        ds.lake_id = str(self.lakeID)
        ds.version = str(self.version)
        ds.variable = str(self.variable)
        ds.metric_name = self.metric_name

        return output_vars


    def write_output(self):
        """Write calculated bloom events to the cache."""
        if not hasattr(self, "bloom_assembly_df") or self.bloom_assembly_df is None:
            raise ValueError("No bloom data available to write.")

        with netCDF4.Dataset(self.save_fp, "w") as ds:
            output_vars = self._create_output(ds,
                                              n_events=len(self.bloom_assembly_df),
                                              block_size=max(1, len(self.bloom_assembly_df)))

            for column in REQ_COLS:
                output_vars[column][:] = (
                    self.bloom_assembly_df[column].to_numpy()
                )

    def calculate_and_write_chunked(
        self,
        primary_vars=None,
        secondary_vars=None,
        qa_var="pks",
        pixel_block_size=20000,
        block_size = 1000
    ):
        """Calculate and write bloom events in blocks of pixels.

        The phenology variables are read once for all valid pixels (an (n_pixels, n_records) array
        per variable); only the event table is built block by block.
        """
        coords = np.asarray(self.valid_coords, dtype=int).reshape(-1, 2)
        records = self._load_pixel_records(coords, primary_vars, secondary_vars, qa_var)

        with netCDF4.Dataset(self.save_fp, "w") as ds:
            output_vars = self._create_output(
                ds,
                n_events = None,
                block_size = block_size
            )

            event_start = 0

            for start in range(0, len(coords), pixel_block_size):
                rows = slice(start, start + pixel_block_size)
                bloom_assembly_df = self._build_events(
                    coords[rows], {var: arr[rows] for var, arr in records.items()},
                    primary_vars, secondary_vars, qa_var,
                )

                if bloom_assembly_df.empty:
                    continue

                event_stop = event_start + len(bloom_assembly_df)

                for column in REQ_COLS:
                    output_vars[column][event_start:event_stop] = (
                        bloom_assembly_df[column].to_numpy()
                    )

                event_start = event_stop

    @staticmethod
    def read_cached_metric(fp=None):
        """Read cached bloom event data from NetCDF.
        Includes optional fp string for stand-alone usage."""
        with netCDF4.Dataset(fp, "r") as ds:
            required = set(REQ_COLS)
            missing = required.difference(ds.variables)

            if missing:
                raise ValueError(
                    f"Bloom cache {fp} is missing variables: "
                    f"{sorted(missing)}"
                )

            event_df = pd.DataFrame({col : np.asarray(ds.variables[col][:]) for col in required})
            return event_df[REQ_COLS]

    @staticmethod
    def _variable_names(primary_vars=None, secondary_vars=None, qa_var="pks"):
        """Resolve the event variables to their NetCDF names.

        Returns (primary names, secondary names, peak-time name or None, peak-QA name or None).
        """
        primary_vars = primary_vars if primary_vars is not None else ["green_up_advanced"]
        secondary_vars = secondary_vars if secondary_vars is not None else ["green_down_onset"]
        qa_parsed = f.parse_qa_var_from_str(qa_var)
        return (
            [f.coerce_varname_to_var_x(v) for v in primary_vars],
            [f.coerce_varname_to_var_x(v) for v in secondary_vars],
            f.coerce_varname_to_var_x(qa_parsed) if qa_parsed is not None else None,
            qa_parsed,
        )

    def _load_pixel_records(self, coords, primary_vars=None, secondary_vars=None, qa_var="pks"):
        """Read every needed phenology variable for the given pixels as {name: (n_pixels, n_records)}."""
        primary, secondary, peak_x, peak_qa = self._variable_names(primary_vars, secondary_vars, qa_var)
        names = set(primary) | set(secondary) | ({peak_x, peak_qa} - {None})
        ii, jj = coords[:, 0], coords[:, 1]
        with netCDF4.Dataset(self.p_path) as nc:
            return {name: read_record_variable(nc.variables[name])[ii, jj] for name in names}

    @classmethod
    def _build_events(cls, coords, records, primary_vars=None, secondary_vars=None, qa_var="pks"):
        """Build the long-format event table for a block of pixels.

        For each pixel: one row per green-up event (primary), per peak (with its QA flag) and per
        green-down event (secondary), dated as year + DOY/1000. Rows are ordered primary events,
        then peaks, then secondary events, each pixel-major and in record order.
        """
        primary, secondary, peak_x, peak_qa = cls._variable_names(primary_vars, secondary_vars, qa_var)
        ii, jj = coords[:, 0], coords[:, 1]

        def events(times, is_primary, is_secondary, qa=None):
            p, r = np.nonzero(~np.isnan(times))
            dt = pd.to_datetime(times[p, r], unit="s", utc=True)
            return pd.DataFrame({
                "year.DOY": dt.year + dt.day_of_year / 1000,
                "i": ii[p], "j": jj[p],
                "primary": is_primary,
                "qa_column": np.nan if qa is None else qa[p, r].astype(int),
                "secondary": is_secondary,
            })

        frames = [events(records[name], True, False) for name in primary]
        if peak_x is not None:
            frames.append(events(records[peak_x], False, False, qa=records[peak_qa]))
        frames += [events(records[name], False, True) for name in secondary]

        frames = [df for df in frames if not df.empty]
        if not frames:
            return pd.DataFrame(columns=REQ_COLS)
        return pd.concat(frames, ignore_index=True)[REQ_COLS]

    def assemble_bloom_data(self, primary_vars=None, secondary_vars=None, qa_var="pks", coords=None):
        """Collect bracketing and peak events lake-wide into a DataFrame.

        Parameters
        ----------
        primary_vars : list of str, optional
            Variables marking the start of a bloom bracket. Defaults to ['green_up_advanced'].
        secondary_vars : list of str, optional
            Variables marking the end of a bloom bracket. Defaults to ['green_down_onset'].
        qa_var : str, optional
            Short name for the peak QA variable. Defaults to 'pks'.
        coords : list of (i, j), optional
            Pixels to include. Defaults to all valid pixels.

        Returns
        -------
        pandas.DataFrame
            Columns: primary (bool), qa_column (float), secondary (bool), i, j, year.DOY
            (a float of the form year + DOY/1000, e.g. 2005.150 = year 2005, day-of-year 150).
            Row count equals the total number of events across all variables and pixels.
        """
        coords = np.asarray(self.valid_coords if coords is None else coords, dtype=int).reshape(-1, 2)
        records = self._load_pixel_records(coords, primary_vars, secondary_vars, qa_var)
        return self._build_events(coords, records, primary_vars, secondary_vars, qa_var)

if __name__ == "__main__":
    test_bloom = BloomAssemble(lakeID = 3500,
                               out_folder = "C:/Users/schelian/cci-cyano-production/data/v3.0",
                               variable = 'chla',
                               version = '3.0')
    test_bloom.build_path()
    test_bloom.read_input()
    calc_vals = test_bloom.calculate()
    print(type(calc_vals))
    print(calc_vals.describe())

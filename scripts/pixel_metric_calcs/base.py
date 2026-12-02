import os
from pathlib import Path
import logging
import netCDF4
import numpy as np
from abc import abstractmethod

import functions as f


def valid_index_pairs_blocked(e_path, time_block=256):
    """Return (row, col) pairs with more than one valid (non-fill, QA == 0) observation.

    Same result as functions.valid_index_pairs, but reads the extract cube in blocks of
    time steps so peak memory is one block rather than the whole cube (lake 2: 0.7 GB vs 9.5 GB).
    """
    with netCDF4.Dataset(e_path) as nc:
        values = nc.variables[getattr(nc, "variable")]
        qa = nc.variables[getattr(nc, "qa")]
        values.set_auto_mask(False)
        qa.set_auto_mask(False)
        counts = np.zeros(values.shape[1:], dtype=np.int32)
        for start in range(0, values.shape[0], time_block):
            stop = start + time_block
            counts += ((values[start:stop] != -9999) & (qa[start:stop] == 0)).sum(axis=0)
    return [tuple(int(x) for x in idx) for idx in np.argwhere(counts > 1)]


def read_record_variable(var):
    """Read a (lat, lon, record) phenology variable as a plain ndarray, filled values as NaN (float) or -1 (int).

    Reads one record plane at a time. Bulk reads (var[:] or var[i, :, :]) return misaligned data
    when the variable's stored extent is shorter than the shared unlimited 'record' dimension,
    which phenology.py produces whenever a variable has fewer records than the longest one.
    Plane reads match the per-pixel reads (var[i, j, :]) exactly and are ~100x faster, since the
    files are chunked one record plane per chunk.
    """
    fill = np.nan if var.dtype.kind == "f" else -1
    nrec = var.shape[2]
    out = np.empty(var.shape, dtype=var.dtype)
    for r in range(nrec):
        out[:, :, r] = np.ma.filled(var[:, :, r], fill)
    return out


class PixelCalcBase:
    def __init__(self, lakeID, out_folder, variable, version, metric_name, start_year=0, end_year=9999,
                 valid_coords=None, year_edges=None, n_workers=1):
        """
        valid_coords, year_edges : optional precomputed values (postprocess computes them once per lake
            and shares them between stages). Computed from the extract file when not given.
        n_workers : number of worker processes for stages that use multiprocessing.
        """
        self.out_folder = out_folder
        self.e_path = os.path.join(out_folder, "extract", variable, f"{lakeID}.nc")
        self.p_path = os.path.join(out_folder, "phenology", variable, f"{lakeID}.nc")
        self.version = version
        self.variable = variable
        self.lakeID = lakeID
        self.metric_name = metric_name
        self.n_workers = max(1, int(n_workers))
        data_start, data_end = year_edges if year_edges is not None else f.get_year_edges(self.e_path)
        self.start_year = max(data_start, start_year)
        self.end_year = min(data_end, end_year)
        self._valid_coords = valid_coords

    @property
    def valid_coords(self):
        """Valid pixel (row, col) pairs, computed lazily so skipped stages don't scan the extract cube."""
        if self._valid_coords is None:
            self._valid_coords = valid_index_pairs_blocked(self.e_path)
        return self._valid_coords

    def build_path(self):
        pass

    def read_input(self):
        pass

    @abstractmethod
    def calculate(self):
        pass

    @abstractmethod
    def write_output(self):
        pass

    def calculate_and_write_chunked(self, block_size=64):
        pass

    def open_cached_metric(self):
        pass

    def run(self):
        self.build_path()
        self.read_input()
        self.calculate()
        self.write_output()

    def run_chunked(self, block_size=64, overwrite=False):
        """Run the chunked calculation and writing workflow.

        Output is written to '<save_fp>.tmp' and renamed on success, so an interrupted run never
        leaves a partial file that later runs would mistake for a finished one.
        """
        self.build_path()

        if os.path.isfile(self.save_fp) and not overwrite:
            logging.info(f"{self.metric_name}: file {Path(self.save_fp).name} already exists")
            return
        self.read_input()

        final_fp = self.save_fp
        tmp_fp = f"{final_fp}.tmp"
        self.save_fp = tmp_fp
        try:
            self.calculate_and_write_chunked(block_size=block_size)
        except BaseException:
            if os.path.exists(tmp_fp):
                os.remove(tmp_fp)
            raise
        finally:
            self.save_fp = final_fp
        if os.path.exists(tmp_fp):
            os.replace(tmp_fp, final_fp)

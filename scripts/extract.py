# -*- coding: utf-8 -*-
import os
import time
import math
import netCDF4
import logging
import traceback
import numpy as np
import xarray as xr
from rasterio import features, transform
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm


def _output_paths(parameters, lake_id):
    folder = os.path.join(parameters["out_folder"], "extract", parameters["variable"])
    return os.path.join(folder, "{}.nc".format(lake_id)), os.path.join(folder, "{}_tmp.nc".format(lake_id))


def _read_grid(files):
    with xr.open_dataset(files[0]) as ds:
        return ds["lat"].values, ds["lon"].values


def _lake_window(lake, lat, lon):
    """Compute a lake's sub-grid window and raster mask on the global grid.

    Returns (lat_indices, lon_indices, lat_sub, lon_sub, mask), or None if the
    lake's bounding box contains no grid cell centres.
    """
    geom = lake.geometry
    minx, miny, maxx, maxy = geom.bounds
    lat_mask = (lat >= miny) & (lat <= maxy)
    lon_mask = (lon >= minx) & (lon <= maxx)

    lat_indices = np.where(lat_mask)[0]
    lon_indices = np.where(lon_mask)[0]
    if lat_indices.size == 0 or lon_indices.size == 0:
        return None

    lat_sub = lat[lat_mask]
    lon_sub = lon[lon_mask]
    lon_sub_grid, lat_sub_grid = np.meshgrid(lon_sub, lat_sub)

    if lat_sub.shape[0] == 1 and lon_sub.shape[0] == 1:
        mask = np.array([[True]])
    else:
        t = transform.from_bounds(
            west=lon_sub_grid.min(), east=lon_sub_grid.max(),
            south=lat_sub_grid.min(), north=lat_sub_grid.max(),
            width=lon_sub_grid.shape[1], height=lat_sub_grid.shape[0]
        )
        rasterized = features.rasterize(
            [(geom, 1)],
            out_shape=lon_sub_grid.shape,
            transform=t,
            fill=0,
            all_touched=True,
            dtype="uint8"
        ).astype(bool)
        mask = np.flipud(rasterized) if lat_sub[0] < lat_sub[-1] else rasterized
    return lat_indices, lon_indices, lat_sub, lon_sub, mask


def _create_output(path, parameters, lat_sub, lon_sub):
    """Create an extraction output file. Returns (dataset, time_var, data_var, qa_var, summary_var)."""
    out_nc = netCDF4.Dataset(path, "w", format="NETCDF4")
    out_nc.setncatts({
        'variable': parameters['variable'],
        'qa': parameters['qa'],
        'qa_filter': int(parameters['qa_filter']),
        "shapefile": parameters["shapefile"]
    })
    out_nc.createDimension("time", None)
    out_nc.createDimension("lat", lat_sub.shape[0])
    out_nc.createDimension("lon", lon_sub.shape[0])

    time_var = out_nc.createVariable("time", "f4", ("time",))
    lat_var = out_nc.createVariable("lat", "f4", ("lat",))
    lon_var = out_nc.createVariable("lon", "f4", ("lon",))
    data_var = out_nc.createVariable(parameters["variable"], "f4", ("time", "lat", "lon"), fill_value=-9999, zlib=True, complevel=4, shuffle=True)
    qa_var = out_nc.createVariable(parameters["qa"], "i1", ("time", "lat", "lon"), fill_value=0, zlib=True, complevel=4, shuffle=True)
    qa_var.long_name = "Quality Assessment Flag"
    qa_var.description = "Data quality indicator: 0 = Good, 1 = Fair, 2 = Poor, 3 = No data"
    summary_var = out_nc.createVariable("summary", "f4", ("lat", "lon"), zlib=True, complevel=4, shuffle=True)
    summary_var.description = "Number of valid values per pixel over the full timeseries"

    lat_var[:] = lat_sub
    lon_var[:] = lon_sub
    return out_nc, time_var, data_var, qa_var, summary_var


def _read_slice(nc, lat_indices, lon_indices, mask, variable, qa):
    """Read and mask one lake window from an open satellite file.

    Returns (data_slice, qa_slice) with NaN in data_slice at invalid positions,
    or None if all pixels are masked.
    """
    lat_s = slice(lat_indices[0], lat_indices[-1] + 1)
    lon_s = slice(lon_indices[0], lon_indices[-1] + 1)
    data_slice = np.array(nc.variables[variable][0, lat_s, lon_s])
    data_slice[data_slice > 10e6] = np.nan
    data_slice[~mask] = np.nan
    nan_mask = np.isnan(data_slice)
    if np.all(nan_mask):
        return None
    qa_slice = np.array(nc.variables[qa][0, lat_s, lon_s])
    qa_slice[qa_slice > 10e6] = 3
    qa_slice[nan_mask] = 3
    return data_slice, qa_slice


def _write_step(out, index, summary, timestamp, data_slice, qa_slice):
    """Write one timestep to an open output. Returns the updated summary."""
    _, time_var, data_var, qa_var, _ = out
    nan_mask = np.isnan(data_slice)
    summary = summary + (~nan_mask).astype(int)
    data_slice[nan_mask] = -9999
    data_var[index, :, :] = data_slice
    qa_var[index, :, :] = qa_slice
    time_var[index] = timestamp
    return summary


def extract(lake, parameters, files, threads=1):
    """Extract a lake's time series from satellite NetCDF files.

    Parameters
    ----------
    lake : dict or GeoDataFrame row
        Lake metadata containing at minimum 'id' and 'geometry'.
    parameters : dict
        Parameters dict with keys: out_folder, variable, qa, images.
    files : list of str
        Sorted list of satellite NetCDF file paths.
    threads : int
        Number of parallel workers for reading files.  When > 1 all files are
        read in parallel and results are sorted by file order before writing.
    """
    try:
        start = time.time()
        logging.info(f"Starting extraction for {lake['id']}")
        output_path, output_temp = _output_paths(parameters, lake["id"])
        os.makedirs(os.path.dirname(output_path), exist_ok=True)

        if os.path.isfile(output_path):
            logging.info(f"File {lake['id']}.nc already exists")
            return
        if os.path.isfile(output_temp):
            os.remove(output_temp)

        lat, lon = _read_grid(files)
        window = _lake_window(lake, lat, lon)
        if window is None:
            logging.warning(f"Lake {lake['id']} bounding box contains no grid cell centres "
                            f"(lake smaller than grid cell), skipping")
            return
        lat_indices, lon_indices, lat_sub, lon_sub, mask = window

        summary = np.zeros_like(mask, dtype=int)
        out = _create_output(output_temp, parameters, lat_sub, lon_sub)
        try:
            index = 0
            if threads > 1:
                with ProcessPoolExecutor(max_workers=threads) as executor:
                    futures = {executor.submit(read_file, file, lat_indices, lon_indices, mask,
                                               parameters["variable"], parameters["qa"]): i
                               for i, file in enumerate(files)}
                    results = {}
                    for future in tqdm(as_completed(futures), total=len(futures), desc=str(lake['id']), unit='file'):
                        results[futures[future]] = future.result()

                for file_idx in sorted(results):
                    result = results[file_idx]
                    if result is not None:
                        timestamp, data_slice, qa_slice = result
                        summary = _write_step(out, index, summary, timestamp, data_slice, qa_slice)
                        index += 1
            else:
                for file in tqdm(files, desc=str(lake['id']), unit='file'):
                    with netCDF4.Dataset(file) as nc:
                        result = _read_slice(nc, lat_indices, lon_indices, mask,
                                             parameters["variable"], parameters["qa"])
                        if result is not None:
                            data_slice, qa_slice = result
                            summary = _write_step(out, index, summary, int(nc.variables["time"][0]),
                                                  data_slice, qa_slice)
                            index += 1

            out[4][:] = summary
        finally:
            out[0].close()

        os.rename(output_temp, output_path)
        elapsed = time.time() - start
        logging.info(f"Completed extraction for {lake['id']} in {elapsed:.2f} seconds.")
        return output_path
    except Exception as e:
        logging.error(e)
        raise


def read_file(file, lat_indices, lon_indices, mask, variable, qa):
    """Read and mask a single satellite file.

    Defined at module level so it can be pickled by ProcessPoolExecutor.

    Returns
    -------
    tuple or None
        (timestamp, data_slice, qa_slice) where data_slice has NaN at invalid
        positions (outside lake or out-of-range), or None if all pixels are
        masked.  The caller is responsible for the -9999 substitution.
    """
    with netCDF4.Dataset(file) as nc:
        result = _read_slice(nc, lat_indices, lon_indices, mask, variable, qa)
        if result is None:
            return None
        return int(nc.variables["time"][0]), result[0], result[1]


# ---------------------------------------------------------------------------
# Grouped extraction: open each satellite file once per group of lakes
# ---------------------------------------------------------------------------

def extract_many(lakes, parameters, files, threads=1, group_size=50, progress_every=500):
    """Extract many lakes, opening each satellite file once per group of lakes.

    The per-lake `extract` re-opens every satellite file for every lake, so for
    small lakes the run time is dominated by file opens.  Here lakes are sorted
    spatially, split into groups of `group_size`, and each group is processed by
    one worker that loops over the files once and slices every lake in the group
    from the open file.  Output files are identical to `extract`.

    If a run is interrupted, the lakes of unfinished groups are left as
    `_tmp.nc` files, which are removed and redone on the next run.

    Parameters
    ----------
    lakes : list of GeoDataFrame rows
    parameters : dict
    files : list of str
        Sorted list of satellite NetCDF file paths.
    threads : int
        Number of groups processed in parallel.
    group_size : int
        Number of lakes per group.  Larger groups mean fewer file opens but more
        work lost if a run is interrupted.
    progress_every : int
        Log progress every N files within a group.

    Returns
    -------
    list of (lake_id, error)
        Lakes that failed.
    """
    out_dir = os.path.join(parameters["out_folder"], "extract", parameters["variable"])
    os.makedirs(out_dir, exist_ok=True)
    lat, lon = _read_grid(files)

    todo = []
    for lake in lakes:
        output_path, _ = _output_paths(parameters, lake["id"])
        if os.path.isfile(output_path):
            logging.info(f"File {lake['id']}.nc already exists")
            continue
        window = _lake_window(lake, lat, lon)
        if window is None:
            logging.warning(f"Lake {lake['id']} bounding box contains no grid cell centres "
                            f"(lake smaller than grid cell), skipping")
            continue
        todo.append((lake["id"], window))

    if not todo:
        logging.info("Grouped extraction: nothing to do")
        return []

    # Sort spatially (5 degree latitude bands, then longitude) so lakes in a group
    # are close together and share satellite file chunks.
    def _key(item):
        _, (_, _, lat_sub, lon_sub, _) = item
        return math.floor(float(lat_sub.mean()) / 5), float(lon_sub.mean())
    todo.sort(key=_key)

    groups = [todo[i:i + group_size] for i in range(0, len(todo), group_size)]
    logging.info(f"Grouped extraction: {len(todo)} lakes in {len(groups)} groups of up to "
                 f"{group_size}, {threads} in parallel, {len(files)} files per group")

    failures = []
    def _handle(group, result):
        _, err = result
        if err:
            failures.extend((lake_id, err) for lake_id, _ in group)

    if threads > 1:
        with ProcessPoolExecutor(max_workers=threads) as executor:
            futures = {executor.submit(_extract_group, group, parameters, files, gi, len(groups), progress_every): gi
                       for gi, group in enumerate(groups)}
            for future in tqdm(as_completed(futures), total=len(groups), desc="groups", unit="group"):
                group = groups[futures[future]]
                try:
                    result = future.result()
                except Exception as e:  # e.g. worker killed by OOM
                    result = (None, f"{type(e).__name__}: {e}")
                    logging.error(f"Group {futures[future] + 1} worker failed: {result[1]}")
                _handle(group, result)
    else:
        for gi, group in enumerate(groups):
            _handle(group, _extract_group(group, parameters, files, gi, len(groups), progress_every))

    return failures


def _extract_group(group, parameters, files, group_idx, n_groups, progress_every=500):
    """Extract one group of lakes in a single pass over the satellite files.

    Returns (n_completed, error) where error is None on success.  Defined at
    module level so it can be pickled by ProcessPoolExecutor.
    """
    label = f"Group {group_idx + 1}/{n_groups}"
    start = time.time()
    outputs = {}
    try:
        logging.info(f"{label}: starting {len(group)} lakes ({', '.join(str(i) for i, _ in group)})")
        for lake_id, (_, _, lat_sub, lon_sub, mask) in group:
            _, output_temp = _output_paths(parameters, lake_id)
            if os.path.isfile(output_temp):
                os.remove(output_temp)
            outputs[lake_id] = {
                "out": _create_output(output_temp, parameters, lat_sub, lon_sub),
                "index": 0,
                "summary": np.zeros_like(mask, dtype=int),
            }

        for i, file in enumerate(files):
            with netCDF4.Dataset(file) as nc:
                timestamp = None
                for lake_id, (lat_indices, lon_indices, _, _, mask) in group:
                    result = _read_slice(nc, lat_indices, lon_indices, mask,
                                         parameters["variable"], parameters["qa"])
                    if result is None:
                        continue
                    if timestamp is None:
                        timestamp = int(nc.variables["time"][0])
                    o = outputs[lake_id]
                    o["summary"] = _write_step(o["out"], o["index"], o["summary"], timestamp, *result)
                    o["index"] += 1
            if (i + 1) % progress_every == 0:
                elapsed = time.time() - start
                eta = elapsed / (i + 1) * (len(files) - i - 1)
                logging.info(f"{label}: {i + 1}/{len(files)} files, {elapsed / 60:.1f} min elapsed, "
                             f"~{eta / 60:.0f} min remaining")

        for lake_id, o in outputs.items():
            o["out"][4][:] = o["summary"]
            o["out"][0].close()
            output_path, output_temp = _output_paths(parameters, lake_id)
            os.rename(output_temp, output_path)
        outputs = {}
        logging.info(f"{label}: completed {len(group)} lakes in {(time.time() - start) / 60:.1f} min")
        return len(group), None
    except Exception as e:
        logging.error(f"{label} failed: {e}\n{traceback.format_exc()}")
        return 0, f"{type(e).__name__}: {e}"
    finally:
        for o in outputs.values():
            try:
                o["out"][0].close()
            except Exception:
                pass

# -*- coding: utf-8 -*-
"""Check that extracted lake files are complete and internally consistent.

For every lake selected by the arg file (its `lakes` list, or all lakes):
  - MISSING        no output file (and not a lake smaller than one grid cell)
  - TOO_SMALL      lake bbox contains no grid cell centre, so no file is expected
  - TMP_LEFT       a leftover `_tmp.nc` from an interrupted run (will be redone)
  - BAD            file exists but fails a check (details in the report)
  - EMPTY          file is valid but contains no timesteps
  - OK             all checks passed

Checks on each file:
  - opens, and every chunk of every variable can be read (detects truncation)
  - expected variables, attributes, and lat/lon matching the lake window on the image grid
  - time strictly increasing, no duplicates, no more timesteps than image files
  - data is -9999 or finite and < 1e7; QA flags are in 0..3; QA is 3 wherever data is -9999
  - every timestep has at least one valid pixel
  - `summary` equals the recomputed count of valid values per pixel
  - optionally (--verify-source N): for N random image files, re-reads the lake from
    the image and checks the output contains exactly that data (or no timestep if empty)

Usage (from the repo root):
    python scripts/check_extract.py -f v3_chla_extract_small -t 16
    python scripts/check_extract.py -f v3_chla_extract_large -t 4 --verify-source 10
    python scripts/check_extract.py -f v3_chla_extract_small --remove-bad   # delete BAD files so they are redone
"""
import os
import csv
import glob
import json
import random
import argparse
import traceback
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import netCDF4
import geopandas as gpd
from tqdm import tqdm

from functions import parse_args, verify_arg_file
from extract import _output_paths, _read_grid, _lake_window, _read_slice

TIME_BLOCK = 500  # timesteps read at a time, to bound memory for large lakes


def check_lake(lake_id, window, params, n_files, source_samples):
    """Return (lake_id, status, n_time, message)."""
    output_path, output_temp = _output_paths(params, lake_id)
    if not os.path.isfile(output_path):
        if window is None:
            return lake_id, "TOO_SMALL", 0, "bbox contains no grid cell centre"
        if os.path.isfile(output_temp):
            return lake_id, "TMP_LEFT", 0, "interrupted, only _tmp.nc present"
        return lake_id, "MISSING", 0, ""

    var, qa = params["variable"], params["qa"]
    problems = []
    try:
        with netCDF4.Dataset(output_path) as nc:
            nc.set_auto_mask(False)
            for name in ("time", "lat", "lon", var, qa, "summary"):
                if name not in nc.variables:
                    problems.append(f"missing variable {name}")
            if problems:
                return lake_id, "BAD", 0, "; ".join(problems)
            if nc.getncattr("variable") != var or nc.getncattr("qa") != qa:
                problems.append("variable/qa attributes do not match arg file")

            lat = nc["lat"][:]
            lon = nc["lon"][:]
            t = nc["time"][:]
            n_time = len(t)
            summary = nc["summary"][:]

            if window is not None:
                _, _, lat_sub, lon_sub, _ = window
                if lat.shape != lat_sub.shape or lon.shape != lon_sub.shape:
                    problems.append(f"grid shape {lat.shape + lon.shape} != expected {lat_sub.shape + lon_sub.shape}")
                elif not (np.allclose(lat, lat_sub.astype("f4")) and np.allclose(lon, lon_sub.astype("f4"))):
                    problems.append("lat/lon values do not match lake window")

            if n_time > n_files:
                problems.append(f"{n_time} timesteps but only {n_files} image files")
            if n_time > 1 and not np.all(np.diff(t) > 0):
                problems.append("time not strictly increasing (duplicates or out of order)")

            # Read all data block by block: catches truncated/corrupt chunks
            count = np.zeros(summary.shape, dtype=np.int64)
            empty_steps = 0
            bad_values = bad_qa = qa_mismatch = 0
            for s in range(0, n_time, TIME_BLOCK):
                d = nc[var][s:s + TIME_BLOCK]
                q = nc[qa][s:s + TIME_BLOCK]
                fill = d == -9999
                valid = ~fill
                bad_values += int(np.sum(valid & ~(np.isfinite(d) & (d < 1e7))))
                bad_qa += int(np.sum((q < 0) | (q > 3)))
                qa_mismatch += int(np.sum(fill & (q != 3)))
                count += valid.sum(axis=0)
                empty_steps += int(np.sum(~valid.reshape(valid.shape[0], -1).any(axis=1)))
            if bad_values:
                problems.append(f"{bad_values} invalid data values")
            if bad_qa:
                problems.append(f"{bad_qa} QA values outside 0..3")
            if qa_mismatch:
                problems.append(f"{qa_mismatch} fill pixels without QA=3")
            if empty_steps:
                problems.append(f"{empty_steps} timesteps with no valid pixels (unwritten records?)")
            if not np.array_equal(count, summary.astype(np.int64)):
                problems.append(f"summary mismatch ({int(np.sum(count != summary))} pixels)")

            # Spot-check against the source images
            if source_samples and window is not None:
                lat_idx, lon_idx, _, _, mask = window
                t32 = t.astype("f4")
                for file, ts in source_samples:
                    with netCDF4.Dataset(file) as src:
                        expected = _read_slice(src, lat_idx, lon_idx, mask, var, qa)
                    hits = np.where(t32 == np.float32(ts))[0]
                    if expected is None:
                        if hits.size:
                            problems.append(f"{os.path.basename(file)}: has no lake data but output has its timestep")
                        continue
                    if hits.size != 1:
                        problems.append(f"{os.path.basename(file)}: timestep missing from output")
                        continue
                    exp_d, exp_q = expected
                    exp_d = np.where(np.isnan(exp_d), -9999, exp_d).astype("f4")
                    if not (np.array_equal(nc[var][hits[0]], exp_d) and
                            np.array_equal(nc[qa][hits[0]], exp_q.astype("i1"))):
                        problems.append(f"{os.path.basename(file)}: values differ from source image")
    except Exception as e:
        return lake_id, "BAD", 0, f"cannot read file: {type(e).__name__}: {e}"

    if problems:
        return lake_id, "BAD", n_time, "; ".join(problems)
    if n_time == 0:
        return lake_id, "EMPTY", 0, "no timesteps with data"
    return lake_id, "OK", n_time, ""


def main(arg_file, threads, verify_source, remove_bad, seed):
    with open(arg_file) as f:
        params = parse_args(json.load(f))

    gdf = gpd.read_file(params["shapefile"])
    if params["lakes"]:
        gdf = gdf[gdf["id"].isin(params["lakes"])]
    lakes = [row for _, row in gdf.iterrows()]

    files = sorted(glob.glob(f"{params['images']}/**/*.nc", recursive=True))
    if files:
        lat, lon = _read_grid(files)
        windows = {lake["id"]: _lake_window(lake, lat, lon) for lake in lakes}
        print(f"Found {len(files)} image files; checking grids against them")
    else:
        windows = {lake["id"]: None for lake in lakes}
        print(f"WARNING: no image files under {params['images']} (drive not mounted?). "
              f"Grid and source checks are skipped, and lakes smaller than a cell will show as MISSING.")
        if verify_source:
            verify_source = 0

    source_samples = []
    if verify_source:
        random.seed(seed)
        for file in random.sample(files, min(verify_source, len(files))):
            with netCDF4.Dataset(file) as nc:
                source_samples.append((file, int(nc.variables["time"][0])))
        print(f"Spot-checking each lake against {len(source_samples)} random image files")

    n_files = len(files) if files else 10 ** 9
    results = []
    with ProcessPoolExecutor(max_workers=threads) as ex:
        futures = [ex.submit(check_lake, lake["id"], windows[lake["id"]], params, n_files, source_samples)
                   for lake in lakes]
        for fut in tqdm(as_completed(futures), total=len(futures), desc="checking", unit="lake"):
            try:
                results.append(fut.result())
            except Exception as e:
                results.append(("unknown", "BAD", 0, f"checker crashed: {e}\n{traceback.format_exc()}"))

    results.sort(key=lambda r: (r[1] != "BAD", r[1], str(r[0])))
    os.makedirs("logs", exist_ok=True)
    name = os.path.splitext(os.path.basename(arg_file))[0]
    report = os.path.join("logs", f"check_extract_{name}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv")
    with open(report, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["lake_id", "status", "n_time", "message"])
        w.writerows(results)

    counts = {}
    for r in results:
        counts[r[1]] = counts.get(r[1], 0) + 1
    print(f"\nChecked {len(results)} lakes:")
    for status in ("OK", "EMPTY", "TOO_SMALL", "MISSING", "TMP_LEFT", "BAD"):
        if counts.get(status):
            print(f"  {status:10s} {counts[status]}")
    for r in results:
        if r[1] == "BAD":
            print(f"  BAD {r[0]}: {r[3]}")
    print(f"Full report: {report}")

    if remove_bad:
        bad = [r[0] for r in results if r[1] == "BAD" and r[0] != "unknown"]
        for lake_id in bad:
            os.remove(_output_paths(params, lake_id)[0])
        print(f"Removed {len(bad)} BAD files; rerun extract to redo them")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check extracted lake files")
    parser.add_argument("--file", "-f", type=verify_arg_file, required=True, help="Argument file name in /args")
    parser.add_argument("--threads", "-t", type=int, default=8, help="Lakes checked in parallel")
    parser.add_argument("--verify-source", "-s", type=int, default=0,
                        help="Spot-check each lake against N random image files (needs the drive mounted)")
    parser.add_argument("--remove-bad", action="store_true", help="Delete files that fail checks so they are redone")
    parser.add_argument("--seed", type=int, default=0, help="Random seed for --verify-source")
    a = parser.parse_args()
    main(a.file, a.threads, a.verify_source, a.remove_bad, a.seed)

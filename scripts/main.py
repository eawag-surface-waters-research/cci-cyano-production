# -*- coding: utf-8 -*-
import os
import json
import glob
import argparse
import logging
import traceback
from pathlib import Path
from datetime import datetime, timezone
import geopandas as gpd
from concurrent.futures import ProcessPoolExecutor, as_completed

from functions import set_logging, verify_arg_file, parse_args, save_maps, save_pixel_plots, create_summary, save_comparison_plots, save_timing_plots, write_provenance, sanitize_filename
from extract import extract, extract_many
from phenology import phenology
from postprocess import postprocess


def _safe_run(func, lake, *args, **kwargs):
    """Run func for one lake, returning (lake_id, error) instead of raising."""
    try:
        func(lake, *args, **kwargs)
        return lake["id"], None
    except Exception as e:
        logging.error(f"Lake {lake['id']} failed in {func.__name__}: {e}\n{traceback.format_exc()}")
        return lake["id"], f"{type(e).__name__}: {e}"


def _run_step(func, lakes, step_args, step_kwargs, threads, parallel):
    """Run func over all lakes, continuing past failures. Returns list of (lake_id, error)."""
    failures = []
    if parallel == "pixels" or threads == 1:
        for lake in lakes:
            lake_id, err = _safe_run(func, lake, *step_args, **step_kwargs)
            if err:
                failures.append((lake_id, err))
    else:
        with ProcessPoolExecutor(max_workers=threads) as executor:
            futures = [executor.submit(_safe_run, func, lake, *step_args, **step_kwargs) for lake in lakes]
            for future in as_completed(futures):
                try:
                    lake_id, err = future.result()
                except Exception as e:  # e.g. worker killed by OOM
                    lake_id, err = "unknown", f"{type(e).__name__}: {e}"
                    logging.error(f"Worker process failed: {err}")
                if err:
                    failures.append((lake_id, err))
    return failures


def _write_failures(step, variable, failures):
    if not failures:
        logging.info(f"{step}: all lakes completed without errors")
        return
    os.makedirs("logs", exist_ok=True)
    path = os.path.join("logs", f"failed_lakes_{step}_{variable}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt")
    with open(path, "w") as f:
        for lake_id, err in failures:
            f.write(f"{lake_id}\t{err}\n")
    logging.warning(f"{step}: {len(failures)} lakes failed, see {path}")


def main(args, log=False, threads=1, parallel="lakes", batch_size=100, extract_mode="lake", group_size=50,
         args_file=None):
    set_logging(log)
    args = parse_args(args)
    run_id = datetime.now(timezone.utc).isoformat().replace(":", "-")

    logging.info("Reading lake shapefile from: {}".format(args["shapefile"]))
    gdf = gpd.read_file(args["shapefile"])
    # Explicit identity checks so start_index=0 is honoured (0 == False in Python)
    is_set = lambda v: v is not False and v is not None
    if is_set(args["start_index"]) and is_set(args["end_index"]):
        gdf = gdf.iloc[args["start_index"]:args["end_index"]]
    elif args["lakes"]:
        gdf = gdf[gdf['id'].isin(args["lakes"])]

    files = glob.glob(f"{args['images']}/**/*.nc", recursive=True)
    files.sort()
    if args["extract"]:
        if not files:
            logging.error(f"No .nc files found under {args['images']} - is the drive mounted? Aborting.")
            raise SystemExit(1)
        logging.info(f"Found {len(files)} image files")

    lakes = [row for _, row in gdf.iterrows()]
    logging.info(f"Processing {len(lakes)} lakes")
    lake_ids = [int(lake["id"]) for lake in lakes]
    lake_threads = threads if parallel == "pixels" else 1

    if args["extract"]:
        logging.info("Extracting {} from {}".format(args["variable"], args["images"]))
        if extract_mode == "grouped":
            failures = extract_many(lakes, args, files, threads=threads, group_size=group_size)
        else:
            failures = _run_step(extract, lakes, (args, files), {"threads": lake_threads}, threads, parallel)
        _write_failures("extract", args["variable"], failures)
        if args["provenance"]:
            write_provenance(args["out_folder"], "extract", args, args_file=args_file,
                             extra={"lakes": lake_ids, "threads": threads, "parallel": parallel,
                                    "extract_mode": extract_mode, "group_size": group_size}, run_id=run_id)
    else:
        logging.info("Skipping extraction step.")

    if args["phenology"]:
        logging.info("Calculating pixelwise phenology metrics")
        failures = _run_step(phenology, lakes, (args,), {"threads": lake_threads, "batch_size": batch_size},
                             threads, parallel)
        _write_failures("phenology", args["variable"], failures)
        if args["provenance"]:
            write_provenance(args["out_folder"], "phenology", args, args_file=args_file,
                             extra={"lakes": lake_ids, "threads": threads,
                                    "parallel": parallel, "batch_size": batch_size}, run_id=run_id)
    else:
        logging.info("Skipping phenology step.")

    if args["postprocess"]:
        logging.info("Postprocessing fit metrics and bloom probabilities.")
        failures = _run_step(postprocess, lakes, (args,), {"threads": lake_threads, "batch_size": batch_size},
                             threads, parallel)
        _write_failures("postprocess", args["variable"], failures)
        if args["provenance"]:
            write_provenance(args["out_folder"], "postprocess", args, args_file=args_file,
                             extra={"lakes": lake_ids, "threads": threads,
                                    "parallel": parallel, "batch_size": batch_size}, run_id=run_id)
    else:
        logging.info("Skipping postprocessing step.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Parse data from satellite images')
    parser.add_argument('--file', '-f', type=verify_arg_file, help='Name of the argument file in /args')
    parser.add_argument('--logs', '-l', help="Write logs to file", action='store_true')
    parser.add_argument('--threads', '-t', help="Number of threads", default=1)
    parser.add_argument('--parallel', '-p', help="Run parallelisation on lakes or pixels", choices=['lakes', 'pixels'], default='lakes')
    parser.add_argument('--batch-size', '-b', help="Number of pixels per batch for phenology I/O", type=int, default=100)
    parser.add_argument('--extract-mode', '-e', choices=['lake', 'grouped'], default='lake',
                        help="lake: one lake at a time (default). grouped: open each image file once per group "
                             "of lakes - much faster for many small lakes. In grouped mode -t is the number of "
                             "groups run in parallel and -p is ignored for extraction.")
    parser.add_argument('--group-size', '-g', type=int, default=50, help="Lakes per group in grouped extract mode")
    args = parser.parse_args()
    with open(args.file) as f:
        file_args = json.load(f)
    main(file_args, log=args.logs, threads=int(args.threads), parallel=args.parallel, batch_size=args.batch_size,
         extract_mode=args.extract_mode, group_size=args.group_size,
         args_file=os.path.splitext(os.path.basename(args.file))[0])

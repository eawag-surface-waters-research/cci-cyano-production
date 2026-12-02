import argparse
import numpy as np
import logging
import os

from pathlib import Path
import functions as f
from pixel_metric_calcs.base import valid_index_pairs_blocked
from pixel_metric_calcs.fit_metrics import FitMetric
from pixel_metric_calcs.bloom_assemble import BloomAssemble
from pixel_metric_calcs.bloom_prob import BloomProb
from pixel_metric_calcs.spatial_agg import SpatialAgg

def postprocess(lake, p, threads = 1, batch_size=100):
    """Run the postprocessing stages for one lake.

    threads : number of worker processes used inside a stage (only FitMetric parallelises).
        main.py passes threads > 1 here only with --parallel pixels; with --parallel lakes
        each lake runs single-process, so lake-level and stage-level pools don't multiply.
    batch_size : unused, kept for a uniform signature with the other steps.
    """

    # Path handling
    out_folder = Path(p["out_folder"])
    e_path = out_folder / "extract" / p["variable"] / f"{lake['id']}.nc"
    p_path = out_folder / "phenology" / p["variable"] / f"{lake['id']}.nc"
    if not os.path.isfile(e_path) or not os.path.isfile(p_path):
        logging.warning(f"Skipping lake {lake['id']}: extract or phenology file missing")
        return
    version_str = Path(p['out_folder']).name.removeprefix('v')
    logging.info(f"Postprocessing lake {lake['id']}")

    # Inputs shared by every stage, computed once per lake (each scans the extract cube).
    valid_coords = valid_index_pairs_blocked(e_path)
    year_edges = f.get_year_edges(e_path)
    logging.info(f"Computed valid pixels for lake {lake['id']} ({len(valid_coords)} pixels)")

    # Collect kwargs to pass to each subclass.
    calc_kwargs = {
        'lakeID' : lake['id'],
        'out_folder' : p['out_folder'],
        'variable' : p['variable'],
        'version' : version_str,
        'valid_coords' : valid_coords,
        'year_edges' : year_edges,
        'n_workers' : threads,
    }

    # kde_qa = None means a single all-QA-levels bloom probability (see parse_args).
    kde_qa = p['kde_qa'] if p['kde_qa'] is not None else [None]

    # Postprocessing components
    if p['aggregation']:
        SpatialAgg(**calc_kwargs).run_chunked()
        logging.info(f"Completed aggregation for lake {lake['id']}")
    else:
        logging.info(f"Skipping aggregation for lake {lake['id']}")

    BloomAssemble(**calc_kwargs).run_chunked()
    logging.info(f"Completed bloom assembly for lake {lake['id']}")

    for start_year, end_year in p["time_splits"]:
        split_kwargs = {**calc_kwargs, "start_year": start_year, "end_year": end_year}

        FitMetric(**split_kwargs).run_chunked()
        logging.info(f"Completed fit metrics for lake {lake['id']} for years {start_year}-{end_year}")

        for qa_spec in kde_qa:
            BloomProb(**split_kwargs,bloom_prob_threshold=p['recurring_bloom_prob_threshold'],qa_value = qa_spec).run_chunked(overwrite=True)
            logging.info(f"Completed bloom probability for lake {lake['id']} for years {start_year}-{end_year} and QA {qa_spec}")

    logging.info(f"Postprocessing lake {lake['id']} complete")

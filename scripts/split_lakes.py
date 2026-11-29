# -*- coding: utf-8 -*-
"""Split all lakes in a shapefile into small and large groups by bounding-box area
and write extract/phenology arg files for each group.

Small lakes are best run with `-p lakes` (many lakes in parallel), large lakes with
`-p pixels` (one lake at a time, parallel within the lake).

Example:
    python scripts/split_lakes.py -f v3_chla --threshold 1
writes args/v3_chla_extract_small.json, args/v3_chla_extract_large.json,
       args/v3_chla_pheno_small.json,   args/v3_chla_pheno_large.json
"""
import os
import json
import argparse
import geopandas as gpd

from functions import verify_arg_file


def main(arg_file, threshold):
    with open(arg_file) as f:
        base = json.load(f)

    gdf = gpd.read_file(base["shapefile"])
    bounds = gdf.geometry.bounds
    area = (bounds["maxx"] - bounds["minx"]) * (bounds["maxy"] - bounds["miny"])

    groups = {
        "small": [int(i) for i in gdf.loc[area < threshold, "id"]],
        "large": [int(i) for i in gdf.loc[area >= threshold, "id"]],
    }

    name = os.path.splitext(os.path.basename(arg_file))[0]
    out_dir = os.path.dirname(arg_file)
    for size, ids in groups.items():
        for step in ("extract", "pheno"):
            args = {k: v for k, v in base.items() if k not in ("lakes", "start_index", "end_index")}
            args["lakes"] = ids
            args["extract"] = step == "extract"
            args["phenology"] = step == "pheno"
            path = os.path.join(out_dir, f"{name}_{step}_{size}.json")
            with open(path, "w") as f:
                json.dump(args, f, indent=2)
            print(f"Wrote {path} ({len(ids)} lakes)")

    print(f"Small lakes (bbox < {threshold} deg2): {len(groups['small'])}, "
          f"total bbox area {area[area < threshold].sum():.1f} deg2")
    print(f"Large lakes (bbox >= {threshold} deg2): {len(groups['large'])}, "
          f"total bbox area {area[area >= threshold].sum():.1f} deg2")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Split lakes into small/large arg files by bbox area")
    parser.add_argument("--file", "-f", type=verify_arg_file, required=True, help="Base argument file name in /args")
    parser.add_argument("--threshold", type=float, default=1.0, help="Bbox area threshold in deg2 (default 1)")
    a = parser.parse_args()
    main(a.file, a.threshold)

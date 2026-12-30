"""
Uncertainty of the regional mean SHmax with spatially clustered records.

Uses the A-C exports included in outputs/, so it runs without the WSM download. The same
function is called by run_analysis.py.

Usage:
    python spatial_uncertainty.py
"""

from __future__ import annotations

import pandas as pd

from src.data_processing import OUTPUT_DIR, PROCESSED_DIR
from src.orientation_stats import (bootstrap_axial_mean_ci, gridded_axial_means,
                                   orientation_similarity_by_distance, spatial_block_bootstrap)

BLOCKS_KM = (50, 100, 200, 300)
DISTANCES_KM = (0, 10, 25, 50, 100, 200, 300, 500, 900)


def write_tables(central_europe: pd.DataFrame, germany: pd.DataFrame) -> pd.DataFrame:
    """Write the block-bootstrap, distance and grid-cell tables to data/processed/."""
    rows = []
    for name, d in (("Central Europe A-C", central_europe), ("Germany A-C", germany)):
        lo, hi = bootstrap_axial_mean_ci(d["AZI"])
        rows.append({"region": name, "method": "independent records", "n_blocks": len(d),
                     "ci95_low": lo, "ci95_high": hi, "ci95_width": (hi - lo) % 180})
        for km in BLOCKS_KM:
            b = spatial_block_bootstrap(d["AZI"], d["LON"], d["LAT"], km)
            rows.append({"region": name, "method": f"{km} km blocks",
                         **{k: b[k] for k in ("n_blocks", "ci95_low", "ci95_high", "ci95_width",
                                              "R_low", "R_high")}})
    table = pd.DataFrame(rows)
    table.round(2).to_csv(PROCESSED_DIR / "spatial_block_bootstrap.csv", index=False)
    orientation_similarity_by_distance(
        central_europe["AZI"], central_europe["LON"], central_europe["LAT"], DISTANCES_KM
    ).round(3).to_csv(PROCESSED_DIR / "orientation_similarity_by_distance.csv", index=False)
    gridded_axial_means(central_europe).round(3).to_csv(
        PROCESSED_DIR / "gridded_mean_shmax_1deg_AC.csv", index=False)
    return table


if __name__ == "__main__":
    ce = pd.read_csv(OUTPUT_DIR / "wsm_central_europe_AC.csv", low_memory=False)
    de = pd.read_csv(OUTPUT_DIR / "wsm_germany_AC.csv", low_memory=False)
    print(write_tables(ce, de).round(1).to_string(index=False))

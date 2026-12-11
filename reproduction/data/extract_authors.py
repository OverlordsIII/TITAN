"""Per-run reference data from the authors' replication files (released December 2026).

Input: a clone of https://github.com/alyson-singleton/scott-county-scripts (original comparisons: commit 6d2b3cb).
Output: data/authors_runs.csv, one row per run of the authors' final 2,000, with this
reproduction's column names:

  run_id, edgelist           run id; edgelist file stem (a leading '-' became '_')
  published, published_order in the 1,000 published runs; position in the authors' selection
  passes_filter              379-461 agents with a tie and 821-1003 ties (authors' script 3)
  random_seed, population_seed
  cases_including_initial    HIV-positive at month 60, including the initial infection
  half_treated_months        months t = 0-60 with ART / HIV >= 0.5 (authors' script 6)
  people, ties, components, main_size, main_ties, density, betweenness, distance, diameter,
  centralization, two_core, transitivity           network measures (authors' script 1)
  ii_id                      the initial infection, numbered 0-439 within the run
  ii_degree, ii_betweenness, ii_closeness, ii_eigenvector, ii_eccentricity, ii_in_main

    python data/extract_authors.py /path/to/scott-county-scripts
"""
import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
POPULATION = 440

COLUMNS = {
    "run_id": "run_id",
    "in_published_1000": "published",
    "published_selection_order": "published_order",
    "passes_size_filter": "passes_filter",
    "random_seed": "random_seed",
    "population_seed": "population_seed",
    "HIV_positive_at_month60": "cases_including_initial",
    "months_with_50pct_or_more_of_HIV_positive_on_ART": "half_treated_months",
    "total_nodes_with_ties": "people",
    "total_ties": "ties",
    "number_connected_components": "components",
    "main_component_size": "main_size",
    "main_component_ties": "main_ties",
    "main_component_density": "density",
    "avg_betweenness_main_component": "betweenness",
    "avg_geodesic_distance_main_component": "distance",
    "diameter_main_component": "diameter",
    "centralization_main_component": "centralization",
    "prop_in_2core_main_component": "two_core",
    "transitivity_main_component": "transitivity",
    "initial_infection_degree": "ii_degree",
    "initial_infection_betweenness": "ii_betweenness",
    "initial_infection_closeness": "ii_closeness",
    "initial_infection_eigenvector": "ii_eigenvector",
    "initial_infection_geodesic_distance": "ii_eccentricity",
    "initial_infection_in_main_component": "ii_in_main",
}


def edgelist_stem(run_id):
    if run_id == "-_kf803m":  # upstream corrected the ID, not the edgelist filename
        return "_kf803m"
    stripped = run_id.lstrip("-")
    return "_" * (len(run_id) - len(stripped)) + stripped


def initial_infection(path):
    """The flagged initial infection, numbered within the run's block of 440 agent ids."""
    ids, zero = set(), set()
    for line in path.read_text().splitlines():
        for field in line.split("|")[:2]:
            parts = field.split("\t")
            ids.add(int(parts[1]))
            if parts[7] == "True":
                zero.add(int(parts[1]))
    first = min(ids) // POPULATION * POPULATION
    (ii,) = zero
    return ii - first


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("authors", type=Path, help="scott-county-scripts clone")
    parser.add_argument("--out", type=Path, default=HERE / "authors_runs.csv")
    args = parser.parse_args()

    data = pd.read_csv(
        args.authors / "02_analysis_dataset" / "analysis_dataset_all_2000_runs.csv"
    )
    out = data[list(COLUMNS)].rename(columns=COLUMNS)
    out.insert(1, "edgelist", out.run_id.map(edgelist_stem))
    out["ii_in_main"] = out.ii_in_main.map({"yes": 1, "no": 0})
    edges = args.authors / "03_raw_model_outputs" / "network_edgelists_t0"
    # Older copies of the dataset used _kf803m_ for the same edgelist.
    files = {
        stem: edges / f"{stem}_Edgelist_t0.txt"
        if (edges / f"{stem}_Edgelist_t0.txt").exists()
        else edges / f"{stem.rstrip('_')}_Edgelist_t0.txt"
        for stem in out.edgelist
    }
    out["ii_id"] = [initial_infection(files[stem]) for stem in out.edgelist]
    for column in ("published", "passes_filter"):
        out[column] = out[column].astype(int)
    out.to_csv(args.out, index=False, float_format="%.10g")
    print(f"{len(out)} runs, {out.published.sum()} published -> {args.out}")


if __name__ == "__main__":
    main()

"""Write the reproduction's 1,000 evaluation networks as edgelists in the authors' format.

run.py --jobs then runs them through TITAN v1.2.2 with the authors' parameters, so the
reproduction's networks and the authors' networks can be compared under the authors' own rules.
The networks are those of ../output/runs.csv (network.py, one seed per run). Agents keep their ids
(0-439); age, which the epidemic does not use, is set to 30, and no agent is flagged as the initial
infection: TITAN v1.2.2 draws it as in the authors' runs. Run and population seeds are the network
seed. Writes output/networks/evaluation/ (not committed: 60 MB). Runs in the reproduction's
environment:

    python export_networks.py
"""

import argparse
import csv
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import simulate  # noqa: E402

AGE = 30


def field(pid, people):
    _, sex, pwid = people[pid]
    sex_type = {"M": "HM", "F": "HF"}[sex]
    drug_type = "Inj" if pwid else "None"
    return f"\t{pid}\t{AGE}\t{sex_type}\t{drug_type}\twhite\tFalse\tFalse"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--runs", type=Path, default=HERE.parent / "output" / "runs.csv"
    )
    parser.add_argument(
        "--out", type=Path, default=HERE / "output" / "networks" / "evaluation"
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    seeds = pd.read_csv(args.runs)["seed"].tolist()
    with open(args.out / "jobs.csv", "w", newline="") as f:
        jobs = csv.writer(f)
        jobs.writerow(["run_id", "random_seed", "population_seed", "edgelist"])
        for seed in seeds:
            network = simulate.network_for(seed)
            assert network.accepted
            name = f"{seed}_Edgelist_t0.txt"
            lines = [
                f"{field(a, network.people)}|{field(b, network.people)}|{tie}\n"
                for a, b, tie in network.edges
            ]
            (args.out / name).write_text("".join(lines))
            jobs.writerow([seed, seed, seed, name])
    print(f"{len(seeds)} networks -> {args.out}")


if __name__ == "__main__":
    main()

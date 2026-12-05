# The authors' parameters, networks and runs

In December 2026 the authors released the files behind their final 2,000 runs ([scott-county-scripts](https://github.com/alyson-singleton/scott-county-scripts), commit `6d2b3cb`): the TITAN parameter file, a per-run dataset with seeds, the monthly reports and the network of every run at t = 0. [`run.py`](run.py) runs that parameter file on those networks with those seeds in public TITAN, and [`compare.py`](compare.py) compares the result with the authors' runs, statistic by statistic and month by month. Two further checks swap the parts: [`reproduction_rules.py`](reproduction_rules.py) runs the reproduction's model on the authors' networks, and [`export_networks.py`](export_networks.py) with [`calibrate.py`](calibrate.py) runs the reproduction's networks under the authors' rules.

## What the files show about the authors' code

- **A branch, not the v1.2.3 release.** The parameter file is the dump of computed parameters TITAN writes for a run. It matches the schema of TITAN v1.2.0–v1.2.2 except for two entries no public version has: partner targets as probability bins (`num_partners` with `prob`/`min`/`max`) and `partner_tracing.diagnoses`. v1.2.3 (released on 2020-10-23, the date of the final runs) moved `prep.pca` and `prep.random_trial` and rejects the file. `run.py` therefore uses v1.2.2 (2020-10-16).
- **PyPy.** TITAN v1.2.x runs under PyPy (its Dockerfile and `run_titan.py`), whose sets iterate in insertion order. With the authors' agent ids, CPython picks a different initial infection whenever a run's block of ids crosses a multiple of 2,048. Numbering each run's agents 0–439 restores the insertion order.
- **Partner tracing from the 11th diagnosis.** In the authors' monthly reports, undiagnosed HIV-positive agents are diagnosed at 2.02% a month (the testing rate) while 10 or fewer people have been diagnosed. The rate rises only after the 11th diagnosis, to 2.3% and then 2.8%. `run.py` reads `diagnoses: 11` that way.
- **Agent ids.** Each worker process numbered agents from 0, 440 per run, so a run's agents are the block of 440 ids, starting at a multiple of 440, that holds its edgelist.
- **Data gaps.** Run `_kf803m_` has a network but no seeds and no monthly output, so 1,999 runs are simulated here. Run `--FsDrLC` appears in the dataset as `__FsDrLC` without seeds; they are read from the monthly report. The dataset flags 1,112 runs as passing the filter, `_kf803m_` included; the authors' README says 1,111.

## What `run.py` does

For each run: TITAN v1.2.2 with the authors' parameter file (the branch-only partner bins replaced by zero, since the network is given); a population holding the run's 440 agents and its t = 0 ties from the edgelist, as relationships that never end; the run's own run and population seeds; 61 monthly steps (t = 0–60, `burn_steps: 1`), the initial infection at t = 0. Reports are computed in the script: HIV, diagnosed and on ART each month, overall and by sex and PWID status.

| Variant | Change from TITAN v1.2.2 |
|---|---|
| `release` | None: sex roles drawn from the `sex_role` weights, 50/50 versatile/insertive for men and versatile/receptive for women |
| `fixed_roles` | Men insertive, women receptive |
| `durations` | Ties end when their `partnership.duration` draw runs out (Inj: gamma, mean 125 months) |

## Results

The authors' 1,000 published runs against the same 1,000 networks and seeds ([`output/comparison.csv`](output/comparison.csv)).

| | Authors | `release` | `durations` | `fixed_roles` |
|---|---|---|---|---|
| Same initial infection | | 1,000 / 1,000 | 1,000 / 1,000 | 1,000 / 1,000 |
| Median cases | 156 | 171 | 166 | 111.5 |
| SD | 87.4 | 89.3 | 89.8 | 81.7 |
| Range | 1–273 | 1–292 | 1–287 | 1–272 |
| Runs below 20 cases | 23.1% | 19.3% | 21.1% | 27.3% |
| Mean of runs with 20 or more | 164.9 | 173.0 | 172.7 | 144.3 |
| Months with at least half of infected on ART, runs below 20 | 46.7% | 58.1% | 54.7% | 51.8% |
| Same, runs with 20 or more | 2.9% | 2.7% | 2.7% | 2.9% |
| Diagnosis rate, 10 or fewer diagnosed / 21 or more | 2.03% / 2.84% | 1.99% / 2.86% | 2.00% / 2.79% | 2.01% / 2.86% |
| On ART per diagnosed, month 60 | 0.714 | 0.713 | 0.713 | 0.717 |
| Mean infected, months 1 / 6 / 12 / 24 / 60 | 2.94 / 6.54 / 12.99 / 34.7 / 127.8 | 3.00 / 7.57 / 15.38 / 40.8 / 140.4 | 3.00 / 7.57 / 15.38 / 40.7 / 137.3 | 2.69 / 5.79 / 10.84 / 27.4 / 106.3 |
| Non-PWID infected, month 60 | 6.24 | 7.36 | 7.03 | 2.69 |
| Two-sample χ² on the Figure S7 bins, p | | 0.004 | 0.011 | < 0.001 |

- **The same:** the initial infection in every run (so the seeds, the agent order and TITAN's agent-zero code are the authors'), transmission in the first month, the diagnosis rate before and after partner tracing starts, and the ART cap (70% of the diagnosed).
- **Different:** from month 1 on, infections grow faster in `release`: 14.4% a month between months 3 and 12, against 12.9%, in every sex and PWID stratum alike. Outbreaks end larger and fewer stay below 20. The higher ART share in small runs follows from the same gap: in this model a small run is one where the initial case was diagnosed early, and the faster transmission is, the more this selection favors early diagnosis.
- **Not the cause:** sex roles fixed by sex give far too little transmission (non-PWID infections fall from 7.4 to 2.7 against 6.2). Ending ties at their drawn durations changes nothing before month 24.

So TITAN v1.2.2 with the authors' parameters comes within about 10% of the authors' outbreaks but does not reproduce them. The remaining difference lies in the branch's code, which is not public; one refitted value absorbs most of it (next section).

Runs cannot be matched one by one even with the authors' seeds. Transmission draws follow the order of the relationship set, which is the order in which the branch created the ties, and the edgelists do not record it. Still, a run's outcome here and in the authors' run have a rank correlation of 0.48, and that comes from the shared run seed, not from the network: with every run seed shifted by one, the same networks and initial infections give 0.07 against the authors' runs and 0.07 against the first set. So v1.2.2 draws its random numbers largely in the branch's order, at least early on, and a network with its initial infection fixes little of a run's outcome (rank correlation of the outcome with the initial infection's degree: 0.16 in the authors' runs, 0.18 here).

## Refitting the injection act scale

[`calibrate.py`](calibrate.py) refits `calibration.injection.act` (0.21 in the parameter file) so that v1.2.2 gives the authors' outcomes on the 999 runs they did not publish: the Figure S7 χ² against the authors' runs on the same networks, over 0.15–0.21 in steps of 0.01 ([`output/calibration.csv`](output/calibration.csv)), refined by a quadratic through the lowest three points. The minimum is at 0.197. The published 1,000 runs are the test set (`act_fit` in [`output/comparison.csv`](output/comparison.csv)):

| | Authors | act 0.21 | act 0.197 |
|---|---|---|---|
| Median cases | 156 | 171 | 151 |
| SD | 87.4 | 89.3 | 85.4 |
| Runs below 20 cases | 23.1% | 19.3% | 20.8% |
| Mean of runs with 20 or more | 164.9 | 173.0 | 161.6 |
| Months with at least half of infected on ART, runs below 20 | 46.7% | 58.1% | 50.2% |
| Same, runs with 20 or more | 2.9% | 2.7% | 2.7% |
| Mean infected, months 1 / 6 / 12 / 24 / 60 | 2.94 / 6.54 / 12.99 / 34.7 / 127.8 | 3.00 / 7.57 / 15.38 / 40.8 / 140.4 | 3.10 / 7.14 / 13.84 / 36.0 / 129.0 |
| Two-sample χ² on the Figure S7 bins, p | | 0.004 | 0.56 |
| Two-sample KS, p | | < 0.001 | 0.65 |

With 6% fewer injection acts every outbreak statistic is within |z| < 1.6 of the authors' (bootstrap standard errors of both sets of runs), the ART share in small runs included (z = 1.1). Infections still run 6–9% ahead in months 6–12, so the branch does not differ from v1.2.2 by a plain scaling of injection acts, but by month 60 the outcomes are the authors'.

## The reproduction's networks under the authors' rules

[`export_networks.py`](export_networks.py) writes the reproduction's 1,000 networks (`../output/runs.csv`) in the authors' edgelist format, and `run.py --jobs` runs them as it runs the authors' networks; v1.2.2 draws the initial infection, and the run and population seeds are the network seed ([`output/rules_comparison.csv`](output/rules_comparison.csv)).

| | Authors | Authors' networks, act 0.21 | Reproduction's networks, act 0.21 | Authors' networks, act 0.197 | Reproduction's networks, act 0.197 |
|---|---|---|---|---|---|
| Median cases | 156 | 171 | 165.5 | 151 | 150 |
| SD | 87.4 | 89.3 | 88.5 | 85.4 | 85.3 |
| Runs below 20 cases | 23.1% | 19.3% | 20.1% | 20.8% | 20.9% |
| Mean of runs with 20 or more | 164.9 | 173.0 | 175.6 | 161.6 | 162.7 |
| Half treated, runs below 20 | 46.7% | 58.1% | 52.0% | 50.2% | 50.6% |
| Half treated, runs with 20 or more | 2.9% | 2.7% | 2.7% | 2.7% | 2.7% |
| KS against the authors' networks at the same act, p | | | 0.94 | | 0.89 |
| KS against the authors' runs, p | | < 0.001 | < 0.001 | 0.65 | 0.50 |
| Figure S7 χ² against the authors' runs, p | | 0.004 | < 0.001 | 0.56 | 0.08 |

Under the authors' rules the reproduction's networks give the same outbreaks as the authors' networks (KS p = 0.94 and 0.89, Figure S7 χ² p = 0.15 and 0.22). With the refitted act they give the authors' published outcomes: KS p = 0.50; every outbreak statistic within |z| < 1.4 except the largest outbreak (288 against 273); and 50.6% of months half treated in small runs against 46.7% (z = 1.1), which the reproduction's own rules miss (60.5%, z = 4.3).

## The authors' networks in the reproduction's model

[`reproduction_rules.py`](reproduction_rules.py) runs the reproduction's model (`../simulate.py`: TITAN 3.3.2 with the recovered rules and 3.64 injection acts) on the authors' 1,000 published networks, each with the authors' initial infection ([`output/reproduction_rules/`](output/reproduction_rules/comparison.csv)).

| | Authors | Reproduction's model, authors' networks | Reproduction's model, its own networks |
|---|---|---|---|
| Median cases | 156 | 151 | 157.5 |
| SD | 87.4 | 82.5 | 84.8 |
| Runs below 20 cases | 23.1% | 19.8% | 21.7% |
| Mean of runs with 20 or more | 164.9 | 161.7 | 166.7 |
| Half treated, runs below 20 | 46.7% | 62.8% | 60.5% |
| Half treated, runs with 20 or more | 2.9% | 3.0% | 2.6% |
| KS against the authors' runs, p | | 0.11 | 0.40 |

- The reproduction's code for the network measures (Table 2, and the initial infection's degree, betweenness, closeness, eigenvector centrality and eccentricity) gives the authors' values (their script 1) on every network, to a relative difference of 5 × 10⁻¹⁰.
- The outbreaks on the authors' networks and on the reproduction's own are not distinguishable (KS p = 0.24, Figure S7 χ² p = 0.12).

So the networks are interchangeable in both models. The published outcomes do not fix the epidemic rules: the reproduction's rules and the authors' rules, each with one value fitted to the outcome distribution, give the same outbreak sizes, and only the ART share in small runs tells them apart.

## Run

The authors' repository and TITAN v1.2.2 (a tag of this repository):

```sh
git clone https://github.com/alyson-singleton/scott-county-scripts /path/to/scott-county-scripts
mkdir -p /path/to/titan-v1.2.2 && git archive v1.2.2 | tar -x -C /path/to/titan-v1.2.2
```

Python 3.8 with TITAN v1.2.2's pinned dependencies. numpy 1.18.1 has no Apple silicon wheel, so on a Mac with Apple silicon use x86_64 Python (Rosetta):

```sh
uv python install cpython-3.8.20-macos-x86_64-none
uv venv --python cpython-3.8.20-macos-x86_64-none .venv38
VIRTUAL_ENV=.venv38 uv pip install numpy==1.18.1 networkx==2.4 decorator==4.4.2 nanoid==2.0.0 oyaml==0.9.0 matplotlib==3.2.0
```

Then, from this folder (about 45 seconds per variant on 16 cores), and the comparison in the reproduction's environment:

```sh
for v in release durations fixed_roles; do
  PYTHONHASHSEED=0 .venv38/bin/python run.py --titan /path/to/titan-v1.2.2 --authors /path/to/scott-county-scripts --variant $v
done
python compare.py --authors /path/to/scott-county-scripts
```

The other checks (about 7 minutes in all), with `T` and `A` the two paths above:

```sh
python reproduction_rules.py --authors $A
python export_networks.py
for a in 0.15 0.16 0.17 0.18 0.19 0.20; do
  PYTHONHASHSEED=0 .venv38/bin/python run.py --titan $T --authors $A --act $a --out act_$a
done
python calibrate.py                                   # fitted act: 0.197
J=output/networks/evaluation/jobs.csv
PYTHONHASHSEED=0 .venv38/bin/python run.py --titan $T --authors $A --act 0.197 --out act_fit
PYTHONHASHSEED=0 .venv38/bin/python run.py --titan $T --authors $A --jobs $J --out reproduction_networks
PYTHONHASHSEED=0 .venv38/bin/python run.py --titan $T --authors $A --jobs $J --act 0.197 --out reproduction_networks_fit
python calibrate.py && python compare.py --authors $A
```

Results are deterministic for any number of workers. `output/<variant>/runs.csv` has one row per run; `output/<variant>/monthly.csv` (not committed, 4 MB each) has the monthly counts `compare.py` needs.

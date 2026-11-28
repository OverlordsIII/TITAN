# Reproduction: Singleton et al. (2021)

Singleton AL, Marshall BDL, Bessey S, Harrison MT, Galvani AP, Yedinak JL, Jacka BP, Goodreau SM, Goedel WC. Network structure and rapid HIV transmission among people who inject drugs: A simulation-based analysis. *Epidemics* 2021;34:100426. [Paper](https://doi.org/10.1016/j.epidem.2020.100426) · [Supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1755436520300463-mmc1.docx)

[`study.ipynb`](study.ipynb) runs everything from scratch: it builds 1,000 networks with the supplement's partnering algorithm, runs this repository's TITAN on each for 60 months, and compares every published result. [`study.html`](study.html) is the executed export. TITAN's own code (`../titan`) is not edited.

## Run

From this folder, with Python 3.12 (tested) or 3.9 and later:

```sh
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
jupyter lab study.ipynb   # Restart Kernel and Run All Cells, about two minutes with ten workers
```

The same without Jupyter:

```sh
PYTHONHASHSEED=0 python simulate.py --workers 10   # output/calibration.csv, output/runs.csv
python compare.py                                   # output/comparison/*.csv
```

`simulate.py` imports `titan` from this repository, not from an installed package. Results are deterministic for a given seed.

## Files

| File | Contents |
|---|---|
| `network.py` | The supplement's network rules (440 agents, step-function partner targets, highest-target-first pairing, 10% acceptance window). |
| `simulate.py` | Puts each network into TITAN, applies the paper's transmission settings, calibrates one value and runs 1,000 cohorts. |
| `compare.py` | Every published statistic against the runs, with verdicts. |
| `data/input_degree_steps.csv` | Partner-target step functions read from the vector Figures S1–S3. |
| `data/table2.csv`, `data/figure_s7.csv` | Published Table 2 and the Figure S7 histogram. |
| `output/` | Calibration grid, the 1,000 runs (network metrics, initial-case measures, cases), regressions, comparison tables. |

## Assumptions

**Stated in the paper or supplement:**
- 440 agents, 57.7% male, 84.7% PWID, no HIV at the start;
- partner targets from Figures S1–S3;
- pairing from the highest target first, one tie type at a time;
- networks accepted within 10% of 420 people and 913 ties;
- 60 months on a static network;
- the initial case is a random PWID in the main component;
- 34% of injections shared;
- 13 condomless sex acts per partner per month;
- testing at 1.7% per month, rising to 7.3% after ten diagnoses.

**Inferred from network data only, before any outbreak was run:**
- a PWID with all-zero targets draws again;
- two non-PWID cannot partner;
- the top injection bin is 26–54;
- tie types are formed injection first, then sexual-and-injection, then sexual;
- the PWID share is the same for both sexes.

**From the base model the paper cites (TITAN, August 2019, commit `5157906`):**
- injection acts counted per partnership;
- per-act transmission by ART adherence level;
- 53% lower transmission once the source is diagnosed;
- monthly ART start of 41% for men and 47% for women, with 40.5% adherent.

**Calibrated:** injection acts per partnership per month, set to 4.66 so that the median matches the published 156.

## Results

| | Paper | Reproduction |
|---|---|---|
| Table 2 network measures | 11 | all within 1.3 published SDs |
| Figure 3–4 directions with 95% interval excluding zero | 7 | 7 |
| Median cases (calibrated) | 156 | 168 |
| SD | 87.4 | 90.2 |
| Maximum | 273 | 254 |
| Mean of runs with 20 or more cases | 165 | 177 |
| Runs below 20 cases | 23.1% | 29.6% |
| Months with most infected on ART, runs with 20 or more | 2.9% | 30% |

Early die-outs and treatment uptake remain higher than in the paper.

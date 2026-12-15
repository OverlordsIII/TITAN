# Hospital proximity and treatment access

This folder runs independently of the incarceration extension. Both arms use Junye's existing `reproduction/simulate.py` in this branch. Incarceration is disabled throughout. The two arms share the same accepted network, population, index case and calibrated injection rate for each seed.

## Run

From the repository root, use Python 3.12 and install the reproduction dependencies once.

```sh
python -m pip install -r reproduction/requirements.txt
python hospital_proximity_extension/check.py
python hospital_proximity_extension/run.py --runs 3 --out hospital_proximity_extension/demo
```

For a matched baseline and hospital comparison on all 1,000 seeds, run these two commands.

```sh
python hospital_proximity_extension/run.py --runs 1000 --workers 4
python hospital_proximity_extension/plots.py
```

For hospital alone, use a separate output directory.

```sh
python hospital_proximity_extension/run.py --scenario hospital --runs 1000 --workers 4 --out hospital_proximity_extension/hospital_only
```

`--runs` counts seeds per scenario. The default `--scenario both` runs the baseline and hospital separately. It never enables incarceration. Use a fresh `--out` directory to avoid overwriting results. Pass the same directory to the plot command if you override the default.

## Model

The hospital mechanism follows the assumptions in the team's [original configuration](https://github.com/OverlordsIII/TITAN/blob/1c1b17ec3671638eb3f34dd5158a3da1417602ff/extension.yml). Distances and socioeconomic status (SES) are **synthetic**. Each agent draws a uniform distance from 0 to 50 km and an independent uniform SES score from 0 to 1 once, using a separate random stream. The baseline receives the same labels only for matched summaries.

```text
access = (0.25 + 0.75 * SES) / (1 + distance_km / 20)
```

In the hospital arm, a diagnosed agent eligible under the original treatment cap starts ART with probability equal to their access score. The score scales initial adherence. Each month, the added probability of stopping ART is 0.05 × (1 − access). For an adherent person remaining on ART, the added probability of losing adherence is also 0.05 × (1 − access). The treatment level follows Junye's rules whenever adherence changes. Links are never removed or added by this mechanism.

The runner imports the original simulation and records monthly outcomes using a callback scoped to one run. It does not edit TITAN or Junye's files. It checks the original baseline results, index case and contact network. A separate calculation at month 60 verifies the 11 network measures against the starting graph.

## Output files

The default output directory is `hospital_proximity_extension/output/`.

| File | Contents |
| --- | --- |
| `runs.csv` | One row per scenario and seed. Network columns with no suffix describe the initial graph. Columns ending in `_t60` describe month 60. |
| `monthly.csv` | End-of-month counts for months 1–60. `art_dropouts` and `adherence_losses` are cumulative events and may include repeated transitions by one person. |
| `distance_groups.csv` | Month-60 counts by 10 km bin in both scenarios. Pool the numerators and denominators before calculating rates. |
| `summary.csv` | Mean outcomes per scenario across the selected seeds. |
| `hospital_summary.png` | Plot of mean cases and adherence among people on ART by distance group. |

The case count includes the index case. The adherence measure counts agents in the model's adherent state on ART. Since the contact graph stays fixed, treatment and case counts are informative here. Use the separate incarceration experiment for changes in graph structure.

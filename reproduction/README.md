# Reproduction: Singleton et al. (2021)

Singleton AL, Marshall BDL, Bessey S, Harrison MT, Galvani AP, Yedinak JL, Jacka BP, Goodreau SM, Goedel WC. Network structure and rapid HIV transmission among people who inject drugs: A simulation-based analysis. *Epidemics* 2021;34:100426. [Paper](https://doi.org/10.1016/j.epidem.2020.100426) · [Supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1755436520300463-mmc1.docx) · [Authors' analysis scripts](https://github.com/alyson-singleton/scott-county-scripts)

[`study.ipynb`](study.ipynb) runs everything from scratch: it builds networks with [`network.py`](network.py), keeps the first 1,000 that pass the authors' filter, runs this repository's TITAN on each with the epidemic rules of the authors' parameter file ([`simulate.py`](simulate.py)), and compares every published result ([`compare.py`](compare.py)). [`study.html`](study.html) is the executed export. On this combined branch, `../titan` adds only the opt-in `triadic_closure.prob` parameter (default `0`, leaving default behavior unchanged); `simulate.py` replaces six TITAN methods at runtime (see [Runtime overrides in TITAN](#runtime-overrides-in-titan)).

In December 2026 the authors released their parameter file, per-run data and the network of every run. The network rules this reproduction had recovered from the published figures turned out to be theirs; its epidemic rules, inferred from the paper and the 2019 base model, were not. `simulate.py` now applies the authors' epidemic rules (TITAN 3.3.2 code, TITAN v1.2.2 semantics, checked against v1.2.2 on the authors' networks), with one value, the injection act scale, recalibrated to Figure S7. The inferred rules remain as `simulate.py --rules inferred`, with their results in [`output/inferred/`](output/inferred). [`authors_model/`](authors_model) runs the authors' parameters on their networks with their seeds in public TITAN, and [Checked against the authors' files](#checked-against-the-authors-files) compares the inferred rules with theirs.

## Run

From this folder, with Python 3.12 (tested) or 3.9 and later:

```sh
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python build_notebook.py --run      # writes and executes study.ipynb, exports study.html
```

The same without Jupyter:

```sh
PYTHONHASHSEED=0 python simulate.py --workers 16   # output/calibration.csv, output/runs.csv (about 5 minutes)
python compare.py                                   # output/comparison/*.csv
```

The rules inferred before the authors' release:

```sh
PYTHONHASHSEED=0 python simulate.py --workers 16 --rules inferred --out output/inferred
python compare.py output/inferred/runs.csv --out output/inferred/comparison
```

The [authors' repository](https://github.com/alyson-singleton/scott-county-scripts) is the source for their per-run data. To compare against their 1,000 published runs, clone it outside this repository and generate the local reference table before running `compare.py` or the notebook:

```sh
git clone https://github.com/alyson-singleton/scott-county-scripts /path/to/scott-county-scripts
python data/extract_authors.py /path/to/scott-county-scripts
```

Git ignores the generated `data/authors_runs.csv`. Without it, `compare.py` skips the optional per-run comparisons but still checks the published figures and tables.

`simulate.py` imports `titan` from this repository. Results are deterministic for a given seed.

`network.build_network(..., closure, order)` and `simulate.py --closure P --order Sex,SexInj,Inj` add the triadic closure of the transitivity extension ([`../transitivity`](../transitivity), `reproduction_model.py`). With the defaults (no closure, injection ties first) the networks and runs are the ones reported here, unchanged.

## Files

| File | Contents |
|---|---|
| `network.py` | Network rules: supplement plus the rules recovered from Figures S4–S6. |
| `simulate.py` | Puts each network into TITAN, applies the authors' transmission, testing and treatment rules (or, with `--rules inferred`, the inferred ones), calibrates one value to Figure S7, runs 1,000 outbreaks. |
| `compare.py` | Every published statistic against the runs, with verdicts. |
| `build_notebook.py` | Writes (and with `--run` executes) `study.ipynb`. |
| `data/effective_degree_steps.csv` | Partner-target step functions: published (Figures S1–S3) and effective values. |
| `data/figure_s4_s6_curves.csv` | The authors' 2,000 simulated degree curves, extracted from the vector Figures S4–S6. |
| `data/figure_s7.csv`, `data/table2.csv` | Figure S7 histogram (exact, from the vector figure) and Table 2. |
| `data/figure3_4_lines.csv` | The 12 regression lines of Figures 3 and 4, digitized. |
| [Authors' per-run dataset](https://github.com/alyson-singleton/scott-county-scripts/tree/master/02_analysis_dataset) | Seeds, publication flags, outcomes and network measures for all 2,000 runs. [`data/extract_authors.py`](data/extract_authors.py) prepares the local reference table. |
| `output/` | Calibration, the 1,000 runs, comparison tables; `output/inferred/` the same under the inferred rules. |
| `previous_version/` | The earlier reproduction (scripts, notebook and outputs) for comparison. |
| `authors_model/` | The authors' parameter file on their 2,000 networks in TITAN v1.2.2, compared with their runs month by month; `simulate.py`'s port of the authors' rules against v1.2.2; this reproduction's model on the authors' networks; this reproduction's networks under the authors' rules ([README](authors_model/README.md)). |

## Results

1,000 runs (`output/runs.csv`); verdicts and intervals in `output/comparison/`. The inferred rules' runs are in `output/inferred/`, the previous version in `previous_version/`.

| | Paper | This reproduction (authors' rules) | Inferred rules | Previous version |
|---|---|---|---|---|
| Median cases | 156 | 152 (95% CI 139.5–161) | 157.5 (148.5–164) | 168 |
| SD | 87.4 | 88.0 (85.8–90.1) | 84.8 (82.5–87.0) | 90.2 |
| Range | 1–273 | 1–283 | 1–283 | 1–254 |
| Runs below 20 cases | 23.1% | 22.3% (19.7–25.1) | 21.7% (19.2–24.4) | 29.6% |
| Mean of runs with 20 or more | 165 | 164.3 (159.8–168.9) | 166.7 (162.4–170.7) | 177 |
| Months with at least half of infected on ART, runs below 20 | 46.7% | 52.5% (47.9–56.5) | 60.5% (55.8–64.9) | 37.6%¹ |
| Months with at least half of infected on ART, runs with 20 or more | 2.9% | 3.2% (2.5–3.9) | 2.6% (2.0–3.2) | 29.6%¹ |
| Figure S7, 20 bins | | two-sample χ² 18.2 (df 19), p = 0.51 | χ² 26.0, p = 0.13 | not tested |
| Agents with a tie | 421 (SD 6.6), 385–435 | 420.6 (6.3), 395–437 | same networks | 415.3 (7.9) |
| Ties | 950 (38.5), 821–1,003 | 948.1 (38.4), 822–1,003 | | 943.3 (42.6) |
| Components | 4.1 (2.3), 1–16 | 4.2 (2.2), 1–16 | | 3.0 (1.5) |
| Main component | 413.7 (8.2), 380–431 | 413.2 (7.9), 385–431 | | 411.0 (8.2) |
| Other Table 2 measures (7) | | all within the printed rounding | | within 1.3 SD |
| Figures S4–S6, mean count per degree (69 cells) | 2,000 curves | sexual and sexual-injection \|z\| ≤ 1.6; injection \|z\| ≤ 2.8 except degrees 24–25 (3.1–3.5) | | up to \|z\| ≈ 110 |
| Figure 3 regression slopes (9) | digitized | \|z\| < 2 except main component size (z = 2.0) | all \|z\| < 1.4 | signs only |
| Figure 4 regression slopes (3) | digitized | all \|z\| < 1.5 | all \|z\| < 1.8 | signs only, other variables |

¹ Months with more than half of the infected on ART.

Every published outbreak statistic is matched within sampling error, the share of months with at least half of the infected on ART in runs below 20 cases included (52.5% against 46.7%, z = 1.8). The inferred rules missed that one (60.5%, z = 4.2): they were fitted with a testing rate read off the paper under a "more than half" definition, while the authors' script counts months with ART / HIV ≥ 0.5 over months 0–60. One of the 12 regression slopes is at the edge: main component size in Figure 3 (+0.37 against −0.64, z = 2.0; with 12 slopes, at least one beyond |z| = 2 happens by chance in about 40% of reproductions). The networks, and so Table 2 and Figures S4–S6, are the same under both rule sets.

**Calibration.** The injection act scale (`calibration.injection.act`, 0.21 in the authors' file) is the vertex of a quadratic fitted to the two-sample Figure S7 χ² over 2,000 separate runs per value: 0.199 (`output/calibration.csv`). TITAN v1.2.2 refitted to the authors' own runs on their networks gives 0.197 ([`authors_model/`](authors_model/README.md#refitting-the-injection-act-scale)). On the calibration seeds the inferred rules fit Figure S7 more closely (χ² 63 against 119, 2,000 runs); on the evaluation seeds the authors' rules do (18.2 against 26.0, 1,000 runs).

**The initial infection's sex.** Under the authors' rules an infected man injects with each partner 75 × 0.2 ≈ 15 times a month and shares 17% of the time, an infected woman 5 × 0.2 ≈ 1 time and shares 32% of the time. Whether the outbreak takes off therefore depends mostly on the sex of the initial infection. In the authors' 1,000 runs, 87% of the runs below 20 cases started from a woman; runs started from a man have a median of 188 cases and 5.3% below 20, runs started from a woman 41 and 44.7%. This reproduction gives 184 and 6.8% against 46 and 41.8%. The inferred rules spread the same variation over a per-person exponential multiplier and have no sex difference (156 and 158). The sex of the initial infection is more closely tied to outbreak size than any network measure of Figures 3 and 4 (rank correlation 0.50 in the authors' runs; for the 12 measures, at most 0.24 in absolute value).

## Checked against the authors' files

The authors' parameter file (`TITAN_parameters_final_run.yml`), their analysis dataset and their scripts, against the rules this reproduction had inferred from the paper, the published figures and the 2019 base model. The network rules (first rows) are the ones in use; since the release the epidemic rules are the authors' (`simulate.py`), and the inferred ones remain as `--rules inferred`.

| | Inferred | Authors | |
|---|---|---|---|
| Injection target bins | Observed counts over 360 PWID; bins 3–4, 5–7, 8–9, 10–15, 16–25, 26–54 | 0.097, 0.331, 0.172, 0.147, 0.108, 0.042, 0.061, 0.025, 0.017; same bins (top bin 26 to 55, exclusive) | ✓ |
| Sexual target bins | 0.786, 0.163, 0.051, 0.0011 (3–4) | 0.778, 0.161, 0.050, 0.0011 (3–4) | ✓ |
| Sexual-injection target bins | Fitted: 0.359, 0.430, 0.127, 0.040, 0.030, 0.014 (5–8) | 0.36, 0.43, 0.13, 0.04, 0.03, 0.014 (5–8) | ✓ |
| A PWID's sexual partner | Non-PWID | `assort_mix`: non-PWID | ✓ |
| Networks recurring | 115, from Figures S4–S6 | 115 population seeds used 2–4 times | ✓ |
| Filter | 821–1,003 ties, first 1,000 kept; 378–462 agents with a tie | 821–1,003 ties, 379–461 agents with a tie, first 1,000 in file order | ✓ (now 379–461; same networks) |
| Networks passing the filter | 52.8%; the figures suggested 58% | 55.6% (1,112 of 2,000) | ✗ |
| Initial case | 8+ partners in ties allowing injection | `agent_zero`: injection, 8 | ✓ |
| Acute infection | ×4.3, month of infection and the next | ×4.3, duration 2 | ✓ |
| Time | 60 steps, initial case at month 1 | 61 steps (t = 0–60), initial case and first transmission at t = 0 | ✗ |
| Injection acts | max(1, Poisson(3.64 × *a*)), *a* exponential per person; 34% shared | max(1, Poisson(*n* × 0.21)) with *n* = 75 if the infected partner is a man, 5 if a woman; 17% (men) or 32.1% (women) shared | ✗ |
| Per-act injection risk | 0.007 | 0.006 | ✗ |
| Sex acts | 13 a month, no condoms, per-act risk 0.001 | Poisson(13); condoms in 10% (men) or 20% (women) of acts; per-act risk by the uninfected partner's sex and role: receptive 0.0138 (men) or 0.0011 (women), insertive 0.0004 (men) or 0.0011 (women), 0.00745 if both are versatile | ✗ |
| Once diagnosed | Per-act risk ×0.47 | Injection unchanged; sex ×0.3 and fewer unprotected acts | ✗ |
| Testing | 3.4% a month; 7.3% once 10 are diagnosed | 2.02% (men), 2.0% (women); from the 11th diagnosis, 8% of a newly diagnosed person's partners are traced and 94.7% of traced positives diagnosed | ✗ |
| ART | Capped at 41% (men) and 47% (women) of the diagnosed; 40.5% adherent | Capped at 70%; 40% adherent | ✗ |
| ART statistic | More than half, months 1–60 | At least half, months 0–60 | ✗ (now the authors') |

**What was read off the figures.** The [authors' per-run data](https://github.com/alyson-singleton/scott-county-scripts/tree/master/02_analysis_dataset) confirm the extraction: every curve value taken from the vector Figures S4–S6 equals the authors' degree counts in all 2,000 runs (values clipped at the top of the plots excepted); their 1,000 outcomes, binned at the extracted Figure S7 edges, give the published counts except for 2 runs that sit on a bin edge; the 12 digitized regression lines are within 0.05 standard errors of the authors' exact OLS slopes, except transitivity (1,700 against 2,157, SE 697).

**This reproduction against the authors' runs** (`output/comparison/authors_*.csv`: the authors' 1,000 published runs rather than their printed summaries). All 15 network measures (agents with a tie, ties, Table 2, and the initial infection's degree, betweenness and eccentricity) have the authors' distribution (KS p ≥ 0.06) except transitivity (p = 0.048; mean 0.0247 against 0.0250). Of the 12 slopes, 11 are within |z| < 2 of the authors' exact slopes; main component size is at z = 2.1. The outbreak sizes have the authors' distribution (KS p = 0.65), and every outbreak statistic is within |z| < 1.9 except the largest outbreak (283 against 273, z = 2.5). Under the inferred rules: KS p = 0.40, and the half-treated share in runs below 20 at z = 4.3.

**The authors' rules in TITAN 3.3.2.** Running the authors' parameters on their own networks with their seeds in public TITAN v1.2.2 ([`authors_model/`](authors_model/README.md)) gives the same initial infection in all 1,999 runs and the same diagnosis and treatment rates, but infections grow faster (median 171 against 156). The parameter file parses only against TITAN v1.2.0–v1.2.2 plus two entries no public version has, so the authors ran a branch of TITAN whose code is not public. With the injection act scale refitted on the 999 runs the authors did not publish (0.197 instead of 0.21), v1.2.2 gives their 1,000 published outcomes (KS p = 0.65, Figure S7 χ² p = 0.56). `simulate.py` implements the same rules in this repository's TITAN 3.3.2. On the authors' 1,999 networks with their initial infections and the same act scale, it gives the outbreaks of v1.2.2 ([`authors_model/check_port.py`](authors_model/README.md#the-authors-rules-in-the-reproductions-model)): month-60 cases KS p = 0.72 at 0.21 and 0.07 at 0.197; mean infected at most 6% lower at every month, within |z| < 1.5; diagnosed and on ART at month 60, and months half treated, KS p ≥ 0.22.

**The two halves swapped** ([`authors_model/`](authors_model/README.md#the-reproductions-networks-under-the-authors-rules)):

| | Authors | This reproduction's networks, authors' rules (v1.2.2, act 0.197) | The authors' networks, this reproduction's model, authors' rules (act 0.199) | The same, inferred rules |
|---|---|---|---|---|
| Median cases | 156 | 150 | 155 | 151 |
| Runs below 20 cases | 23.1% | 20.9% | 20.7% | 19.8% |
| Months with at least half of infected on ART, runs below 20 | 46.7% | 50.6% | 45.9% | 62.8% |
| Same, runs with 20 or more | 2.9% | 2.7% | 3.1% | 3.0% |
| Mean infected, months 6 / 12 / 24 | 6.54 / 12.99 / 34.7 | | 6.93 / 13.44 / 35.2 | 9.19 / 18.1 / 44.7² |
| Outbreak sizes against the authors' runs, KS p | | 0.50 | 0.47 | 0.11 |

² After the same number of steps (the inferred rules start at month 1 instead of t = 0).

Under the authors' rules this reproduction's networks give the same outbreaks as the authors' networks (KS p = 0.89), and in this reproduction's model the authors' networks give the same outbreaks as its own (KS p = 0.61 under the authors' rules, 0.24 under the inferred ones). The networks are interchangeable. On the authors' networks the authors' rules give the authors' runs month by month (mean infected within |z| < 1.9 at every month); the inferred rules end at the same outbreak sizes, but run 30–40% ahead in months 6–24 (z = 5.1–5.6) and miss the ART share in small runs.

## Problems found in the previous version

1. **Initial infection.** A random PWID in the main component. Figure 4a shows its degree is an integer from 8 to 55 in every run. Now TITAN's agent-zero feature with 8+ injection partners.
2. **Figure 4 variables.** Degree was divided by n−1 and "geodesic distance" was the mean distance. Figure 4c takes only the values 4–7 and the authors' script uses the maximum distance (eccentricity) and the integer degree.
3. **Networks.** Figures S4–S6 embed the authors' 2,000 realized degree curves. The previous rules gave 92 sexual-injection ties per network against 160, 30 sexual ties between two PWID against none, 23 isolated non-PWID against about 4, 3.0 components against 4.1 and 415 agents with a tie against 421 (largest |z| across the degree cells about 110).
4. **Network selection.** Each seed redrew until 821–1,004 ties. The curves show the authors ran 2,000 networks, kept 821–1,003 ties and took the first 1,000.
5. **Acute infection.** TITAN 3.3.2 counts three months; the 2019 and 2020 TITAN the paper used counted the month of infection and the next.
6. **Testing.** 1.7% per month cannot give 46.7% of time with most infected treated in small runs (it needs at least 2.3%); with it the reproduction had 28–38%.
7. **Treatment.** A 41%/47% monthly start probability left most infected people treated in 30% of months of large outbreaks, against 2.9%. The base model defines 41%/47% as the share of diagnosed people on ART: TITAN's coverage cap.
8. **Injection acts.** Identical for everyone. With initial cases of 8+ partners this cannot give Figure S7's 19% of runs with 7 or fewer cases next to outbreaks of 270.
9. **Minimum of one injection act** per partnership-month (2019/2020 TITAN) was missing.
10. **Calibration.** The median of 500 runs, which sits between the two modes (156 on calibration seeds, 168 on evaluation seeds). Now the whole Figure S7 histogram on 2,000 runs per value.
11. **Comparison.** The supplement's mean of 176 (an earlier calibration stage; Figure S7's mean is about 127) was graded; Figures 3 and 4 were checked by sign only; Figure S7 and S4–S6 were not tested.

## Rules

**Network: stated in the paper or supplement:** 440 agents, 57.7% male, 84.7% PWID, no HIV; injection targets from Figure S1; highest target first, one tie type at a time, partners below their own target; agents with a tie within 10% of 420 and ties within 10% of 913; static network.

**Network: recovered from the published figures** (all confirmed by the authors' files, table above): injection and sexual bins as observed counts over 360 PWID (Figures S1–S2 print three decimals; the top injection bin is 6/360 = 0.0167); effective sexual-injection bins and a sexual 3–4 bin of 0.0011, which is 4/3600 where the observed share is 4/360 (Figures S4–S6); a PWID's sexual partner is a non-PWID; no redraw of all-zero targets; top injection bin 26–54; ties 821–1,003 and the first 1,000 networks kept (Figures S4–S6, Table 2), with 379–461 agents with a tie (the authors' script); initial case with 8+ injection partners (Figure 4a).

**Epidemic: the authors' parameter file, as TITAN v1.2.2 applies it** (`simulate.py` docstring for the details): 61 monthly steps (t = 0–60), the initial case converted at t = 0; injection max(1, Poisson(*n* × *c*)) acts per partnership-month with *n* = 75 if the infected partner is a man and 5 if a woman, 17% or 32.1% of them shared, per-act risk 0.006 scaled by ART level; sex Poisson(Poisson(13)) acts, condoms in 10% (men) or 20% (women), per-act risk by the uninfected partner's role (sex roles 50/50 within each sex), ×0.3 and more condom use once diagnosed; ×4.3 in the month of infection and the next; testing 2.02% (men) or 2.0% (women) a month; partner tracing from the 11th diagnosis (8% of a newly diagnosed person's partners, 94.7% of traced positives diagnosed the next month); ART started while fewer than 70% of the diagnosed of the same sex are on it, 40% adherent, never stopped.

**Calibrated:** the injection act scale *c*, 0.199 (the authors' file: 0.21): the vertex of a quadratic fitted to the Figure S7 χ² over 2,000 separate runs per grid value (the curve is flat near its minimum).

**Inferred before the release (`--rules inferred`):** 60 steps from month 1; per-person injection-act multiplier, exponential with median 1, matching the supplement's "150 (IQR 60–300)" (Figure S7); 3.64 injection acts per partnership-month for the median person (calibrated), 34% shared; per-act risk 0.007 (injection) and 0.001 (sex) by ART adherence level (TITAN 2019, commit `5157906`; TITAN 2020); ×4.3 in the month of infection and the next; ×0.47 once diagnosed; 13 condomless sex acts a month, drawn twice from Poisson; testing 3.4% per month (Section 3.2; base model), 7.3% once ten people are diagnosed; ART capped at 41% (men) and 47% (women) of the diagnosed, 40.5% adherent (Section 3.2; base model); at least one injection act per partnership-month.

## Runtime overrides in TITAN

`simulate.py` does not edit `../titan` on disk, but replaces TITAN methods at import time (`install`) to apply one rule set without changing TITAN 3.3.2 globally. The authors' rules (default):

- `Injection.get_num_acts`, `Sex.get_num_acts` — the act counts of v1.2.2 (by the infected partner's sex; at least one injection act; Poisson(Poisson(13)) sex acts).
- `HIV.get_transmission_probability` — v1.2.2's shared-act and condom draws, per-act risks by sex role and ART level, acute and diagnosis factors.
- `HIV.update_agent`, `HIV.diagnose` — testing by sex, partner tracing from the 11th diagnosis, and the diagnosis of traced partners.
- `HAART.update_agent` — ART start under the 70% cap, adherence levels, no discontinuation.

The inferred rules (`--rules inferred`): `HIV.get_transmission_probability` (2019 per-act risks, ×0.47 once diagnosed), `HAART.initiate` (2019 adherence levels under the 41%/47% cap) and `Injection.get_num_acts` (per-person multiplier, at least one act). Under both, `TITAN.make_agent_zero` is wrapped to record the initial infection, and `check_titan_defaults` confirms every other TITAN setting relied on.

Because these patches apply at import time, do not import `reproduction/simulate.py` in the same Python process as unmodified TITAN simulations.

## What is fitted vs. what is tested

Not every comparison in [Results](#results) is an independent held-out check:

- **Fitted parameters (8 continuous values):** 6 effective sexual-injection target-bin probabilities and 1 sexual 3–4 bin probability (fitted to the authors' 2,000 realized curves in Figures S4–S6), plus the injection act scale (fitted to Figure S7). Matching Figures S4–S6 and Figure S7 is therefore a goodness-of-fit check rather than an out-of-sample test.
- **Taken from the authors' parameter file:** every other epidemic value. The authors chose them for their own calibration, so agreement with their outcomes tests the port and the networks more than the values themselves. The outcome distribution alone constrains them only loosely: the inferred rules match it too, and only the ART share in small runs and the monthly course tell the two apart.
- **Held-out tests (not fitted directly):** the 7 structural measures of Table 2 (density, betweenness, distance, diameter, centralization, two-core, transitivity), connected components and agents with a tie, the remaining outbreak statistics (SD, range, share below 20, mean of 20+ runs, both half-treated shares), all 12 regression slopes of Figures 3 and 4, and, on the authors' networks, the monthly course of their runs.

## What remains open

- The authors' code: a branch of TITAN v1.2.0–v1.2.2, run under PyPy. In public v1.2.2, and in its port here, their parameters give outbreaks about 10% larger than theirs; the act scale refitted to 0.197–0.199 closes the gap at month 60, and on the authors' networks the port then follows their runs month by month (within |z| < 1.9), but only the branch can say where the difference lies.
- Runs cannot match one by one, even with the authors' seeds: transmission draws follow the order in which the branch created the ties, which the edgelists do not record. Runs on the same network with the same initial infection agree only in part: rank correlation 0.48 between v1.2.2 with the authors' seeds and the authors' runs, 0.43 between this reproduction's model (other seeds) and the authors' runs, mostly through the initial infection's sex. With the run seeds shifted by one, v1.2.2 draws another initial infection in 98% of runs and the correlation falls to 0.08.
- The paper's stated 1.7% testing is neither the parameter file's 2.02% nor the inferred 3.4%; the supplement's mean of 176 (an earlier calibration stage) conflicts with Figure S7.
- Unfiltered networks carry about 3 more ties than the authors' (994.3 against 991.3) and the filter counts all ties, so 52.8% pass it against their 55.6%; the filtered ties match, and the reproduction's filter gives the authors' pass/fail flag on all 2,000 of their networks. The authors' injection curves dip at degrees 24–25, which uniform draws within the 16–25 bin cannot produce.

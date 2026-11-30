# Reproduction: Singleton et al. (2021)

Singleton AL, Marshall BDL, Bessey S, Harrison MT, Galvani AP, Yedinak JL, Jacka BP, Goodreau SM, Goedel WC. Network structure and rapid HIV transmission among people who inject drugs: A simulation-based analysis. *Epidemics* 2021;34:100426. [Paper](https://doi.org/10.1016/j.epidem.2020.100426) · [Supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1755436520300463-mmc1.docx) · [Authors' analysis scripts](https://github.com/alyson-singleton/scott-county-scripts)

[`study.ipynb`](study.ipynb) runs everything from scratch: it builds networks with [`network.py`](network.py), keeps the first 1,000 that pass the authors' filter, runs this repository's TITAN for 60 months on each ([`simulate.py`](simulate.py)), and compares every published result ([`compare.py`](compare.py)). [`study.html`](study.html) is the executed export. On this combined branch, `../titan` adds only the opt-in `triadic_closure.prob` parameter (default `0`, leaving default behavior unchanged); `simulate.py` overrides four methods at runtime (see [Runtime overrides in TITAN](#runtime-overrides-in-titan)).

## Run

From this folder, with Python 3.12 (tested) or 3.9 and later:

```sh
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python build_notebook.py --run      # writes and executes study.ipynb, exports study.html
```

The same without Jupyter:

```sh
PYTHONHASHSEED=0 python simulate.py --workers 16   # output/calibration.csv, output/runs.csv
python compare.py                                   # output/comparison/*.csv
```

`simulate.py` imports `titan` from this repository. Results are deterministic for a given seed.

`network.build_network(..., closure, order)` and `simulate.py --closure P --order Sex,SexInj,Inj` add the triadic closure of the transitivity extension ([`../transitivity`](../transitivity), `reproduction_model.py`). With the defaults (no closure, injection ties first) the networks and runs are the ones reported here, unchanged.

## Files

| File | Contents |
|---|---|
| `network.py` | Network rules: supplement plus the rules recovered from Figures S4–S6. |
| `simulate.py` | Puts each network into TITAN, applies the transmission, testing and treatment rules, calibrates one value to Figure S7, runs 1,000 outbreaks. |
| `compare.py` | Every published statistic against the runs, with verdicts. |
| `build_notebook.py` | Writes (and with `--run` executes) `study.ipynb`. |
| `data/effective_degree_steps.csv` | Partner-target step functions: published (Figures S1–S3) and effective values. |
| `data/figure_s4_s6_curves.csv` | The authors' 2,000 simulated degree curves, extracted from the vector Figures S4–S6. |
| `data/figure_s7.csv`, `data/table2.csv` | Figure S7 histogram (exact, from the vector figure) and Table 2. |
| `data/figure3_4_lines.csv` | The 12 regression lines of Figures 3 and 4, digitized. |
| `output/` | Calibration, the 1,000 runs, comparison tables. |
| `previous_version/` | The earlier reproduction (scripts, notebook and outputs) for comparison. |

## Results

1,000 runs (`output/runs.csv`); verdicts and intervals in `output/comparison/`. The previous version is in `previous_version/`.

| | Paper | This reproduction | Previous version |
|---|---|---|---|
| Median cases | 156 | 157.5 (95% CI 148.5–164) | 168 |
| SD | 87.4 | 84.8 (82.5–87.0) | 90.2 |
| Range | 1–273 | 1–283 | 1–254 |
| Runs below 20 cases | 23.1% | 21.7% (19.2–24.4) | 29.6% |
| Mean of runs with 20 or more | 165 | 166.7 (162.4–170.7) | 177 |
| Months with most infected on ART, runs below 20 | 46.7% | 47.1% (42.0–52.1) | 37.6% |
| Months with most infected on ART, runs with 20 or more | 2.9% | 0.9% (0.5–1.2) | 29.6% |
| Figure S7, 20 bins | | two-sample χ² 26.0 (df 19), p = 0.13 | not tested |
| Agents with a tie | 421 (SD 6.6), 385–435 | 420.6 (6.3), 395–437 | 415.3 (7.9) |
| Ties | 950 (38.5), 821–1,003 | 948.1 (38.4), 822–1,003 | 943.3 (42.6) |
| Components | 4.1 (2.3), 1–16 | 4.2 (2.2), 1–16 | 3.0 (1.5) |
| Main component | 413.7 (8.2), 380–431 | 413.2 (7.9), 385–431 | 411.0 (8.2) |
| Other Table 2 measures (7) | | all within the printed rounding | within 1.3 SD |
| Figures S4–S6, mean count per degree (69 cells) | 2,000 curves | sexual and sexual-injection \|z\| ≤ 1.6; injection \|z\| ≤ 2.8 except degrees 24–25 (3.1–3.5) | up to \|z\| ≈ 110 |
| Figure 3 regression slopes (9) | digitized | all \|z\| < 1.4 | signs only |
| Figure 4 regression slopes (3) | digitized | all \|z\| < 1.8 | signs only, other variables |

Every published value is matched within sampling error (outbreak statistics and slopes compared as two estimates from 1,000 runs each) except one: the share of months with most infected people on ART in runs of 20+ cases, 0.9% against 2.9% (about one month per run). Under the ART cap such months occur only while a handful of people are infected, so the gap points to a slightly longer early phase in the authors' runs.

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

**Stated in the paper or supplement:** 440 agents, 57.7% male, 84.7% PWID, no HIV; injection targets from Figure S1; highest target first, one tie type at a time, partners below their own target; agents with a tie within 10% of 420 and ties within 10% of 913; 60 months on a static network; 34% of injection acts shared; 13 condomless sex acts per partner per month; testing rises to 7.3% after ten diagnoses; injection acts per month calibrated.

**Recovered from the published figures:** injection and sexual bins as observed counts over 360 PWID (Figures S1–S2 print three decimals; the top injection bin is 6/360 = 0.0167); effective sexual-injection bins and a sexual 3–4 bin of 0.0011, which is 4/3600 where the observed share is 4/360 (Figures S4–S6); a PWID's sexual partner is a non-PWID; no redraw of all-zero targets; top injection bin 26–54; ties 821–1,003 and the first 1,000 networks kept (Figures S4–S6, Table 2); initial case with 8+ injection partners (Figure 4a); per-person injection-act multiplier, exponential with median 1, matching the supplement's "150 (IQR 60–300)" (Figure S7); testing 3.4% per month (Section 3.2; base model); ART capped at 41% (men) and 47% (women) of the diagnosed (Section 3.2; base model).

**From the base model (TITAN 2019, commit `5157906`; TITAN 2020):** per-act risk 0.007 (injection) and 0.001 (sex) by ART adherence level; ×4.3 in the month of infection and the next; ×0.47 once diagnosed (without it the fit is far worse); 40.5% adherent; at least one injection act per partnership-month; sex acts drawn twice from Poisson (as TITAN does).

**Calibrated:** 3.64 injection acts per partnership per month for the median person: the vertex of a quadratic fitted to the Figure S7 χ² over 2,000 separate runs per grid value (the curve is flat near its minimum).

## Runtime overrides in TITAN

`simulate.py` does not edit `../titan` on disk, but overrides four TITAN methods at import time to match the 2019–2020 base model without changing TITAN 3.3.2 globally:

- `HIV.get_transmission_probability` — uses the 2019 per-act risks by ART adherence level (levels 0–5), the two-month acute multiplier (×4.3), and the ×0.47 diagnosis risk reduction.
- `HAART.initiate` — assigns the 2019 adherence level (`5` if adherent, otherwise uniform `1–4`) alongside TITAN's coverage cap.
- `Injection.get_num_acts` — applies the per-person exponential act multiplier and the 2019/2020 minimum of one injection act per discordant partnership-month.
- `TITAN.make_agent_zero` — wraps TITAN's agent-zero selection to record which agent was initially infected.

Because these patches apply at import time, do not import `reproduction/simulate.py` in the same Python process as unmodified TITAN simulations.

## What is fitted vs. what is tested

Not every comparison in [Results](#results) is an independent held-out check:

- **Fitted parameters (8 continuous values):** 6 effective sexual-injection target-bin probabilities and 1 sexual 3–4 bin probability (fitted to the authors' 2,000 realized curves in Figures S4–S6), plus 1 median injection-act rate (fitted to Figure S7). Matching Figures S4–S6 and Figure S7 is therefore a goodness-of-fit check rather than an out-of-sample test.
- **Model/discrete choices informed by the published results or 2019 base model:** exponential per-person injection-act multiplier (matching the supplement's 150 IQR 60–300), 3.4% baseline monthly testing (inferred from the 46.7% ART-time statistic in small runs and the 2019 base model), 41%/47% ART coverage cap, ≥10 diagnosis alert threshold, PWID-to-non-PWID sexual pairing, and ≥8 injection partners for agent zero.
- **Held-out tests (not fitted directly):** the 7 structural measures of Table 2 (density, betweenness, distance, diameter, centralization, two-core, transitivity), connected components and agents with a tie, the remaining outbreak statistics (SD, range, share below 20, mean of 20+ runs, majority-treated time in 20+ runs), and all 12 regression slopes of Figures 3 and 4.

## What the published material cannot settle

- The authors' code and seeds are not public, so runs cannot match one by one; 115 of their 2,000 networks recur 2–4 times (seed reuse), which this reproduction does not copy.
- Some alternatives fit equally well, within run-to-run noise, so the 2019/2020 code or the supplement decides: counting injection partners (not all partners) for the initial case, a two-month acute window, an exponential (not lognormal, σ≈1) act multiplier, and the minimum of one act.
- The effective partner-target bins are fitted to Figures S4–S6, not read from the code; the published Figures S2–S3 show the intended inputs.
- The paper's stated 1.7% testing and the supplement's mean of 176 conflict with its own results; the reproduction follows the results.
- Unfiltered networks carry about 3 more ties than the authors' (994.3 against 991.3) and the filter counts all ties, so 53% pass it against their 58%; the filtered ties match. The authors' injection curves dip at degrees 24–25, which uniform draws within the 16–25 bin cannot produce.

# Extension: triadic closure to match the observed transitivity

Course-project extension of Singleton et al. (2021), *Network structure and rapid HIV transmission among people who inject drugs: A simulation-based analysis*, Epidemics 34:100426 ([paper](https://doi.org/10.1016/j.epidem.2020.100426)). Task from the project plan: *form more closed triangles, to match the transitivity of the observed network*.

Branch `junyeji/transitivity` started from `main`, independent of the reproduction (`junyeji/reproduction`): it adds one option to TITAN and an analysis in this folder. Branch `junyeji/transitivity-reproduction` merges both and repeats the analysis in the reproduction's model ([section 3](#3-in-the-reproductions-model)).

## The question

The paper's 1,000 simulated networks match the observed Scott County contact-tracing network (Campbell et al. 2017) on most of Table 2, but not on transitivity, the share of connected triples that are closed triangles: **0.025** (SD 0.004, range 0.014–0.039) against **0.166** observed. Three related measures are also off: mean geodesic distance (3.6 vs 4.1), mean betweenness (0.006 vs 0.008) and diameter (7.7 vs 9). In the paper's partnering algorithm every partner is drawn at random from the eligible agents, so triangles form only by chance.

Can a partnering rule that closes triangles reach the observed transitivity while keeping the degree distributions the paper calibrated? And what does the clustering do to the outbreaks?

## What changed in TITAN

One new parameter, `partnership.network.triadic_closure.prob` (default 0), in [`titan/params/partnership.yml`](../titan/params/partnership.yml), applied in `partnering.select_partner` ([`titan/partnering.py`](../titan/partnering.py)):

> With this probability, an agent who already has partners only considers the eligible partners of its partners (through ties of any type), so the new tie closes a triangle. If none of them is eligible, it considers all eligible agents as usual.

Targets and eligibility rules are untouched, so agents end up with the same number of partners. Only *who* they partner with changes. With the default of 0 no random number is drawn, so existing runs are bit-for-bit unchanged. All TITAN unit and deterministic tests pass, including 7 new tests in `tests/partnering_test.py` and `tests/population_test.py` (an existing unseeded stochastic integration test, `test_prep_coverage`, is intermittent on `main`). The option applies wherever TITAN forms partnerships, including dynamic networks (`static_network: false`).

## Model

| | |
|---|---|
| Network ([`network.py`](network.py)) | The supplement's rules: 440 agents (57.7% male, 84.7% PWID); partner targets from the step functions of Figures S1–S3; one tie type at a time, highest target first, each partner drawn among agents below their own target; networks kept with 378–462 agents with a tie and 821–1,004 ties (the supplement's ±10%; the authors' script, released later, keeps 379–461 and 821–1,003). Every partner is picked by TITAN's `select_partner`, so the closure option applies. |
| Not stated in the paper | Sexual-only ties join a PWID and a non-PWID, and tie types form sexual → sexual-injection → injection. Without the first rule the networks have 10.4 components and a main component of 387 against the paper's 4.1 and 414. The order makes no difference without closure. Both are tested in the sensitivity table below. |
| Outbreaks ([`experiment.py`](experiment.py), [`params/scott_reduced.yml`](params/scott_reduced.yml)) | Plain TITAN with the paper's stated values: 60 months on a static network; one initial infection with 8+ injection partners (Figure 4a); 34% of injection acts shared; 13 condomless sex acts per partnership-month; testing 1.7% per month, 7.3% once 10 people are diagnosed. Everything else comes from TITAN's Scott County setting. Injection acts per partnership-month are calibrated so the median outbreak has 156 infections (the paper's median), on separate network seeds. |

## Results

**Summary.** Without closure, the networks reproduce the paper's Table 2 (transitivity 0.026 against the paper's 0.025). With full closure, transitivity is 0.155 (95% of networks 0.113–0.203), so the observed 0.166 falls inside the simulated range. On the way, mean distance and betweenness reach their observed values, and degree distributions and network size do not change. With the same transmission, the more clustered networks give smaller outbreaks (median 129 against 154) whose growth comes earlier. Matching the paper's outbreak size with realistic clustering takes 11% more injection per partnership. The reproduction's model gives the same picture (section 3): about 13–21% more injection to match the baseline median (16–26% under Figure S7 histogram calibration), earlier growth, and in addition the paper's outbreak-size distribution (Figure S7) can no longer be reproduced and the Figure 3 transitivity slope reverses sign once the networks are as clustered as the observed one.

### 1. Networks: closure reaches the observed transitivity

![Table 2 measures against the closure probability](output/figures/network_measures.svg)

*Table 2 measures of the main component, 1,000 accepted networks per closure probability (line: mean; band: middle 95%). Grey dot: the paper's simulated networks. Dark line: the observed network.*

| Measure | Observed | Paper's model | No closure | Full closure | Full closure: networks ≥ observed |
|---|---|---|---|---|---|
| Transitivity | 0.166 | 0.025 (0.004) | 0.026 (0.004) | **0.155 (0.022)** | 29% |
| Mean geodesic distance | 4.1 | 3.6 (0.1) | 3.59 (0.11) | 4.36 (0.27) | 84% |
| Mean betweenness | 0.008 | 0.006 (0.0002) | 0.0063 (0.0003) | 0.0083 (0.0007) | 64% |
| Diameter | 9 | 7.7 (0.61) | 7.5 (0.6) | 10.9 (1.7) | 97% |
| Proportion in 2-cores | 0.192 | 0.205 (0.025) | 0.201 (0.022) | 0.220 (0.027) | 85% |
| Degree centralization | 0.126 | 0.110 (0.013) | 0.115 (0.012) | 0.116 (0.012) | 14% |
| Density | 0.011 | 0.011 (0.0006) | 0.0109 (0.0006) | 0.0111 (0.0006) | 54% |
| Size of main component | 411 | 413.7 (8.2) | 410.3 (7.0) | 407.3 (8.0) | 37% |
| Connected components | 4 | 4.1 (2.3) | 3.6 (1.6) | 4.3 (1.9) | 63% |
| People with a tie | | 421 (6.6) | 417.1 (5.8) | 416.9 (5.7) | |
| Ties | | 950 (38.5) | 921.1 (45.5) | 921.2 (45.5) | |

*Mean (SD). "Paper's model" is the paper's Table 2. Every closure probability is in [`output/summary.md`](output/summary.md).*

- **Without closure, this model is the paper's model.** Every Table 2 mean is within one published SD once accounting for the paper's printed rounding (mean betweenness 0.0063 sits inside the 3-decimal rounding interval of 0.006, 0.0055–0.0065).
- **Transitivity rises almost linearly with the closure probability.** It goes from 0.026 to 0.096 at 0.5 and 0.155 at 1. Triangles per network go from 96 to 564, and mean local clustering from 0.04 to 0.27. Without closure no network comes near the observed value (the highest is 0.041). With full closure it is well inside the range (0.092–0.246).
- **Distance and betweenness follow.** Besides transitivity, these are the two measures whose observed values lie outside the paper's simulated range. At closure 0.8–0.9, mean distance is 4.13–4.25 (observed 4.1) and mean betweenness 0.0077–0.0080 (observed 0.008). Diameter passes the observed 9 at about 0.65 and reaches 10.9 at full closure. Ties that close triangles replace random shortcuts, so paths get longer.
- **Degrees and size stay the same.** Realized degree distributions are identical (below). Each tie type fills the same share of partner targets with and without closure (injection 100%, sexual-injection 84%, sexual 74%). People, ties, density and centralization do not move, and the main component loses 3 people at full closure.

![Realized degree distributions without and with full closure](output/figures/degree_distributions.svg)

**Why full closure stops at 0.155.** Under the paper's rule (highest target first), the agents with the most partners pick all of them before anyone else has partners, so their ties are random. Triangles around them can only close later, when their partners look for more partners. The seeking order shapes the clustering more than anything else. With *lowest* target first (not the paper's rule), the same targets give transitivity 0.179 with no closure at all and 0.286 with full closure, because the agents with the most partners seek last and can mostly find only each other. That order also breaks the rest of the network: 888 ties, 14 components, a main component of 387, diameter 12.9. Within the paper's rules, forming injection ties first caps closure at 0.143. Letting sexual-only ties join any man and woman (two PWID or two non-PWID included) raises it to 0.163, but leaves 11 components and a main component of 384.

| Network rules (500 networks each) | Closure | Transitivity (SD) | Ties | Components | Main component | Distance | Diameter |
|---|---|---|---|---|---|---|---|
| Chosen rules | 0 | 0.026 (0.005) | 923.4 | 3.5 | 410.2 | 3.58 | 7.5 |
| | 1 | 0.154 (0.022) | 923.5 | 4.2 | 407.3 | 4.35 | 11.0 |
| Injection ties first | 0 | 0.026 (0.005) | 923.4 | 3.6 | 410.1 | 3.58 | 7.5 |
| | 1 | 0.143 (0.019) | 923.5 | 4.4 | 406.3 | 4.19 | 10.1 |
| Any opposite-sex sexual partner | 0 | 0.026 (0.005) | 928.8 | 10.4 | 386.7 | 3.46 | 7.5 |
| | 1 | 0.163 (0.022) | 929.0 | 11.1 | 384.2 | 4.26 | 11.0 |
| Lowest target first (not the paper's rule) | 0 | 0.179 (0.037) | 888.3 | 14.3 | 386.8 | 4.62 | 12.9 |
| | 1 | 0.286 (0.029) | 886.8 | 15.6 | 381.1 | 4.92 | 13.3 |

### 2. Outbreaks: clustering means smaller outbreaks that grow earlier

Injection acts are calibrated to the paper's median outbreak (156 infections): 3.49 per partnership-month without closure (median 157 on the calibration seeds) and 3.88 with full closure (156). Each row below is 1,000 runs on the evaluation networks.

| Closure | Injection acts | Transitivity | Median infections (95% CI) | Runs < 20 infections | Mean of runs ≥ 20 | Month of 10th diagnosis* |
|---|---|---|---|---|---|---|
| 0 | 3.49 | 0.026 | 154 (150–158) | 10.1% | 151 | 33 |
| 0.25 | 3.49 | 0.064 | 153 (147–157) | 12.0% | 150 | 32 |
| 0.5 | 3.49 | 0.096 | 150 (145–154) | 11.5% | 146 | 31 |
| 0.75 | 3.49 | 0.126 | 147 (144–152) | 11.8% | 144 | 31 |
| 1 | 3.49 | 0.155 | 129 (124–133) | 14.2% | 131 | 32 |
| 1 | 3.88 (recalibrated) | 0.155 | 158 (154–160) | 10.6% | 152 | 28 |

*\*Median among runs that reach 10 diagnoses (80–85% of runs), when testing rises from 1.7% to 7.3% a month.*

![Outbreaks against the closure probability](output/figures/closure_and_outbreaks.svg)

- **With the same transmission, clustering shrinks the outbreak.** Paired seeds give each closure level the same people and partner targets. On 999 such pairs, full closure gives 23 fewer infections per run (95% CI 18–28; Wilcoxon p = 1e-20), and the median falls from 154 to 129 (−16%). Slightly more outbreaks die out early (10% → 14% of runs), and established outbreaks are smaller (151 → 131). Most of the drop comes between closure 0.75 and 1, where distance and diameter also climb fastest.
- **Matching the paper's outbreak size with realistic clustering takes 11% more injection** (3.88 against 3.49 injection acts per partnership-month, 34% of them with a shared syringe). The paired difference is then +0.1 infections (−4.8 to +5.1). In this model, calibrating on networks with the paper's low clustering therefore puts per-partnership injection frequency about a tenth too low.
- **Clustered outbreaks grow earlier.** Among outbreaks of 20 or more, the typical outbreak has reached 25% of its final count by month 24 with full closure, against 19% without (30% with recalibrated acts). At the same final size (recalibrated acts), the median outbreak has 38 infections by month 24 against 22, and the tenth diagnosis, when testing rises to 7.3%, comes at month 28 instead of 33. This fits infection moving quickly through the closed clusters around the first case, then slowly between clusters along the longer paths.

![Distribution of outbreak sizes](output/figures/outbreak_sizes.svg)

![Cumulative infections by month](output/figures/epidemic_curves.svg)

### 3. In the reproduction's model

Sections 1–2 use this folder's own model. Here the same closure rule runs inside the reproduction (`junyeji/reproduction`), whose networks and outbreaks match every published result of the paper but one. Its network rules, its outbreak model (per-person injection frequency, the 2019–2020 transmission rules) and its Figure S7 calibration are unchanged ([`reproduction_model.py`](reproduction_model.py), output in [`output/reproduction_model/`](output/reproduction_model/summary.md)). Without closure, the rerun equals the reproduction's committed 1,000 runs column for column.

**Networks.** With the reproduction's order (injection ties first), full closure raises transitivity from 0.025 to 0.155 (95% of networks 0.122–0.196; 28% reach 0.166), as in section 1. With injection ties last, as in this folder's model, closure **0.94** gives a mean of **0.165** (0.1655, 95% of networks 0.126–0.208), matching the observed 0.166. Mean distance rises from 3.61 to 4.22 (full closure) or 4.40 (closure 0.94), against 4.1 observed. Betweenness rises from 0.0063 to 0.0079 or 0.0083 (0.008 observed), and diameter from 7.7 to 10.2 or 11.0 (9 observed). Network size, ties, density and centralization stay the same.

![Table 2 measures in the reproduction's networks](output/reproduction_model/figures/network_measures.svg)

**Outbreaks.** The comparison in section 2 holds. The reproduction adds two findings: with realistic clustering it can no longer reproduce the paper's outbreak-size distribution (Figure S7), and the Figure 3 transitivity slope reverses sign while the distance, betweenness and diameter slopes flatten.

| Condition (1,000 runs each) | Closure | Injection acts | Transitivity | Median infections (95% CI) | < 20 infections | Mean of runs ≥ 20 | Figure S7 test p | Published results reproduced* |
|---|---|---|---|---|---|---|---|---|
| No closure (the reproduction) | 0 | 3.64 | 0.025 | 158 (148–164) | 21.7% | 166.7 | 0.13 | 20/21 |
| Full closure, same acts | 1 | 3.64 | 0.155 | 127 (117–134) | 22.2% | 140.7 | < 0.001 | 10/21 |
| Full closure, recalibrated to Figure S7 | 1 | 4.23 | 0.155 | 164 (156–170) | 19.5% | 166.8 | 0.001 | 12/21 |
| Injection ties last, no closure | 0 | 3.64 | 0.025 | 158 (146–164) | 21.8% | 164.2 | 0.31 | 20/21 |
| Injection ties last, closure 0.94, same acts | 0.94 | 3.64 | 0.165 | 115 (108–122) | 25.3% | 134.6 | < 0.001 | 10/21 |
| Injection ties last, closure 0.94, recalibrated | 0.94 | 4.60 | 0.165 | 168 (163–174) | 18.2% | 171.7 | < 0.001 | 10/21 |

*\*Verdicts of the reproduction's `compare.py`: the 8 outbreak statistics of Section 3.2, the Figure S7 histogram, and the 12 regression slopes of Figures 3–4. Closure 0.25–0.75 and the paired tests are in [`output/reproduction_model/summary.md`](output/reproduction_model/summary.md).*

![Outbreak sizes in the reproduction's model](output/reproduction_model/figures/outbreak_sizes.svg)

![Outbreaks against the closure probability in the reproduction's model](output/reproduction_model/figures/closure_and_outbreaks.svg)

- **Clustering shrinks outbreaks with the same transmission.** At the reproduction's calibrated 3.64 injection acts per partnership-month, the median falls from 158 to 127 with full closure. Paired on the same people and targets, that is 21.5 fewer infections per run (95% CI 15.7–27.5). With injection ties last at the matched closure, the median falls to 115 (28.1 fewer, 22.6–33.7). Early die-outs barely move (22% of runs, 25% at the matched closure); the established outbreaks are smaller (mean 167 → 141 and 135).
- **Recalibrating takes ~13–21% more injection to match the median (16–26% under Figure S7 shape calibration).** Fitting the whole Figure S7 histogram again, the reproduction's calibration picks 4.23 acts with full closure (+16%) and 4.60 with the matched closure (+26%), against 3.64. Because Figure S7 calibration fits the bimodal shape rather than the median alone, it pushes evaluation medians slightly above baseline (164 and 168 against 158; paired mean difference +3.5, p = 0.37 for full closure and +11.4, p = 0.00019 for the matched closure). Interpolating from the calibration grids, matching the baseline median (~156) requires roughly 4.1 acts (+13%) with full closure and 4.3–4.4 acts (+18–21%) with the matched closure.
- **But no injection rate reproduces Figure S7 with realistic clustering.** The best fit to the published histogram is about twice as far off as without closure: χ² 124–131 on the calibration grid against 56. The two-sample test rejects (p ≤ 0.001). Clustered outbreaks die out early less often (18–20% of runs below 20 infections, against the paper's 23%) and bunch more tightly (SD 80–82 against 87). The paper's outbreak distribution fits networks with its own low clustering.
- **Figure 3's slopes flatten and transitivity reverses sign.** Across the recalibrated clustered runs, the published regression slopes for betweenness, distance, diameter and transitivity all fail the slope-equality check (|z| = 3–15), for two distinct reasons:
  - *Betweenness, distance and diameter keep their negative direction but flatten:* betweenness and distance remain significantly negative in every condition (95% CI excludes 0; |z| = 4.8–8.4), and diameter remains negative (95% CI excludes 0 under full closure, includes 0 in the late matched runs; |z| = 3.2–4.6). Because clustering widens the SD of these metrics by ~1.8–2.5× while outbreak sizes stay bounded, OLS slopes shrink by half to two-thirds.
  - *Transitivity reverses sign:* the slope flips from +1,700 (at low random-graph clustering, where transitivity tracks density) to **−344** (full closure) and **−722** (matched closure, both 95% CIs excluding 0; |z| = 10.9 and 14.6). Once clustering varies around realistic values, more clustered networks have smaller outbreaks.
  - *Against the authors' own runs:* their per-run data, released in December 2026, give the exact slopes (transitivity +2,157, SE 697, where the digitized line reads +1,700). Counting the standard errors of both sets of runs, the gaps shrink but the same slopes fail: transitivity |z| = 3.5 and 4.1, distance 3.6 and 4.1, betweenness 3.0 and 3.5; diameter 1.8 and 2.2 (`comparison/authors_slopes.csv` of each condition).
- **Clustered outbreaks grow earlier.** Under recalibrated acts, the median outbreak has 35 (full closure, paired total-size difference +3.5, p = 0.37) or 46 (matched, where recalibrated runs are slightly larger overall) infections by month 24, against 23–24 without closure. The tenth diagnosis comes at month 21 or 20 instead of 24, and established outbreaks (≥ 20 cases) have reached 35% or 39% of their final count by month 24, against 25–26% (and 30–34% even without recalibrating injection acts).

![Cumulative infections by month in the reproduction's model](output/reproduction_model/figures/epidemic_curves.svg)

### Limitations

- **Full closure, not a fitted probability.** Mean transitivity 0.166 is just out of reach (0.155 at full closure), although the observed value is well inside the simulated range. Distance and betweenness fit best at 0.8–0.9 and diameter at about 0.65, so no single probability matches every measure. Real clustering also comes from shared settings, such as people who inject together in groups, which closing one triangle at a time does not capture.
- **Outbreak model.** This is plain TITAN with the paper's stated values, calibrated to the median only. It has fewer early die-outs than the paper (10% of runs below 20 infections, against 23%), and its large outbreaks peak lower (about 170 against 200; left panel of the outbreak-size figure), because every partnership injects at the same rate. The reproduction branch, which adds per-person injection frequency and the 2019–2020 transmission rules, matches both. Section 3 repeats the comparison in the reproduction's model, with the same conclusions.
- **Closure rule.** Partners of partners are drawn uniformly. Other rules, such as weighting by the number of shared partners, are not explored here.
- **Static network** over five years, as in the paper.

## How this fits with the other pieces

- **Reproduction** (`junyeji/reproduction`). Its `network.py` picks partners itself with numpy, not through TITAN, so on the combined branch it has the same rule as an option (`closure`, `order`; `simulate.py --closure --order`), and `reproduction_model.py` repeats the analysis there (section 3). With the defaults its networks and runs are unchanged.
- **Forming new edges during the simulation** (Richard, Cameron). If that runs through TITAN's own partnering (`static_network: false`), `partnership.network.triadic_closure.prob` applies to the new ties too.

## Run

From this folder, with Python 3.9 or later (tested with 3.12):

```bash
python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
```

```bash
python experiment.py all --workers 16
```

```bash
python figures.py
```

```bash
python reproduction_model.py all --workers 16
```

```bash
python -m pytest test_analysis.py test_reproduction_model.py
```

`experiment.py all` takes about 10 minutes on 16 cores (networks 1 minute, sensitivity 1 minute, outbreaks about 8) and `reproduction_model.py all` about 30 (it runs `../reproduction/simulate.py` and `compare.py` for each condition, with the reproduction's own requirements). Results are deterministic for a given seed. `figures.py` writes `output/figures/*.svg` and `*.png` and `output/summary.md`; `reproduction_model.py` writes everything under `output/reproduction_model/`. TITAN's own tests run from the repository root with `python -m pytest`.

## Files

| File | Contents |
|---|---|
| `network.py` | The Scott County networks, built inside TITAN with its partner selection |
| `metrics.py` | Table 2 measures (Supplemental Table S1 definitions) |
| `experiment.py` | Closure sweep, sensitivity, calibration and outbreaks |
| `figures.py` | Figures and `output/summary.md` |
| `reproduction_model.py` | The same analysis in the reproduction's model (section 3) |
| `test_analysis.py`, `test_reproduction_model.py` | Network rules, determinism, measures; closure in the reproduction's networks |
| `params/scott_reduced.yml` | TITAN parameters on top of the Scott County setting |
| `data/` | Published values: step functions (Figures S1–S3), Table 2, Figure S7 ([`data/README.md`](data/README.md)) |
| `output/networks.csv` | Table 2 measures of 1,000 networks per closure probability (0, 0.1, …, 1) |
| `output/degrees.csv`, `output/pass_rates.csv` | Mean agents per realized degree; share of networks kept |
| `output/sensitivity.csv` | The unstated network rules, 500 networks each |
| `output/calibration.csv` | Injection-act calibration (1,000 runs per value) |
| `output/outbreaks.csv` | 6,000 outbreaks: network measures, initial infection, cumulative infections by month |
| `output/summary.md`, `output/figures/` | All tables and figures |
| `output/reproduction_model/` | Section 3: networks, the runs and `compare.py` output of each condition (`runs/`), `summary.md`, `figures/` |

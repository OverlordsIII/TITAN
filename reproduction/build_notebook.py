"""Write study.ipynb (run it with Restart Kernel and Run All, or execute with --run)."""
import argparse
import os
import subprocess
import sys
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent

MD_INTRO = """# Singleton et al. (2021) reproduction
**Network structure and rapid HIV transmission among people who inject drugs, in TITAN.** Singleton AL, Marshall BDL, Bessey S, Harrison MT, Galvani AP, Yedinak JL, Jacka BP, Goodreau SM, Goedel WC. *Epidemics* 2021;34:100426. [Paper](https://doi.org/10.1016/j.epidem.2020.100426) · [Supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1755436520300463-mmc1.docx) · [Authors' analysis scripts](https://github.com/alyson-singleton/scott-county-scripts)

Run All builds networks with `network.py`, keeps the first 1,000 that pass the authors' filter, runs this repository's TITAN on each with the epidemic rules of the authors' parameter file (61 monthly steps, t = 0–60), and compares every published result: Table 2, Figures 3, 4 and S4–S7, and the outbreak statistics of Section 3.2. On this combined branch, `../titan` adds only the opt-in `triadic_closure.prob` parameter (default `0`, leaving default behavior unchanged); `simulate.py` replaces six TITAN methods at runtime (see `README.md`)."""

MD_EVIDENCE = """## What the published material fixes
The paper and supplement leave several rules open, and some stated values disagree with the published results. The rules below come from the published figures themselves.

1. **The network set.** The supplement's Figures S4–S6 are vector graphics that still contain the realized injection, sexual and sexual-injection degree counts of 2,000 simulated networks (`data/figure_s4_s6_curves.csv`). The counts cover the main component. Keeping the networks with 821–1,003 ties and taking the first 1,000 gives ties 948 ± 40 (range 821–1,003) and a main component of 413.7 ± 8.1 (range 380–431): Table 2 and Section 3.1 exactly. The authors' own analysis script for the January 2020 draft also filters 1,200 runs and keeps the first 1,000.
2. **Partner targets.** Those curves cannot come from the targets drawn in Figures S2–S3: they contain 11.2 agents per network with four sexual-injection partners, against at most 2.2 targets of four or more, and only 0.4 agents with three or four sexual partners against 3.9 targets. Effective sexual-injection bins, a sexual 3–4 bin of 0.0011, sexual ties between a PWID and a non-PWID only, and no redraw of all-zero targets reproduce all three curve sets, the components (4.1 ± 2.3, range 1–16) and the agents with a tie (421 ± 6.6).
3. **The initial infection.** In Figure 4a its degree is an integer from 8 to 55 in every run, so it was not a random PWID: TITAN's agent-zero feature with at least 8 injection partners. Figure 4c's "geodesic distance" takes only the values 4–7: it is the eccentricity, as in the authors' script.
4. **Injection frequency varies between people.** With every initial case holding 8+ partners, 19% of runs still end with 7 or fewer cases, also when the initial case has 30–55 partners. A per-person multiplier on injection acts does this: exponential with median 1, whose quartiles (0.41, 1, 2) are those of the supplement's injection frequency, 150 per month with interquartile range 60–300.
5. **Testing and treatment.** Section 3.2: in runs under 20 cases, most infected people were on treatment 46.7% of the time, but only 2.9% in larger runs. Read as more than half treated, the first needs at least 2.3% testing per month even if every small run had a single case, so the stated 1.7% cannot produce it; the 2019 base model used 3.4%. The second needs treatment capped below half of the diagnosed: TITAN's coverage cap at the base model's 41% (men) and 47% (women), defined there as the proportion of diagnosed people on ART.

The authors' files, released in December 2026, settle the rest (see `README.md` and `authors_model/`). Points 1–3 are their rules. Points 4–5 are not: their parameter file gives an infected man 75 × *c* injection acts per partnership-month and an infected woman 5 × *c*, so the variation of Figure S7 comes mostly from the initial infection's sex (87% of their runs below 20 cases started from a woman), not from a per-person multiplier; it tests 2.0% a month, caps ART at 70% of the diagnosed and traces partners from the 11th diagnosis. Their script counts months with at least half of the infected on ART (ART / HIV ≥ 0.5, months 0–60), the definition compared below. The model now applies the parameter file's epidemic rules, as TITAN v1.2.2 does, with only the injection act scale *c* recalibrated (0.199 against the file's 0.21; public v1.2.2 runs about 10% faster than the authors' branch). The rules inferred above remain as `simulate.py --rules inferred` (`output/inferred/`): they match the outcome distribution too, but give 60.5% of small-run months half treated against 46.7% and run 30–40% ahead of the authors' runs in months 6–24."""

MD_ASSUMPTIONS = """## Model
| | Rule | Source |
|---|---|---|
| Population | 440 agents, 57.7% male, 84.7% PWID in both sexes, no HIV | Supplement |
| Targets | Injection: observed counts behind Figure S1 (top bin 26–54). Sexual: Figure S2 with the 3–4 bin at 0.0011. Sexual-injection: effective bins fitted to Figure S6. Non-PWID: one sexual partner. All-zero PWID stay isolated. | Supplement; Figures S4–S6; confirmed by the authors' parameter file |
| Partnering | Highest target first, one tie type at a time (injection, sexual-injection, sexual), partners below their own target, one tie per pair. A PWID's sexual partner is a non-PWID. | Supplement; Figures S4–S6; the authors' parameter file |
| Selection | Consecutive network seeds; keep 379–461 agents with a tie and 821–1,003 ties; first 1,000 kept | Section 2.2, 3.1; Figures S4–S6; the authors' script |
| Time | 61 monthly steps (t = 0–60), static network, no deaths | The authors' parameter file |
| Initial case | Random agent with 8+ partners in ties allowing injection, infected at t = 0 | Figure 4a; the authors' parameter file |
| Injection | max(1, Poisson(*n* × *c*)) acts per partnership per month, *n* = 75 if the infected partner is a man, 5 if a woman; 17% (man) or 32.1% (woman) shared; per-act risk 0.006, lower on ART; *c* calibrated to Figure S7 (file: 0.21) | The authors' parameter file; Figure S7 |
| Sex | Poisson(Poisson(13)) acts per partnership per month; condoms in 10% (man) or 20% (woman); per-act risk by the uninfected partner's sex and role (sex roles 50/50 within each sex); ×0.3 and more condom use once diagnosed | The authors' parameter file |
| Acute | ×4.3 in the month of infection and the next | The authors' parameter file |
| Testing | 2.02% (men), 2.0% (women) per month; from the 11th diagnosis 8% of a newly diagnosed person's partners are traced, 94.7% of traced positives diagnosed | The authors' parameter file |
| ART | Started while fewer than 70% of the diagnosed of the same sex are on ART; 40% adherent; never stopped | The authors' parameter file |"""


def code_setup():
    return '''from pathlib import Path
import os, subprocess, sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from IPython.display import display

N_RUNS = 1000
WORKERS = max(1, min(16, (os.cpu_count() or 2) - 2))
RESULTS = Path("output").resolve()
ENV = {**os.environ, "PYTHONHASHSEED": "0", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
BLUE, ORANGE, GREY = "#086784", "#9a470a", "#65777e"'''


def code_run():
    return """# Calibration on 2,000 separate runs per value, then the 1,000 evaluation runs (about 5 minutes on 16 cores).
# REUSE_OUTPUTS=1 re-renders from the existing output/ instead of simulating again.
if os.environ.get("REUSE_OUTPUTS") != "1" or not (RESULTS / "runs.csv").exists():
    subprocess.run([sys.executable, "simulate.py", "--runs", str(N_RUNS), "--workers", str(WORKERS),
                    "--out", str(RESULTS)], check=True, env=ENV)
subprocess.run([sys.executable, "compare.py", str(RESULTS / "runs.csv"), "--out", str(RESULTS / "comparison")],
               check=True, env=ENV, stdout=subprocess.DEVNULL)
runs = pd.read_csv(RESULTS / "runs.csv")
calibration = pd.read_csv(RESULTS / "calibration.csv")
comparison = {k: pd.read_csv(RESULTS / "comparison" / f"{k}.csv")
              for k in ("outbreak", "table2", "figures_3_4", "figures_s4_s6", "figure_s7")}
cases = runs.cases_including_initial
assert len(runs) == N_RUNS and runs.months.eq(61).all() and cases.between(1, runs.people).all()
display(calibration.sort_values("injection_acts")[["injection_acts", "runs", "s7_chi2", "median_cases",
                                                   "below_20_share", "max_cases", "chosen"]].round(3))"""


def code_network():
    return """t2 = comparison["table2"].set_index("metric")
display(t2[["published_mean", "published_sd", "simulated_mean", "simulated_sd", "simulated_min",
            "simulated_max", "z", "verdict"]].round(4))
curves = comparison["figures_s4_s6"]
fig, axes = plt.subplots(1, 3, figsize=(13, 3.4), layout="constrained")
for ax, (tie, label) in zip(axes, [("Inj", "injection"), ("Sex", "sexual"), ("SexInj", "sexual-injection")]):
    c = curves[curves.tie_type == tie]
    if tie == "Inj":
        c = c[c.degree <= 20]
    ax.plot(c.degree, c.published_mean, color=BLUE, lw=2.2, marker="o", ms=3, label="Authors' 2,000 networks")
    ax.plot(c.degree, c.simulated_mean, color=ORANGE, lw=1.6, ls="--", marker="s", ms=3, label="network.py, 2,000 networks")
    ax.set(xlabel=f"Realized {label} degree", ylabel="Main-component members per network")
axes[0].legend(frameon=False)
plt.show()
print("Largest |z| per tie type:", curves.groupby("tie_type").z.apply(lambda z: z.abs().max()).round(1).to_dict())"""


def code_s7():
    return """s7 = comparison["figure_s7"]
edges = np.r_[s7.left, s7.right.iloc[-1]]
fig, ax = plt.subplots(figsize=(8, 3.5), layout="constrained")
ax.stairs(s7.published, edges, label="Published (Figure S7)", color=BLUE, lw=2.2)
ax.stairs(s7.simulated, edges, label="New runs", color=ORANGE, lw=2.2)
ax.axvline(183, color="#566166", ls=":", label="Observed outbreak (183)")
ax.set(xlabel="Cumulative infections over five years", ylabel="Simulation runs")
ax.legend(frameon=False)
plt.show()
display(comparison["outbreak"].round(3))"""


def code_fig3():
    return """lines = pd.read_csv("data/figure3_4_lines.csv").set_index("panel")
names = {"components": "Connected components", "main_size": "Size of main component", "density": "Density",
         "betweenness": "Average betweenness centrality", "distance": "Average geodesic distance",
         "diameter": "Diameter", "centralization": "Centralization", "two_core": "Proportion in 2-cores",
         "transitivity": "Transitivity", "ii_degree": "Degree of the initial infection",
         "ii_betweenness": "Betweenness of the initial infection",
         "ii_eccentricity": "Geodesic distance (eccentricity) of the initial infection"}

def panel(ax, column):
    x = runs[column].to_numpy(float); y = cases.to_numpy(float)
    fit = stats.linregress(x, y)
    grid = np.linspace(x.min(), x.max(), 50)
    ax.scatter(x, y, s=6, alpha=.25, color=GREY, linewidths=0)
    ax.plot(grid, fit.intercept + fit.slope * grid, color=ORANGE, lw=2, label="New runs")
    pub = lines.loc[column]
    g = np.linspace(pub.x_min, pub.x_max, 50)
    ax.plot(g, pub.intercept + pub.slope * g, color=BLUE, lw=2, ls="--", label="Published")
    ax.set_xlabel(names[column])

fig, axes = plt.subplots(3, 3, figsize=(12, 8.5), sharey=True, layout="constrained")
for ax, column in zip(axes.flat, list(names)[:9]):
    panel(ax, column)
axes[0, 0].legend(frameon=False)
fig.supylabel("Cumulative infections")
plt.show()
r = comparison["figures_3_4"]
display(r[r.figure == 3].round(4))"""


def code_fig4():
    return """fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True, layout="constrained")
for ax, column in zip(axes, ["ii_degree", "ii_betweenness", "ii_eccentricity"]):
    panel(ax, column)
axes[0].legend(frameon=False)
axes[0].set_ylabel("Cumulative infections")
plt.show()
display(r[r.figure == 4].round(4))
print("Initial-infection degree range:", runs.ii_degree.min(), "-", runs.ii_degree.max(),
      "| eccentricity values:", sorted(runs.ii_eccentricity.unique()))"""


def code_authors():
    return """if (RESULTS / "comparison" / "authors_slopes.csv").exists():
    for name in ("authors_outbreak", "authors_slopes", "authors_distributions"):
        display(pd.read_csv(RESULTS / "comparison" / f"{name}.csv").round(4))
else:
    print("data/authors_runs.csv not found: see data/extract_authors.py")"""


def code_verdicts():
    return """summary = pd.concat([
    comparison["outbreak"].assign(group="Outbreak")[["group", "statistic", "verdict"]].rename(columns={"statistic": "item"}),
    comparison["table2"].assign(group="Table 2 and sizes")[["group", "metric", "verdict"]].rename(columns={"metric": "item"}),
    comparison["figures_3_4"].assign(group=lambda d: "Figure " + d.figure.astype(str))[["group", "panel", "verdict"]].rename(columns={"panel": "item"}),
])
display(summary.groupby(["group", "verdict"]).size().unstack(fill_value=0))"""


MD_RESULTS_HEAD = """## Network
Table 2 and the run sizes (filtered set), then the typed degree curves of 2,000 unfiltered networks against the authors' 2,000 (Figures S4–S6)."""
MD_OUTBREAK = """## Outbreaks
Figure S7 bins against the new runs, then each statistic of Section 3.2 with a 95% bootstrap interval. A run's count includes its initial case (the published minimum is 1)."""
MD_FIG3 = """## Figure 3 · Network structure and cumulative infections
Grey points and the solid line are the new runs; the dashed line is the published regression line digitized from Figure 3. *z* compares the slopes, treating the published one as an estimate of the same precision."""
MD_FIG4 = """## Figure 4 · The initial infection
Degree is the integer number of partners (8–55 in the paper); geodesic distance is the eccentricity (4–7 in the paper), as in the authors' analysis script."""
MD_VERDICTS = """## Verdicts
Counts by verdict under the rules in `compare.py`."""
MD_AUTHORS = """## Against the authors' runs
The authors' per-run data (`data/authors_runs.csv`, released December 2026) compare the runs with their 1,000 published runs rather than printed summaries: the outbreak statistics unrounded (*z* with the bootstrap standard errors of both), the exact Figure 3–4 slopes, and the distribution of every network measure (two-sample KS)."""


def build():
    nb = nbf.v4.new_notebook()
    nb.metadata["kernelspec"] = {
        "name": "python3",
        "display_name": "Python 3",
        "language": "python",
    }
    cells = [
        nbf.v4.new_markdown_cell(MD_INTRO),
        nbf.v4.new_code_cell(code_setup()),
        nbf.v4.new_markdown_cell(MD_EVIDENCE),
        nbf.v4.new_markdown_cell(MD_ASSUMPTIONS),
        nbf.v4.new_code_cell(code_run()),
        nbf.v4.new_markdown_cell(MD_RESULTS_HEAD),
        nbf.v4.new_code_cell(code_network()),
        nbf.v4.new_markdown_cell(MD_OUTBREAK),
        nbf.v4.new_code_cell(code_s7()),
        nbf.v4.new_markdown_cell(MD_FIG3),
        nbf.v4.new_code_cell(code_fig3()),
        nbf.v4.new_markdown_cell(MD_FIG4),
        nbf.v4.new_code_cell(code_fig4()),
        nbf.v4.new_markdown_cell(MD_VERDICTS),
        nbf.v4.new_code_cell(code_verdicts()),
        nbf.v4.new_markdown_cell(MD_AUTHORS),
        nbf.v4.new_code_cell(code_authors()),
    ]
    nb.cells = cells
    nbf.write(nb, HERE / "study.ipynb")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run", action="store_true", help="execute the notebook and export study.html"
    )
    parser.add_argument(
        "--reuse",
        action="store_true",
        help="with --run: reuse output/ instead of simulating",
    )
    args = parser.parse_args()
    build()
    if args.reuse:
        os.environ["REUSE_OUTPUTS"] = "1"
    if args.run:
        subprocess.run(
            [
                sys.executable,
                "-m",
                "jupyter",
                "nbconvert",
                "--to",
                "notebook",
                "--execute",
                "--inplace",
                "--ExecutePreprocessor.timeout=-1",
                "study.ipynb",
            ],
            check=True,
            cwd=HERE,
        )
        subprocess.run(
            [
                sys.executable,
                "-m",
                "jupyter",
                "nbconvert",
                "--to",
                "html",
                "study.ipynb",
            ],
            check=True,
            cwd=HERE,
        )


if __name__ == "__main__":
    main()

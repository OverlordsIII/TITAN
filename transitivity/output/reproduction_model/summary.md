# The transitivity extension in the reproduction's model

Written by reproduction_model.py.

## Baseline check

baseline: all 1000 runs and 45 columns equal ../reproduction/output/runs.csv

## Network measures (1,000 networks each)

| Measure | Observed | Paper's model | No closure | Full closure | Injection last, closure 0.94 |
|---|---|---|---|---|---|
| People with a tie |  | 421 (6.6) | 420.6 (6.3) | 417.9 (6.7) | 420.4 (6.4) |
| Ties |  | 950 (38.5) | 948.1 (38.4) | 948.3 (38.4) | 948.2 (38.4) |
| Transitivity | 0.166 | 0.025 (0.004) | 0.025 (0.004) | 0.155 (0.019) | 0.165 (0.021) |
| Mean geodesic distance | 4.1 | 3.6 (0.1) | 3.61 (0.10) | 4.22 (0.19) | 4.40 (0.25) |
| Mean betweenness centrality | 0.008 | 0.006 (0.0002) | 0.0063 (0.0002) | 0.0079 (0.0004) | 0.0083 (0.0006) |
| Diameter | 9 | 7.7 (0.61) | 7.7 (0.6) | 10.2 (1.3) | 11.0 (1.6) |
| Proportion in 2-cores | 0.192 | 0.205 (0.025) | 0.205 (0.025) | 0.217 (0.028) | 0.225 (0.029) |
| Degree centralization | 0.126 | 0.110 (0.013) | 0.110 (0.013) | 0.112 (0.013) | 0.111 (0.013) |
| Density | 0.011 | 0.011 (0.0006) | 0.0111 (0.0006) | 0.0113 (0.0006) | 0.0112 (0.0006) |
| Size of main component | 411 | 413.7 (8.2) | 413.2 (7.9) | 408.5 (8.3) | 410.7 (8.5) |
| Connected components | 4 | 4.1 (2.3) | 4.2 (2.2) | 4.9 (2.4) | 4.8 (2.4) |

## Closure sweep

| Order | Closure | Transitivity (SD) | Distance | Diameter | Betweenness | Main component | Components | Transitivity ≥ 0.166 |
|---|---|---|---|---|---|---|---|---|
| injection first | 0 | 0.025 (0.004) | 3.61 | 7.7 | 0.0063 | 413.2 | 4.2 | 0% |
| injection first | 0.1 | 0.039 (0.004) | 3.63 | 7.7 | 0.0064 | 412.8 | 4.2 | 0% |
| injection first | 0.2 | 0.052 (0.005) | 3.67 | 7.9 | 0.0065 | 412.6 | 4.2 | 0% |
| injection first | 0.3 | 0.065 (0.007) | 3.71 | 8.0 | 0.0066 | 412.2 | 4.3 | 0% |
| injection first | 0.4 | 0.078 (0.008) | 3.76 | 8.3 | 0.0067 | 411.9 | 4.4 | 0% |
| injection first | 0.5 | 0.092 (0.010) | 3.82 | 8.5 | 0.0069 | 411.3 | 4.4 | 0% |
| injection first | 0.6 | 0.104 (0.011) | 3.88 | 8.8 | 0.0070 | 410.8 | 4.6 | 0% |
| injection first | 0.7 | 0.118 (0.013) | 3.96 | 9.1 | 0.0072 | 410.2 | 4.6 | 0% |
| injection first | 0.8 | 0.131 (0.016) | 4.04 | 9.4 | 0.0074 | 409.6 | 4.7 | 2% |
| injection first | 0.9 | 0.143 (0.018) | 4.12 | 9.8 | 0.0077 | 409.1 | 4.8 | 11% |
| injection first | 1 | 0.155 (0.019) | 4.22 | 10.2 | 0.0079 | 408.5 | 4.9 | 28% |
| injection last | 0 | 0.025 (0.004) | 3.61 | 7.6 | 0.0063 | 413.2 | 4.2 | 0% |
| injection last | 0.1 | 0.042 (0.004) | 3.64 | 7.7 | 0.0064 | 413.3 | 4.1 | 0% |
| injection last | 0.2 | 0.058 (0.005) | 3.68 | 7.8 | 0.0065 | 413.2 | 4.1 | 0% |
| injection last | 0.3 | 0.074 (0.006) | 3.73 | 8.0 | 0.0066 | 413.2 | 4.1 | 0% |
| injection last | 0.4 | 0.090 (0.008) | 3.79 | 8.2 | 0.0068 | 413.1 | 4.2 | 0% |
| injection last | 0.5 | 0.104 (0.010) | 3.87 | 8.6 | 0.0070 | 413.0 | 4.2 | 0% |
| injection last | 0.6 | 0.118 (0.011) | 3.96 | 9.0 | 0.0072 | 412.6 | 4.3 | 0% |
| injection last | 0.7 | 0.132 (0.014) | 4.08 | 9.6 | 0.0075 | 412.3 | 4.4 | 1% |
| injection last | 0.8 | 0.146 (0.016) | 4.20 | 10.1 | 0.0078 | 411.8 | 4.5 | 11% |
| injection last | 0.9 | 0.161 (0.019) | 4.35 | 10.8 | 0.0082 | 410.9 | 4.7 | 38% |
| injection last | 0.94 | 0.165 (0.021) | 4.40 | 11.0 | 0.0083 | 410.7 | 4.8 | 48% |
| injection last | 1 | 0.173 (0.023) | 4.49 | 11.3 | 0.0086 | 410.2 | 4.9 | 61% |

## Injection act scale recalibrated to Figure S7 (2,000 runs per value, calibration seeds)

| condition | injection_acts | s7_chi2 | median_cases | below_20_share |
|---|---|---|---|---|
| closure_1_recalibrated | 0.231 | 90 | 161 | 0.176 |
| late_matched_recalibrated | 0.249 | 119 | 166 | 0.172 |

## Outbreaks (1,000 runs each)

| Condition | Closure | Injection act scale | Transitivity | Median infections (95% CI) | < 20 infections | Mean of runs ≥ 20 | Figure S7 p | Month of 10th diagnosis | Outbreak and Figure 3–4 results reproduced |
|---|---|---|---|---|---|---|---|---|---|
| No closure (the reproduction) | 0 | 0.199 | 0.025 | 152 (140–161) | 22.3% | 164.3 | 0.51 | 30 | 20/21 |
| closure 0.25 | 0.25 | 0.199 | 0.059 | 150 (143–157) | 21.8% | 162.7 | 0.46 | 30 | 20/21 |
| closure 0.5 | 0.5 | 0.199 | 0.092 | 142 (135–151) | 20.1% | 155.3 | 0.02 | 30 | 14/21 |
| closure 0.75 | 0.75 | 0.199 | 0.124 | 134 (126–142) | 21.1% | 147.4 | 0.00 | 31 | 11/21 |
| Full closure, same injection acts | 1 | 0.199 | 0.155 | 124 (115–130) | 23.1% | 139.7 | 0.00 | 30 | 11/21 |
| Full closure, injection acts recalibrated | 1 | 0.231 | 0.155 | 157 (148–162) | 18.7% | 162.0 | 0.03 | 28 | 13/21 |
| Injection ties last, no closure | 0 | 0.199 | 0.025 | 151 (143–157) | 20.6% | 162.4 | 0.32 | 31 | 21/21 |
| Injection ties last, matched closure, same acts | 0.94 | 0.199 | 0.165 | 104 (98–115) | 22.8% | 128.1 | 0.00 | 31 | 11/21 |
| Injection ties last, matched closure, recalibrated | 0.94 | 0.249 | 0.165 | 166 (156–171) | 18.0% | 166.8 | 0.02 | 27 | 13/21 |

## Paired comparisons (same seeds: same people and partner targets)

| Condition | Against | Pairs | Mean difference (95% CI) | Median difference | Wilcoxon p |
|---|---|---|---|---|---|
| Full closure, same injection acts | No closure (the reproduction) | 994 | -20.2 (-25.7 to -14.6) | -16 | 4e-13 |
| Full closure, injection acts recalibrated | No closure (the reproduction) | 994 | +3.8 (-2.5 to +10.1) | +0 | 0.36 |
| Injection ties last, matched closure, same acts | Injection ties last, no closure | 996 | -30.0 (-35.4 to -24.3) | -25 | 3.3e-24 |
| Injection ties last, matched closure, recalibrated | Injection ties last, no closure | 996 | +7.5 (+1.4 to +13.7) | +2 | 0.0069 |

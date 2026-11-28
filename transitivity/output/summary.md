# Summary tables

Written by figures.py.

## Network measures: observed, the paper's model, and 1,000 networks without and with full closure

| Measure | Observed | Paper's model | No closure | ≥ observed | Full closure | ≥ observed |
|---|---|---|---|---|---|---|
| People with a tie |  | 421 (6.6) | 417.1 (5.8) |  | 416.9 (5.7) |  |
| Ties |  | 950 (38.5) | 921.1 (45.5) |  | 921.2 (45.5) |  |
| Transitivity | 0.166 | 0.025 (0.004) | 0.026 (0.004) | 0% | 0.155 (0.022) | 29% |
| Mean geodesic distance | 4.1 | 3.6 (0.1) | 3.59 (0.11) | 0% | 4.36 (0.27) | 84% |
| Mean betweenness centrality | 0.008 | 0.006 (0.0002) | 0.0063 (0.0003) | 0% | 0.0083 (0.0007) | 64% |
| Diameter | 9 | 7.7 (0.61) | 7.5 (0.6) | 4% | 10.9 (1.7) | 97% |
| Proportion in 2-cores | 0.192 | 0.205 (0.025) | 0.201 (0.022) | 66% | 0.220 (0.027) | 85% |
| Degree centralization | 0.126 | 0.110 (0.013) | 0.115 (0.012) | 10% | 0.116 (0.012) | 14% |
| Density | 0.011 | 0.011 (0.0006) | 0.0109 (0.0006) | 46% | 0.0111 (0.0006) | 54% |
| Size of main component | 411 | 413.7 (8.2) | 410.3 (7.0) | 51% | 407.3 (8.0) | 37% |
| Connected components | 4 | 4.1 (2.3) | 3.6 (1.6) | 46% | 4.3 (1.9) | 63% |

## Closure sweep (1,000 networks each)

| Closure | Transitivity (95% of networks) | Triangles | Mean local clustering | Distance | Diameter | Betweenness | Main component | Transitivity ≥ 0.166 | Networks kept |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.026 (0.017–0.035) | 96 | 0.043 | 3.59 | 7.5 | 0.0063 | 410.3 | 0% | 0.83 |
| 0.1 | 0.041 (0.034–0.049) | 153 | 0.080 | 3.62 | 7.6 | 0.0064 | 410.2 | 0% | 0.83 |
| 0.2 | 0.057 (0.048–0.066) | 208 | 0.114 | 3.66 | 7.7 | 0.0065 | 410.1 | 0% | 0.83 |
| 0.3 | 0.071 (0.061–0.084) | 260 | 0.144 | 3.71 | 7.9 | 0.0066 | 410.1 | 0% | 0.83 |
| 0.4 | 0.084 (0.069–0.101) | 306 | 0.169 | 3.77 | 8.1 | 0.0068 | 410.0 | 0% | 0.83 |
| 0.5 | 0.096 (0.078–0.117) | 350 | 0.192 | 3.84 | 8.4 | 0.0070 | 409.8 | 0% | 0.83 |
| 0.6 | 0.108 (0.088–0.134) | 394 | 0.212 | 3.92 | 8.8 | 0.0072 | 409.6 | 0% | 0.83 |
| 0.7 | 0.120 (0.094–0.150) | 439 | 0.230 | 4.02 | 9.3 | 0.0074 | 409.3 | 0% | 0.83 |
| 0.8 | 0.132 (0.103–0.166) | 482 | 0.246 | 4.13 | 9.9 | 0.0077 | 408.7 | 3% | 0.83 |
| 0.9 | 0.144 (0.109–0.185) | 525 | 0.260 | 4.25 | 10.4 | 0.0080 | 408.1 | 12% | 0.83 |
| 1 | 0.155 (0.113–0.203) | 564 | 0.272 | 4.36 | 10.9 | 0.0083 | 407.3 | 29% | 0.83 |

## Unstated network rules (500 networks each)

| Network rules | Closure | Transitivity (SD) | People | Ties | Components | Main component | Distance | Diameter | Networks kept |
|---|---|---|---|---|---|---|---|---|---|
| chosen rules | 0 | 0.026 (0.005) | 417.0 | 923.4 | 3.5 | 410.2 | 3.58 | 7.5 | 0.85 |
| chosen rules | 0.5 | 0.095 (0.010) | 416.9 | 923.5 | 3.6 | 409.8 | 3.83 | 8.4 | 0.85 |
| chosen rules | 1 | 0.154 (0.022) | 416.7 | 923.5 | 4.2 | 407.3 | 4.35 | 11.0 | 0.85 |
| injection ties first | 0 | 0.026 (0.005) | 417.0 | 923.4 | 3.6 | 410.1 | 3.58 | 7.5 | 0.85 |
| injection ties first | 0.5 | 0.085 (0.010) | 416.4 | 923.8 | 3.9 | 408.7 | 3.78 | 8.2 | 0.84 |
| injection ties first | 1 | 0.143 (0.019) | 415.7 | 923.5 | 4.4 | 406.3 | 4.19 | 10.1 | 0.85 |
| any opposite-sex sexual partner | 0 | 0.026 (0.005) | 405.9 | 928.8 | 10.4 | 386.7 | 3.46 | 7.5 | 0.81 |
| any opposite-sex sexual partner | 0.5 | 0.101 (0.010) | 405.8 | 929.1 | 10.5 | 386.4 | 3.70 | 8.3 | 0.81 |
| any opposite-sex sexual partner | 1 | 0.163 (0.022) | 405.7 | 929.0 | 11.1 | 384.2 | 4.26 | 11.0 | 0.81 |
| both alternatives | 0 | 0.026 (0.005) | 405.8 | 929.0 | 10.3 | 387.0 | 3.46 | 7.5 | 0.81 |
| both alternatives | 0.5 | 0.090 (0.010) | 403.8 | 929.2 | 14.9 | 375.4 | 3.62 | 8.2 | 0.81 |
| both alternatives | 1 | 0.151 (0.019) | 402.3 | 929.2 | 18.0 | 367.4 | 3.98 | 9.9 | 0.81 |
| lowest target first (not the paper's rule) | 0 | 0.179 (0.037) | 420.7 | 888.3 | 14.3 | 386.8 | 4.62 | 12.9 | 0.81 |
| lowest target first (not the paper's rule) | 0.5 | 0.238 (0.032) | 420.8 | 887.6 | 14.8 | 384.4 | 4.75 | 13.1 | 0.80 |
| lowest target first (not the paper's rule) | 1 | 0.286 (0.029) | 420.8 | 886.8 | 15.6 | 381.1 | 4.92 | 13.3 | 0.80 |

## Injection-act calibration (1,000 runs each, calibration seeds)

| Closure | Injection acts | Stage | Median | Mean | < 20 | Chosen |
|---|---|---|---|---|---|---|
| 0 | 2.00 | grid | 26.0 | 35.9 | 44.0% |  |
| 0 | 3.00 | grid | 111.0 | 101.7 | 16.4% |  |
| 0 | 3.25 | inside interval | 137.0 | 122.6 | 11.2% |  |
| 0 | 3.49 | fitted | 157.0 | 139.1 | 9.9% | ✓ |
| 0 | 3.50 | inside interval | 159.0 | 142.0 | 9.4% |  |
| 0 | 3.75 | inside interval | 179.0 | 158.3 | 6.7% |  |
| 0 | 4.00 | grid | 197.0 | 176.8 | 5.6% |  |
| 1 | 2.00 | grid | 22.0 | 33.8 | 47.3% |  |
| 1 | 3.00 | grid | 96.0 | 87.0 | 18.6% |  |
| 1 | 3.25 | inside interval | 110.0 | 98.9 | 17.0% |  |
| 1 | 3.50 | inside interval | 131.0 | 115.8 | 12.0% |  |
| 1 | 3.75 | inside interval | 147.0 | 129.2 | 11.0% |  |
| 1 | 3.88 | fitted | 156.0 | 135.3 | 10.2% | ✓ |
| 1 | 4.00 | grid | 164.0 | 141.3 | 10.4% |  |

## Outbreaks (1,000 runs each, evaluation seeds)

| Closure | Injection acts set | Injection acts per partnership-month | Transitivity | Median infections (95% CI) | Mean | SD | < 20 infections | Mean of runs ≥ 20 | Month of 50th infection | Diagnosed by month 60 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | baseline acts | 3.49 | 0.026 | 154 (150–158) | 136.7 | 66.5 | 10.1% | 151.4 | 30 | 72% |
| 0.25 | baseline acts | 3.49 | 0.064 | 153 (147–157) | 132.6 | 68.8 | 12.0% | 150.1 | 29 | 72% |
| 0.5 | baseline acts | 3.49 | 0.096 | 150 (145–154) | 130.1 | 66.6 | 11.5% | 146.2 | 27 | 73% |
| 0.75 | baseline acts | 3.49 | 0.126 | 147 (144–152) | 127.4 | 64.1 | 11.8% | 143.6 | 27 | 74% |
| 1 | baseline acts | 3.49 | 0.155 | 129 (124–133) | 113.4 | 61.7 | 14.2% | 131.1 | 29 | 73% |
| 1 | recalibrated acts | 3.88 | 0.155 | 158 (154–160) | 136.8 | 64.8 | 10.6% | 152.3 | 24 | 76% |

## Paired comparison

| Against no closure (same seeds: same people and targets) | Pairs | Mean difference in infections (95% CI) | Median difference | Wilcoxon p |
|---|---|---|---|---|
| Full closure, same injection acts | 999 | -23.4 (-28.3 to -18.3) | -25 | 1.2e-20 |
| Full closure, injection acts recalibrated | 999 | +0.1 (-4.8 to +5.1) | +1 | 0.66 |

# RESULTS (authoritative numbers for the paper)

Generated from results/*.json. Code in code/. Every number in paper/main.tex cites a line here or a JSON key.

## 0. Calibration

- calib_c1774aa3dd.json: s = 1.1094, base = {'N': 2700, 'ev_share': 0.15, 'timer_share': 0.5, 'timer_rand': 10, 'p_ev': 7.2, 'pv_share': 0.2, 'pv_kw': 4.0, 'batt_share': 0.5, 'batt_kw': 3.0, 'vv': True}, normal-day minV median 0.9559, min 0.9532, violations 0 of 60

## 1. E1 abstraction accuracy (e1_main.json)

### 1a. Critical acting fraction a*, event mix, mean of 4 days (seeds 3100-3103)

| clock | LinDistFlow (vv margins) | AC + volt-var | AC no volt-var | Lin/AC |
|---|---|---|---|---|
| 17.00 | 0.323 | 0.393 | 0.297 | 0.823 |
| 17.50 | 0.313 | 0.384 | 0.285 | 0.816 |
| 18.00 | 0.268 | 0.332 | 0.229 | 0.808 |
| 18.50 | 0.213 | 0.266 | 0.157 | 0.802 |
| 19.00 | 0.195 | 0.240 | 0.133 | 0.813 |
| 19.50 | 0.143 | 0.179 | 0.067 | 0.801 |
| 20.00 | 0.080 | 0.085 | 0.030 | 0.933 |
| 20.50 | 0.119 | 0.128 | 0.073 | 0.930 |
| 21.00 | 0.115 | 0.124 | 0.071 | 0.928 |
| 21.50 | 0.129 | 0.139 | 0.085 | 0.928 |
| 22.00 | 0.116 | 0.125 | 0.072 | 0.929 |
| 22.50 | 0.158 | 0.170 | 0.118 | 0.927 |

### 1a'. Uniform-increment critical kW per customer (full inverter headroom)

| clock | Lin (no vv) | AC+vv | AC no vv |
|---|---|---|---|
| 17.00 | 0.635 | 0.811 | 0.597 |
| 17.50 | 0.618 | 0.803 | 0.580 |
| 18.00 | 0.499 | 0.695 | 0.466 |
| 18.50 | 0.346 | 0.554 | 0.321 |
| 19.00 | 0.292 | 0.501 | 0.270 |
| 19.50 | 0.150 | 0.380 | 0.139 |
| 20.00 | 0.068 | 0.185 | 0.063 |
| 20.50 | 0.170 | 0.279 | 0.156 |
| 21.00 | 0.165 | 0.273 | 0.152 |
| 21.50 | 0.198 | 0.306 | 0.183 |
| 22.00 | 0.169 | 0.278 | 0.156 |
| 22.50 | 0.280 | 0.383 | 0.258 |

### 1b. Time to violation, N = 2700, outage warning at 19:00, pi_bar 0.25, 100 runs per cell

| delay | r | k/100 | Wilson 95% | sim median TV | IQR | MF pred (AC) | lower | upper | MF pred (Lin) | in bounds |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 0.1 | 4 | 0.02-0.10 | 61.5 | 60.75-62.5 | None | None | None | None | yes (no upper) |
| zero | 0.2 | 18 | 0.12-0.27 | 60.5 | 60-62.5 | None | None | None | None | yes (no upper) |
| zero | 0.3 | 59 | 0.49-0.68 | 60.0 | 60-62 | None | 60 | None | None | yes (no upper) |
| zero | 0.4 | 91 | 0.84-0.95 | 60.0 | 48.5-60 | 60 | 50 | None | 47 | yes (no upper) |
| zero | 0.6 | 100 | 0.96-1.00 | 34.0 | 28-43.25 | 37 | 33 | 46 | 19 | yes |
| zero | 0.8 | 100 | 0.96-1.00 | 15.0 | 9-21.25 | 15 | 11 | 31 | 0 | yes |
| LN15 | 0.1 | 2 | 0.01-0.07 | 60.0 | 60-60 | None | None | None | None | yes (no upper) |
| LN15 | 0.2 | 16 | 0.10-0.24 | 60.0 | 60-62 | None | None | None | None | yes (no upper) |
| LN15 | 0.3 | 65 | 0.55-0.74 | 60.0 | 60-63 | None | 60 | None | None | yes (no upper) |
| LN15 | 0.4 | 94 | 0.88-0.97 | 60.0 | 60-60 | 60 | 50 | None | 60 | yes (no upper) |
| LN15 | 0.6 | 100 | 0.96-1.00 | 46.0 | 41.75-49 | 45 | 33 | 57 | 35 | yes |
| LN15 | 0.8 | 100 | 0.96-1.00 | 34.0 | 31-38 | 34 | 11 | 43 | 27 | yes |
| LN30 | 0.1 | 1 | 0.00-0.05 | 62.0 | 62-62 | None | None | None | None | yes (no upper) |
| LN30 | 0.2 | 10 | 0.06-0.17 | 61.5 | 61-64 | None | None | None | None | yes (no upper) |
| LN30 | 0.3 | 41 | 0.32-0.51 | 60.0 | 60-65 | None | 60 | None | None | yes (no upper) |
| LN30 | 0.4 | 79 | 0.70-0.86 | 60.0 | 60-61 | None | 50 | None | 60 | yes (no upper) |
| LN30 | 0.6 | 98 | 0.93-0.99 | 60.0 | 53.25-60 | 56 | 33 | 60 | 48 | yes |
| LN30 | 0.8 | 100 | 0.96-1.00 | 48.0 | 45-51 | 46 | 11 | 55 | 40 | yes |
| LN60 | 0.1 | 1 | 0.00-0.05 | 68.0 | 68-68 | None | None | None | None | yes (no upper) |
| LN60 | 0.2 | 2 | 0.01-0.07 | 63.0 | 63-63 | None | None | None | None | yes (no upper) |
| LN60 | 0.3 | 9 | 0.05-0.16 | 62.0 | 61-65 | None | 60 | None | None | yes (no upper) |
| LN60 | 0.4 | 24 | 0.17-0.33 | 63.5 | 60-69.25 | None | 50 | None | None | yes (no upper) |
| LN60 | 0.6 | 77 | 0.68-0.84 | 62.0 | 60-68 | None | 33 | None | 71 | yes (no upper) |
| LN60 | 0.8 | 97 | 0.92-0.99 | 60.0 | 60-60 | 60 | 11 | 71 | 60 | yes |

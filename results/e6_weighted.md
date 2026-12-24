# E6 weighted resilience loss (200 paired runs, seeds of E6; operator alerted from 18:30)

L_alpha = sum over minutes of (outage share + alpha x under-voltage share), customer-minutes per customer. alpha = 1 is the E6 loss res_def. L_out and L_uv are the two components (alpha-free).

| strategy | L_out | L_uv | L_0.1 | L_0.25 | L_0.5 | L_1 | rank 0.1 | rank 0.25 | rank 0.5 | rank 1 |
|---|---|---|---|---|---|---|---|---|---|---|
| storm, no rumour | 29.8 | 0.0 | 29.8 | 29.8 | 29.8 | 29.8 | 1 | 1 | 1 | 1 |
| automatic regulation + correction | 29.9 | 0.0 | 29.9 | 29.9 | 29.9 | 29.9 | 2 | 2 | 2 | 2 |
| tap raise | 31.4 | 0.0 | 31.4 | 31.4 | 31.4 | 31.4 | 6 | 6 | 5 | 3 |
| correction | 29.9 | 1.7 | 30.1 | 30.3 | 30.8 | 31.6 | 3 | 3 | 3 | 4 |
| automatic regulation | 31.9 | 0.4 | 31.9 | 32.0 | 32.1 | 32.2 | 7 | 7 | 6 | 5 |
| DR call | 29.9 | 2.7 | 30.2 | 30.6 | 31.3 | 32.7 | 4 | 4 | 4 | 6 |
| EV curtailment | 30.0 | 5.3 | 30.5 | 31.3 | 32.6 | 35.3 | 5 | 5 | 7 | 7 |
| combined | 38.2 | 0.0 | 38.2 | 38.2 | 38.2 | 38.2 | 10 | 10 | 10 | 8 |
| random restart | 31.8 | 9.1 | 32.7 | 34.1 | 36.3 | 40.9 | 8 | 8 | 8 | 9 |
| storm + rumour, no action | 32.2 | 9.1 | 33.1 | 34.5 | 36.7 | 41.3 | 9 | 9 | 9 | 10 |
| staged restoration | 47.1 | 9.4 | 48.1 | 49.5 | 51.8 | 56.6 | 11 | 11 | 11 | 11 |

Paired differences (first minus second), mean and 95% paired bootstrap interval (2000 resamples):

| difference | alpha 0.1 | alpha 0.25 | alpha 0.5 | alpha 1 |
|---|---|---|---|---|
| tap raise - correction | 1.30 [0.86, 1.79] | 1.04 [0.62, 1.52] | 0.61 [0.20, 1.08] | -0.26 [-0.68, 0.22] |
| automatic regulation + correction - storm, no rumour | 0.11 [0.01, 0.24] | 0.11 [0.02, 0.24] | 0.11 [0.02, 0.25] | 0.13 [0.03, 0.26] |
| storm + rumour, no action - storm, no rumour | 3.30 [2.58, 4.10] | 4.68 [3.96, 5.46] | 6.96 [6.23, 7.74] | 11.54 [10.71, 12.39] |
| tap raise - storm, no rumour | 1.58 [1.11, 2.09] | 1.58 [1.11, 2.09] | 1.58 [1.11, 2.09] | 1.58 [1.11, 2.09] |
| correction - storm, no rumour | 0.28 [0.19, 0.42] | 0.54 [0.44, 0.68] | 0.98 [0.83, 1.14] | 1.84 [1.61, 2.08] |

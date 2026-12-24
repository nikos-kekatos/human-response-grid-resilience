E1 mean-field validation, from stored results. Times in min after the warning. 100 runs per configuration (reach r in 0.1, 0.2, 0.3, 0.4, 0.6, 0.8).
Error = MF time - simulated median over violating runs (early/same/late counts the sign). Missed = MF predicts no crossing but k > 50 of 100 violate; false alarm = MF crossing but k < 50.
Lower bound respected = simulated median >= instant-response lower bound, over configurations where the lower bound is finite; inside = lower <= median <= upper, over configurations where both bounds are finite.
Only the 19:00, N 2700 runs have an AC-corrected prediction stored (e1_post.py, response kernel averaged over 3 sampled populations). The N 900/5400 and 16:00/17:00/21:00 predictions are uncorrected LinDistFlow with a kernel from 1 sampled population (mf_predict in e1_validation.py, reused by robust3.py). The 3-sample LinDistFlow prediction (pred_lin) is stored without bounds.

| Block | Prediction | configs | MF crossing | mean abs err | max abs err | early/same/late | missed (k>50) | false alarm (k<50) | min k with crossing | max k without crossing | lower bound respected | inside both bounds |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 19:00, belief 0.25, N 2700, delay zero | AC-corrected (3-sample kernel, e1_post) | 6 | 3 | 1.0 | 3.0 | 0/2/1 | 1 | 0 | 91 | 59 | 4/4 | 2/2 |
| 19:00, belief 0.25, N 2700, delay LN15 | AC-corrected (3-sample kernel, e1_post) | 6 | 3 | 0.3 | 1.0 | 1/2/0 | 1 | 0 | 94 | 65 | 4/4 | 2/2 |
| 19:00, belief 0.25, N 2700, delay LN30 | AC-corrected (3-sample kernel, e1_post) | 6 | 2 | 3.0 | 4.0 | 2/0/0 | 1 | 0 | 98 | 79 | 4/4 | 2/2 |
| 19:00, belief 0.25, N 2700, delay LN60 | AC-corrected (3-sample kernel, e1_post) | 6 | 1 | 0.0 | 0.0 | 0/1/0 | 1 | 0 | 97 | 77 | 4/4 | 1/1 |
| 19:00, belief 0.25, N 2700, all four delays | AC-corrected (3-sample kernel, e1_post) | 24 | 9 | 1.1 | 4.0 | 3/5/1 | 4 | 0 | 91 | 79 | 16/16 | 7/7 |
| 19:00, belief 0.25, N 2700, delay zero | LinDistFlow (3-sample kernel, e1_post; bounds not stored) | 6 | 3 | 14.3 | 15.0 | 3/0/0 | 1 | 0 | 91 | 59 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 2700, delay LN15 | LinDistFlow (3-sample kernel, e1_post; bounds not stored) | 6 | 3 | 6.0 | 11.0 | 2/1/0 | 1 | 0 | 94 | 65 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 2700, delay LN30 | LinDistFlow (3-sample kernel, e1_post; bounds not stored) | 6 | 3 | 6.7 | 12.0 | 2/1/0 | 0 | 0 | 79 | 41 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 2700, delay LN60 | LinDistFlow (3-sample kernel, e1_post; bounds not stored) | 6 | 2 | 4.5 | 9.0 | 0/1/1 | 0 | 0 | 77 | 24 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 2700, all four delays | LinDistFlow (3-sample kernel, e1_post; bounds not stored) | 24 | 11 | 8.2 | 15.0 | 7/3/1 | 2 | 0 | 77 | 65 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 2700, delay zero | LinDistFlow (1-sample kernel, e1_validation) | 6 | 3 | 14.3 | 15.0 | 3/0/0 | 1 | 0 | 91 | 59 | 4/4 | 1/3 |
| 19:00, belief 0.25, N 2700, delay LN15 | LinDistFlow (1-sample kernel, e1_validation) | 6 | 4 | 5.2 | 11.0 | 3/1/0 | 0 | 0 | 65 | 16 | 4/4 | 1/2 |
| 19:00, belief 0.25, N 2700, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) | 6 | 3 | 7.0 | 12.0 | 2/1/0 | 0 | 0 | 79 | 41 | 4/4 | 1/2 |
| 19:00, belief 0.25, N 2700, delay LN60 | LinDistFlow (1-sample kernel, e1_validation) | 6 | 2 | 4.0 | 8.0 | 0/1/1 | 0 | 0 | 77 | 24 | 4/4 | 1/1 |
| 19:00, belief 0.25, N 2700, all four delays | LinDistFlow (1-sample kernel, e1_validation) | 24 | 12 | 7.8 | 15.0 | 8/3/1 | 1 | 0 | 65 | 59 | 16/16 | 4/8 |
| 19:00, belief 0.25, N 900, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) | 6 | 0 | - | - | 0/0/0 | 0 | 0 | - | 36 | 0/0 | 0/0 |
| 19:00, belief 0.25, N 5400, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) | 6 | 2 | 10.0 | 12.0 | 2/0/0 | 0 | 1 | 7 | 0 | 2/2 | 1/1 |
| 16:00, belief 0.4, N 2700, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) [robust3] | 6 | 0 | - | - | 0/0/0 | 0 | 0 | - | 4 | 6/6 | 0/0 |
| 17:00, belief 0.4, N 2700, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) [robust3] | 6 | 2 | 13.0 | 14.0 | 2/0/0 | 0 | 1 | 23 | 17 | 6/6 | 1/1 |
| 21:00, belief 0.4, N 2700, delay LN30 | LinDistFlow (1-sample kernel, e1_validation) [robust3] | 6 | 4 | 1.9 | 3.0 | 4/0/0 | 0 | 0 | 70 | 8 | 6/6 | 2/2 |

AC/LinDistFlow critical-fraction ratio used for the AC correction (piecewise-linear in time between the 12 evening minutes, held constant outside 17:00-22:30):

| clock | 17:00 | 17:30 | 18:00 | 18:30 | 19:00 | 19:30 | 20:00 | 20:30 | 21:00 | 21:30 | 22:00 | 22:30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AC/Lin | 1.214 | 1.226 | 1.238 | 1.247 | 1.229 | 1.248 | 1.072 | 1.075 | 1.078 | 1.078 | 1.077 | 1.079 |

1-sample and 3-sample LinDistFlow predictions identical in every cell: False.

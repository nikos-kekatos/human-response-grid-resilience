#!/usr/bin/env python3
"""Share of E5 violating runs in which the feeder-head alarm (k5, m1.00, from 19:00) leads the violation by more than
the operator decision delay, LogNormal(ln 10, 0.6^2), in expectation over the delay. Reads e5_detection_t0.json,
writes results/e5_budget.txt."""
import json, os
from math import erf, log, sqrt
import numpy as np
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
d = json.load(open(os.path.join(RES, "e5_detection_t0.json")))
P = []
for e in d["events"]:
    for x in e["runs"]:
        if not x["viol"]:
            continue
        a = x["det"].get("head_k5_m1.00")
        lead = None if a is None else x["t_v_abs"] - a
        P.append(0.0 if (lead is None or lead <= 0) else 0.5 * (1 + erf((log(lead) - log(10)) / (0.6 * sqrt(2)))))
with open(os.path.join(RES, "e5_budget.txt"), "w") as f:
    f.write("violating runs %d; mean P(lead > decision delay) %.3f\n" % (len(P), float(np.mean(P))))
print(open(os.path.join(RES, "e5_budget.txt")).read())

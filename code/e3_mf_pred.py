#!/usr/bin/env python3
"""Mean-field correction prediction of E3 only (no simulation), with the population-mean acceptance
E[min(1, eps (0.5 + tau_i))] in the correction cascade. Writes results/e3_mf_pred.json and compares the
crossings with the stored prediction in results/e3_race.json."""
import json, os
import numpy as np
import analysis as A
import common
import cpss
import e3_race

case = common.case()
cal = common.calibrate(cpss.cfg())
base = common.apply_cal(cpss.cfg(**e3_race.SCEN, strategy=("correct",), dO_med=10.0), cal)
L = [0, 10, 20, 30, 45, 60, 90]
pop = cpss.population(case, base, np.random.default_rng(0))
Vbar = A.baseline(case, base, [3000, 3001, 3002, 3003, 3004, 3005])
kstar = A.kappa_star(case, Vbar, pop["Nb"].astype(float))
old = json.load(open(os.path.join(common.RES, "e3_race.json")))["pred"]
pred, rows = {}, []
for rc in (0.2, 0.4, 0.8):
    for eps in (0.3, 0.6, 0.9):
        key = "%.1f_%.1f" % (rc, eps)
        rc_ = A.race_curve(case, dict(base, r_c=rc, eps=eps), kstar, [base["t0"] + l + 11 for l in L])
        pred[key] = rc_
        rows.append((key, [p["cross"] is None for p in rc_], [p["cross"] is None for p in old[key]]))
        print(key, "safe(new)", rows[-1][1], "safe(old)", rows[-1][2], flush=True)
common.save("e3_mf_pred.json", dict(L=L, pred=pred, acc_mean={str(e): A.acc_mean(dict(base, eps=e)) for e in (0.3, 0.6, 0.9)}))

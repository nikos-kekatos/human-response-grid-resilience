#!/usr/bin/env python3
"""Proposition 4 (theft term) evaluated with LinDistFlow next to the AC critical increments of E4. For each theft configuration: kappa*_obs,lin from the metered snapshot (AC margins without volt-var /
lambda_j) and kappa*_true,Prop4 = min_j (m_obs_j - sum_b R_jb theta P_met_b) / lambda_j, same 4 days and 4 times as
e4_hidden.kstar_pair. Compares the ratio true/obs with the AC ratio from e4_hidden.json. Writes results/prop4_eval.json."""
import json, os
import numpy as np
import analysis as A
import common
import cpss
import grid

case = common.case(); cal = common.calibrate(cpss.cfg())
e4 = json.load(open(os.path.join(common.RES, "e4_hidden.json")))
tl = [cpss.hm(20), cpss.hm(20, 30), cpss.hm(21), cpss.hm(21, 30)]
out = []
for row in e4["theft"]:
    if row["share"] == 0:
        continue
    b = common.apply_cal(cpss.cfg(theft_share=row["share"], theft_frac=0.5, theft_where=row["where"]), cal)
    tru, obs = [], []
    for sd in (3100, 3101, 3102, 3103):
        cc = dict(b, seed=sd)
        pop = cpss.population(case, cc, np.random.default_rng(sd))
        pop_t = dict(pop); pop_t["base"] = pop["base"] * (1 + pop["theft"][:, None])
        S = A.sens(case, pop["Nb"].astype(float))
        kt, ko = [], []
        for t in tl:
            P, Q, _ = A._snapshot(case, cc, pop, t, 0.0)
            Pt, _, _ = A._snapshot(case, cc, pop_t, t, 0.0)
            V, _ = grid.solve(case, P, Q)
            m = V[0] - grid.V_MIN
            dv = grid.lindistflow_dv(case, (Pt - P)[None, :], np.zeros((1, len(P))))[0]   # R term only
            ok = S > 0
            ko.append(float(np.min(m[ok] / S[ok]))); kt.append(float(np.min((m[ok] + dv[ok]) / S[ok])))
        tru.append(min(kt)); obs.append(min(ko))
    r = dict(where=row["where"], share=row["share"], lin_obs=float(np.mean(obs)), prop4_true=float(np.mean(tru)),
             ac_obs=row["kstar_obs"], ac_true=row["kstar_true"])
    r["ratio_prop4"] = r["prop4_true"] / r["lin_obs"]; r["ratio_ac"] = r["ac_true"] / r["ac_obs"]
    out.append(r); print(r, flush=True)
json.dump(out, open(os.path.join(common.RES, "prop4_eval.json"), "w"), indent=1)

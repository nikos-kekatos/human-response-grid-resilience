#!/usr/bin/env python3
"""Evaluate the race condition of Proposition 3 for the nine E3 cells. Light: mean-field only.
A(t) = pi_eff * sum_s dE(s) F_d(t - s) with F_d the log-normal delay CDF (every believer acts: conservative);
a* = 0.085 (RESULTS.md 1a, AC + volt-var at 20:00, the minimum over the evening); eps_bar = E[min(1, eps (0.5 + tau_i))] over the trust distribution;
rho = Gamma(T_rho) from the mean-field reach of the correction; the latest safe issue time is maximised over T_rho.
Writes results/prop3_eval.json."""
import json, os
from math import erf, log, sqrt
import numpy as np
import analysis as A
import common
import cpss
import e3_race

ASTAR = 0.085
case = common.case()
cal = common.calibrate(cpss.cfg())
c = common.apply_cal(cpss.cfg(**e3_race.SCEN), cal)
kb = A.mean_degree(case, c); pe = A.pi_eff(c)
E = A.mf_exposure(c, kb, pi_eff=pe); t0 = c["t0"]; T = len(E)
dE = np.diff(np.concatenate([[0.0], E]))
u = np.arange(T)
Fd = np.array([0.0] + [0.5 * (1 + erf((log(x) - log(c["d_med"])) / (c["d_sig"] * sqrt(2)))) for x in u[1:]])
Acur = np.array([pe * (dE[:t + 1] * Fd[t::-1]).sum() for t in range(T)])
Ainf = pe * E[-1]
out = dict(a_star=ASTAR, A_inf=float(Ainf), pi_eff=pe, kbar=kb, cells=[])
for rc in (0.2, 0.4, 0.8):
    for eps in (0.3, 0.6, 0.9):
        acc = A.acc_mean(dict(c, eps=eps))
        G = A.mf_reach(0, rc, c["beta_c"], c["gamma"], kb, acc)
        best = None; infeasible_all = True
        for Tr in (5, 10, 15, 20, 30, 45, 60, 90):
            rho = G[Tr]; er = acc * rho
            if (1 - er) * Ainf >= ASTAR:
                continue
            infeasible_all = False
            target = (ASTAR - (1 - er) * Ainf) / er
            idx = np.flatnonzero(Acur >= target)
            tc = (int(idx[0]) if len(idx) else T) - 1 - Tr   # last issue time whose A(t_c + T_rho) is still below the target
            best = tc if best is None or tc > best else best
        L = None if best is None else best - t0 - 10      # latency budget after the median decision delay of 10 min
        out["cells"].append(dict(r_c=rc, eps=eps, eps_bar=acc, infeasible=infeasible_all,
                                 tc_star_after_t0=None if best is None else best - t0, latency_budget=L))
        print(rc, eps, out["cells"][-1], flush=True)
json.dump(out, open(os.path.join(common.RES, "prop3_eval.json"), "w"), indent=1)

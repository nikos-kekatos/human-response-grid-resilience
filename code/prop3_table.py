#!/usr/bin/env python3
"""Per-cell table for the race condition of Proposition 3 (same logic as prop3_eval.py, which is unchanged).
For each of the nine E3 cells it reports eps_bar = E[min(1, eps (0.5 + tau_i))] over the trust distribution, rho = Gamma(T_rho) from the
mean-field reach of the correction over the T_rho grid, the residual (1 - eps_bar rho) A_inf against a* = 0.085,
feasibility, the latest safe issue time t_c* (maximised over T_rho) and the latency budget t_c* - t0 - 10.
Writes results/prop3_table.json and results/prop3_table.md."""
import json, os
from math import erf, log, sqrt
import numpy as np
import analysis as A
import common
import cpss
import e3_race

ASTAR = 0.085
TGRID = (5, 10, 15, 20, 30, 45, 60, 90)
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
rows = []
for rc in (0.2, 0.4, 0.8):
    for eps in (0.3, 0.6, 0.9):
        acc = A.acc_mean(dict(c, eps=eps))
        G = A.mf_reach(0, rc, c["beta_c"], c["gamma"], kb, acc)
        per_T = []
        best = None; best_T = None
        for Tr in TGRID:
            rho = float(G[Tr]); er = acc * rho; resid = (1 - er) * Ainf
            tc = None
            if resid < ASTAR:
                target = (ASTAR - resid) / er
                idx = np.flatnonzero(Acur >= target)
                tc = (int(idx[0]) if len(idx) else T) - 1 - Tr   # last issue time whose A(t_c + T_rho) is still below the target
                if best is None or tc > best:
                    best, best_T = tc, Tr
            per_T.append(dict(T_rho=Tr, rho=rho, eps_rho=er, residual=float(resid),
                              tc_star_after_t0=None if tc is None else tc - t0))
        imax = int(np.argmax([p["rho"] for p in per_T]))
        pm = per_T[imax]
        pb = next((p for p in per_T if p["T_rho"] == best_T), None)
        rows.append(dict(r_c=rc, eps=eps, eps_bar=float(acc), rho_max=pm["rho"], T_rho_at_rho_max=pm["T_rho"],
                         eps_rho_max=pm["eps_rho"], residual_min=pm["residual"], a_star=ASTAR,
                         feasible=best is not None, T_rho_tc=best_T,
                         rho_at_tc=None if pb is None else pb["rho"],
                         residual_at_tc=None if pb is None else pb["residual"],
                         tc_star_after_t0=None if best is None else best - t0,
                         latency_budget=None if best is None else best - t0 - 10, per_T_rho=per_T))
out = dict(a_star=ASTAR, A_inf=float(Ainf), pi_eff=pe, kbar=kb, tau_mean=c["tau_mean"], t0=t0,
           decision_delay_median=10, T_rho_grid=list(TGRID), cells=rows)
json.dump(out, open(os.path.join(common.RES, "prop3_table.json"), "w"), indent=1)

f = lambda x, d=3: "-" if x is None else f"{x:.{d}f}"
L = [f"Proposition 3 per cell. A_inf = {Ainf:.3f}, a* = {ASTAR}, pi_eff = {pe:.3f}, tau_mean = {c['tau_mean']}, "
     f"T_rho grid = {list(TGRID)} min; rho_max is the largest Gamma(T_rho) on the grid; t_c* is maximised over T_rho; "
     "latency budget = t_c* - 10 min median decision delay. Times in minutes after the injection.", "",
     "| r_c | eps | eps_bar | rho_max (T_rho) | eps_bar*rho_max | residual (1-eps_bar*rho)A_inf | a* | feasible | T_rho at t_c* | t_c* | latency budget |",
     "|---|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    L.append(f"| {r['r_c']} | {r['eps']} | {r['eps_bar']:.2f} | {r['rho_max']:.3f} ({r['T_rho_at_rho_max']}) | "
             f"{r['eps_rho_max']:.3f} | {r['residual_min']:.3f} | {ASTAR} | {'yes' if r['feasible'] else 'no'} | "
             f"{'-' if r['T_rho_tc'] is None else r['T_rho_tc']} | {'-' if r['tc_star_after_t0'] is None else r['tc_star_after_t0']} | "
             f"{'-' if r['latency_budget'] is None else r['latency_budget']} |")
fe = [r for r in rows if r["feasible"]]
for r in fe:
    L += ["", f"Feasible cell r_c={r['r_c']}, eps={r['eps']}, per T_rho:", "",
          "| T_rho | rho | eps_bar*rho | residual | t_c* |", "|---|---|---|---|---|"]
    for p in r["per_T_rho"]:
        L.append(f"| {p['T_rho']} | {p['rho']:.3f} | {p['eps_rho']:.3f} | {p['residual']:.3f} | "
                 f"{'-' if p['tc_star_after_t0'] is None else p['tc_star_after_t0']} |")
open(os.path.join(common.RES, "prop3_table.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

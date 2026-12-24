#!/usr/bin/env python3
"""Robustness analyses (set 3), output results/robust3.json:
(1) E1 off-peak: mean field vs simulation for injection at 16:00, 17:00, 21:00 (belief 0.4, delay LN30);
(4) E5 sub-critical events (most runs stay within the limit): alarms per channel, alarms counted from t0;
(5) E6 paired comparison of tap raise and correction (operator armed from 18:30), per-run outputs on shared seeds."""
import numpy as np
import analysis as A
import common
import cpss
from e1_validation import mf_predict, R_GRID
from e6_compound import STRATS, RUMOUR, OUT

NRUN = 100


def main():
    case = common.case()
    cal = common.calibrate(cpss.cfg())
    res = dict(e1_offpeak={}, e5_sub=[], e6_paired={})
    # (1)
    base = common.apply_cal(cpss.cfg(msg="outage", pi_bar=0.4, d_med=30.0, d_sig=0.8), cal)
    pop = cpss.population(case, base, np.random.default_rng(0))
    Vbar = A.baseline(case, base, [3000, 3001, 3002, 3003, 3004, 3005])
    kstar = A.kappa_star(case, Vbar, pop["Nb"].astype(float))
    for h in (16, 17, 21):
        c = dict(base, t0=cpss.hm(h))
        mf = mf_predict(case, c, kstar)
        out = common.runmany([dict(c, seed_reach=r, seed=10000 + i) for r in R_GRID for i in range(NRUN)])
        rows = []
        for j, r in enumerate(R_GRID):
            o = out[j * NRUN:(j + 1) * NRUN]
            tv = [x["t_v"] for x in o if x["viol"]]
            rows.append(dict(r=r, k=sum(x["viol"] for x in o), tv_med=float(np.median(tv)) if tv else None, mf=mf[r]))
            print("offpeak", h, r, rows[-1]["k"], rows[-1]["tv_med"], mf[r]["pred"], mf[r]["lower"], mf[r]["upper"], flush=True)
        res["e1_offpeak"][str(h)] = rows
    # (4)
    b5 = dict(common.apply_cal(cpss.cfg(), cal), alarm_from=cpss.hm(19))
    for k, (r, p) in enumerate([(0.1, 0.15), (0.1, 0.25), (0.2, 0.15), (0.2, 0.25)]):
        o = common.runmany_det([dict(b5, msg="outage", seed_reach=r, pi_bar=p, info_phi=0.05, info_burst_p=0.3,
                                     seed=65000 + 100 * k + i) for i in range(NRUN)])
        res["e5_sub"].append(dict(r=r, pi=p, runs=[dict(viol=x["viol"], t_v_abs=x["t_v_abs"], det=x["det"]) for x in o]))
        print("sub", r, p, sum(x["viol"] for x in o), flush=True)
    # (5)
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    b6 = dict(b6, alarm_from=b6["t0"])
    for name in ("none", "tap_raise", "correction"):
        o = common.runmany([dict(b6, **STRATS[name], seed=70000 + i) for i in range(200)])
        res["e6_paired"][name] = [dict(res_def=x["res_def"], ens=x["ens"], viol_min=x["viol_min"], n_trips=x["n_trips"]) for x in o]
        print("paired", name, np.mean([x["res_def"] for x in o]), flush=True)
    common.save("robust3.json", res)


if __name__ == "__main__":
    main()

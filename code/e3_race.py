#!/usr/bin/env python3
"""E3: rumour-correction race with a stochastic, error-prone operator. The operator is alerted at
t0 + L (detection latency L), decides after a log-normal delay (median 10 min) and fails with
probability h (retried). Compared with the Prop. 3 mean-field prediction of the latest safe issue time."""
import numpy as np
import analysis as A
import common
import cpss

NRUN = 100
SCEN = dict(msg="outage", seed_reach=0.6, pi_bar=0.4)


def stats(o):
    k = sum(x["viol"] for x in o); n = len(o)
    return dict(n=n, k=k, p=common.wilson(k, n),
                under=float(np.mean([x["under_int"] for x in o])),
                viol_min=float(np.mean([x["viol_min"] for x in o])),
                depth=float(np.median([0.95 - x["vmin"] for x in o])),
                t_action_med=float(np.median([x["t_action"] - x["t_v_abs"] if (x["t_action"] and x["t_v_abs"]) else np.nan for x in o])) if o else None)


def main():
    case = common.case()
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(**SCEN, strategy=("correct",), dO_med=10.0), cal)
    res = {}
    none = common.runmany([dict(base, strategy=(), seed=40000 + i) for i in range(NRUN)])
    res["none"] = stats(none)
    print("none", res["none"], flush=True)
    L = [0, 10, 20, 30, 45, 60, 90]
    rows = []
    for rc in (0.2, 0.4, 0.8):
        for eps in (0.3, 0.6, 0.9):
            cfgs = [dict(base, r_c=rc, eps=eps, t_force_alarm=base["t0"] + l, seed=40000 + i)
                    for l in L for i in range(NRUN)]
            out = common.runmany(cfgs)
            for a, l in enumerate(L):
                rows.append(dict(r_c=rc, eps=eps, L=l, **stats(out[a * NRUN:(a + 1) * NRUN])))
            print(rc, eps, [r["k"] for r in rows[-len(L):]], flush=True)
    res["grid"] = rows
    # operator error probability (SPAR-H nominal to stressed), r_c .4, eps .6
    rows = []
    for h in (0.001, 0.01, 0.1, 0.3):
        cfgs = [dict(base, hep=h, t_force_alarm=base["t0"] + l, seed=41000 + i) for l in L for i in range(NRUN)]
        out = common.runmany(cfgs)
        for a, l in enumerate(L):
            rows.append(dict(hep=h, L=l, **stats(out[a * NRUN:(a + 1) * NRUN])))
    res["hep"] = rows
    # trust before the event (scales belief and correction uptake)
    rows = []
    for tm in (0.3, 0.45, 0.6, 0.75):
        cfgs = [dict(base, tau_mean=tm, t_force_alarm=base["t0"] + l, seed=42000 + i) for l in (0, 30, 60)
                for i in range(NRUN)]
        out = common.runmany(cfgs)
        nn = common.runmany([dict(base, tau_mean=tm, strategy=(), seed=42000 + i) for i in range(NRUN)])
        for a, l in enumerate((0, 30, 60)):
            rows.append(dict(tau=tm, L=l, **stats(out[a * NRUN:(a + 1) * NRUN])))
        rows.append(dict(tau=tm, L=None, **stats(nn)))
    res["trust"] = rows
    # Prop 3 mean-field prediction (decision delay = median 10 min added to L)
    pop = cpss.population(case, base, np.random.default_rng(0))
    Vbar = A.baseline(case, base, [3000, 3001, 3002, 3003, 3004, 3005])
    kstar = A.kappa_star(case, Vbar, pop["Nb"].astype(float))
    pred = {}
    for rc in (0.2, 0.4, 0.8):
        for eps in (0.3, 0.6, 0.9):
            c = dict(base, r_c=rc, eps=eps)
            rc_ = A.race_curve(case, c, kstar, [base["t0"] + l + 11 for l in L])
            pred["%.1f_%.1f" % (rc, eps)] = rc_
            print("pred", rc, eps, [(p["cross"], round(p["excess"], 3)) for p in rc_], flush=True)
    res["pred"] = pred
    common.save("e3_race.json", res)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""E2: risk map of information-driven events with a legitimate herding baseline, plus a global
sensitivity analysis (Sobol, Saltelli sampling with Jansen estimators)."""
import sys
import numpy as np
import common
import cpss

NRUN = 100


def stats(o):
    k = sum(x["viol"] for x in o); n = len(o)
    ui = np.array([x["under_int"] for x in o])
    tv = [x["t_v"] for x in o if x["viol"]]
    q = np.quantile(ui, 0.95)
    return dict(n=n, k=k, p=common.wilson(k, n), cvar95=float(ui[ui >= q].mean()),
                tv_med=float(np.median(tv)) if tv else None,
                viol_min_mean=float(np.mean([x["viol_min"] for x in o])),
                acted=float(np.mean([x["acted"] for x in o])), vmin_med=float(np.median([x["vmin"] for x in o])))


def grid_part():
    res = {}
    cal = common.calibrate(cpss.cfg())
    for msg in ("outage", "discount"):
        base = common.apply_cal(cpss.cfg(msg=msg), cal)
        R = [0.05, 0.1, 0.2, 0.4, 0.6, 0.8]; PI = [0.05, 0.15, 0.25, 0.4, 0.5]
        cfgs = [dict(base, seed_reach=r, pi_bar=p, seed=20000 + i) for r in R for p in PI for i in range(NRUN)]
        out = common.runmany(cfgs)
        res["rpi_" + msg] = [dict(r=r, pi=p, **stats(out[(a * len(PI) + b) * NRUN:(a * len(PI) + b + 1) * NRUN]))
                             for a, r in enumerate(R) for b, p in enumerate(PI)]
        print(msg, "done", flush=True)
    # delay x reach (outage, pi .4)
    base = common.apply_cal(cpss.cfg(msg="outage", pi_bar=0.4), cal)
    R = [0.1, 0.2, 0.4, 0.6, 0.8]; D = [0.0, 10.0, 30.0, 60.0, 120.0]
    cfgs = [dict(base, seed_reach=r, d_med=d, d_sig=0.8 if d > 0 else 0.0, seed=21000 + i)
            for d in D for r in R for i in range(NRUN)]
    out = common.runmany(cfgs)
    res["delay"] = [dict(d=d, r=r, **stats(out[(a * len(R) + b) * NRUN:(a * len(R) + b + 1) * NRUN]))
                    for a, d in enumerate(D) for b, r in enumerate(R)]
    print("delay done", flush=True)
    # injection time (attacker timing)
    T0 = [cpss.hm(h) for h in (16, 17, 18, 19, 20, 21)]
    cfgs = [dict(base, seed_reach=0.4, t0=t0, seed=22000 + i) for t0 in T0 for i in range(NRUN)]
    out = common.runmany(cfgs)
    res["t0"] = [dict(t0=t0, **stats(out[a * NRUN:(a + 1) * NRUN])) for a, t0 in enumerate(T0)]
    ev_herding(res)
    common.save("e2_grid.json", res)


def ev_herding(res):
    # EV share (each planned to the same limit)
    res["ev"] = []
    for ev in (0.15, 0.3, 0.45):
        calv = common.calibrate(cpss.cfg(ev_share=ev))
        b = common.apply_cal(cpss.cfg(msg="outage", pi_bar=0.4, ev_share=ev), calv)
        R = [0.1, 0.2, 0.4, 0.6]
        out = common.runmany([dict(b, seed_reach=r, seed=23000 + i) for r in R for i in range(NRUN)])
        res["ev"] += [dict(ev=ev, s=calv["s"], r=r, **stats(out[a * NRUN:(a + 1) * NRUN])) for a, r in enumerate(R)]
        print("ev", ev, flush=True)
    # legitimate herding: tariff change raises the timer share and removes randomisation (no message)
    res["herding"] = []
    for ev in (0.15, 0.3, 0.45):
        calv = common.calibrate(cpss.cfg(ev_share=ev))
        for ts in (0.5, 0.7, 0.9):
            for tr in (0, 10, 60, 180):
                b = common.apply_cal(cpss.cfg(ev_share=ev, timer_share=ts, timer_rand=tr), calv)
                out = common.runmany([dict(b, seed=24000 + i) for i in range(NRUN)])
                res["herding"].append(dict(ev=ev, timer_share=ts, timer_rand=tr, **stats(out)))
        print("herding", ev, flush=True)


def evherd_part():
    """re-run only the EV-share and herding blocks (after the 2026-11-15 calibration bracket fix)"""
    import json, os
    f = os.path.join(common.RES, "e2_grid.json")
    res = json.load(open(f))
    ev_herding(res)
    common.save("e2_grid.json", res)


# ---------------------------------------------------------------- Sobol
PARS = [("seed_reach", 0.02, 0.8), ("pi_bar", 0.05, 0.5), ("d_med", 5.0, 120.0), ("beta", 0.0, 0.01),
        ("t0", cpss.hm(17), cpss.hm(21)), ("app_scale", 0.5, 1.5), ("batt_share", 0.0, 1.0)]


def sobol_part(nb=256):
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(msg="outage"), cal)
    rng = np.random.default_rng(7)
    k = len(PARS)
    Am = rng.random((nb, k)); Bm = rng.random((nb, k))
    mats = [Am, Bm] + [np.where(np.arange(k)[None, :] == i, Bm, Am) for i in range(k)]

    def to_cfg(u, sd):
        c = dict(base, seed=sd)
        for (name, lo, hi), x in zip(PARS, u):
            v = lo + (hi - lo) * x
            if name == "t0":
                c["t0"] = int(v)
            elif name == "app_scale":
                c["app_kw"] = (1.0 * v, 2.5 * v)
            else:
                c[name] = float(v)
        return c
    cfgs = [to_cfg(M[j], 30000 + j) for M in mats for j in range(nb)]     # common random numbers per row
    out = common.runmany(cfgs)
    res = {}
    for metric in ("under_int", "vmin", "viol"):
        y = np.array([float(o[metric]) for o in out]).reshape(len(mats), nb)
        yA, yB = y[0], y[1]
        var = np.var(np.concatenate([yA, yB]))
        S1, ST = [], []
        for i in range(k):
            yABi = y[2 + i]
            S1.append(float(np.mean(yB * (yABi - yA)) / var))          # Saltelli 2010
            ST.append(float(0.5 * np.mean((yA - yABi) ** 2) / var))   # Jansen 1999
        # bootstrap CIs
        bs1, bst = [], []
        for _ in range(500):
            idx = rng.integers(0, nb, nb)
            v = np.var(np.concatenate([yA[idx], yB[idx]]))
            bs1.append([np.mean(yB[idx] * (y[2 + i][idx] - yA[idx])) / v for i in range(k)])
            bst.append([0.5 * np.mean((yA[idx] - y[2 + i][idx]) ** 2) / v for i in range(k)])
        res[metric] = dict(par=[p[0] for p in PARS], S1=S1, ST=ST,
                           S1_ci=np.quantile(bs1, [0.025, 0.975], axis=0).tolist(),
                           ST_ci=np.quantile(bst, [0.025, 0.975], axis=0).tolist(), nb=nb, runs=len(cfgs))
        print(metric, res[metric]["ST"], flush=True)
    common.save("e2_sobol.json", res)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "grid"
    {"grid": grid_part, "sobol": sobol_part, "evherd": evherd_part}[part]()

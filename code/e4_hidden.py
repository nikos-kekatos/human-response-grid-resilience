#!/usr/bin/env python3
"""E4: hidden social state. Electricity theft (unmetered load, planned on metered data) and inverter
volt-var overrides change the true margin, the time to violation and what the AMI channel sees."""
import numpy as np
import analysis as A
import common
import cpss

NRUN = 100
EVENT = dict(msg="outage", seed_reach=0.4, pi_bar=0.4)


def stats(o):
    k = sum(x["viol"] for x in o); n = len(o)
    tv = [x["t_v"] for x in o if x["viol"]]
    det = {}
    for ch in ("head_k5_m1.00", "ami_m1.00", "info_m1.00", "volt"):
        lead = [x["t_v_abs"] - x["det"][ch] for x in o if x["viol"] and x["det"][ch] is not None]
        miss = sum(1 for x in o if x["viol"] and (x["det"][ch] is None or x["det"][ch] > x["t_v_abs"]))
        det[ch] = dict(lead_med=float(np.median(lead)) if lead else None, miss=miss)
    return dict(n=n, k=k, p=common.wilson(k, n), tv_med=float(np.median(tv)) if tv else None,
                vmin_med=float(np.median([x["vmin"] for x in o])), det=det)


def kstar_pair(case, c):
    """critical increment on the true and on the metered (operator) view, mean over 4 days at 20:00-21:30"""
    tl = [cpss.hm(20), cpss.hm(20, 30), cpss.hm(21), cpss.hm(21, 30)]
    tru, obs = [], []
    for sd in (3100, 3101, 3102, 3103):
        cc = dict(c, seed=sd)
        pop = cpss.population(case, cc, np.random.default_rng(sd))
        th = pop["theft"]
        pop_t = dict(pop); pop_t["base"] = pop["base"] * (1 + th[:, None])
        tru.append(min(A._bisect_inc(case, cc, pop_t, t) for t in tl))
        obs.append(min(A._bisect_inc(case, cc, pop, t) for t in tl))
    return float(np.mean(tru)), float(np.mean(obs))


def main():
    case = common.case()
    cal = common.calibrate(cpss.cfg())
    res = dict(theft=[], override=[], capov=[])
    for where in ("all", "end", "near"):
        for ts in (0.0, 0.05, 0.10, 0.20):
            if ts == 0 and where != "all":
                continue
            b = common.apply_cal(cpss.cfg(theft_share=ts, theft_frac=0.5, theft_where=where), cal)
            noev = common.runmany_det([dict(b, seed=50000 + i) for i in range(NRUN)])
            ev = common.runmany_det([dict(b, **EVENT, seed=50000 + i) for i in range(NRUN)])
            kt, ko = kstar_pair(case, b)
            res["theft"].append(dict(where=where, share=ts, noevent=stats(noev), event=stats(ev),
                                     kstar_true=kt, kstar_obs=ko))
            print("theft", where, ts, res["theft"][-1]["event"]["k"], kt, ko, flush=True)
    for pvs in (0.2, 0.4):
        for ov in (0.0, 0.15, 0.3, 0.6, 1.0):
            calp = common.calibrate(cpss.cfg(pv_share=pvs))
            b = common.apply_cal(cpss.cfg(pv_share=pvs, override_share=ov), calp)
            noev = common.runmany_det([dict(b, seed=51000 + i) for i in range(NRUN)])
            ev = common.runmany_det([dict(b, **EVENT, seed=51000 + i) for i in range(NRUN)])
            # midday export rumour (batteries discharge, PV at peak): overvoltage exposure
            ex = common.runmany([dict(b, msg="export", t0=cpss.hm(11, 30), win=(cpss.hm(12), cpss.hm(15)),
                                      seed_reach=0.6, pi_bar=0.4, app_dur=(180, 180), seed=52000 + i)
                                 for i in range(NRUN)])
            vmax = [x["vmax"] for x in ex]
            res["override"].append(dict(pv_share=pvs, share=ov, noevent=stats(noev), event=stats(ev),
                                        export_vmax_med=float(np.median(vmax)),
                                        export_over=common.wilson(sum(x["over_min"] > 0 for x in ex), NRUN),
                                        export_over_min=float(np.mean([x["over_min"] for x in ex]))))
            print("override", pvs, ov, res["override"][-1]["event"]["k"], flush=True)
    for cs in (0.0, 0.25, 0.5):
        b = common.apply_cal(cpss.cfg(cap_override_share=cs), cal)
        ev = common.runmany_det([dict(b, **EVENT, seed=53000 + i) for i in range(NRUN)])
        noev = common.runmany_det([dict(b, seed=53000 + i) for i in range(NRUN)])
        res["capov"].append(dict(share=cs, noevent=stats(noev), event=stats(ev)))
    common.save("e4_hidden.json", res)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Robustness analyses (set 6), one gated script, output results/robust6.json.
(A) sustained-violation criterion (spell >= 10 min) for the E2 outage map (same seeds as e2_riskmap grid) and the
    E6 strategies with the operator alerted from 18:30 (same seeds as e6_timing b);
(B) Sobol indices over the reach and belief ranges anchored in the literature (reach 0.02-0.3, belief 0.05-0.27),
    other factors as in E2;
(C) E6 restoration with thermal ratings 1.5 and 2.0 times the median normal-day peak (default 1.3), one-step vs
    staged, with and without the rumour, and the split of the loss into interruption and undervoltage parts."""
import numpy as np
import common
import cpss
import e2_riskmap as E2
from e6_compound import STRATS, RUMOUR, OUT, NRUN as N6, stats as s6

NRUN = 100


def main():
    cal = common.calibrate(cpss.cfg())
    res = dict(map10=[], e6_10={}, sobol_anchored={}, rating={})
    # ---- (A) E2 map
    base = common.apply_cal(cpss.cfg(msg="outage"), cal)
    R = [0.05, 0.1, 0.2, 0.4, 0.6, 0.8]; PI = [0.05, 0.15, 0.25, 0.4, 0.5]
    out = common.runmany([dict(base, seed_reach=r, pi_bar=p, seed=20000 + i) for r in R for p in PI for i in range(NRUN)])
    for a, r in enumerate(R):
        for b, p in enumerate(PI):
            o = out[(a * len(PI) + b) * NRUN:(a * len(PI) + b + 1) * NRUN]
            res["map10"].append(dict(r=r, pi=p, k=sum(x["viol"] for x in o), k10=sum(x["viol10"] for x in o)))
    print("map10", [(x["r"], x["pi"], x["k"], x["k10"]) for x in res["map10"]], flush=True)
    # ---- (A) E6 strategies, operator alerted from the rumour time
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    for name, kw in STRATS.items():
        c = dict(b6, **kw, alarm_from=b6["t0"])
        o = common.runmany([dict(c, seed=70000 + i) for i in range(N6)])
        res["e6_10"][name] = dict(k=sum(x["viol"] for x in o), k10=sum(x["viol10"] for x in o),
                                  res_def=float(np.mean([x["res_def"] for x in o])),
                                  res_int=float(np.mean([x["res_int"] for x in o])),
                                  ens=float(np.mean([x["ens"] for x in o])))
        print("e6", name, res["e6_10"][name], flush=True)
    # ---- (B) Sobol over anchored ranges
    E2.PARS = [("seed_reach", 0.02, 0.3), ("pi_bar", 0.05, 0.27)] + [p for p in E2.PARS if p[0] not in ("seed_reach", "pi_bar")]
    saved = common.save
    common.save = lambda name, obj: res.__setitem__("sobol_anchored", obj)
    E2.sobol_part()
    common.save = saved
    # ---- (C) rating sensitivity and loss split
    rat = np.array(b6["rating"], dtype=float)
    for mult in (1.3, 1.5, 2.0):
        for name in ("none", "staged"):
            for tag, extra in (("rumour", {}), ("no_rumour", dict(msg=None))):
                c = dict(b6, **STRATS[name], **extra, rating=rat * mult / 1.3)
                o = common.runmany([dict(c, seed=70000 + i) for i in range(N6)])
                st = s6(o); st["res_int"] = float(np.mean([x["res_int"] for x in o]))
                res["rating"]["%.1f_%s_%s" % (mult, name, tag)] = st
                print("rating", mult, name, tag, st["k"], round(st["res_def"], 2), round(st["res_int"], 2),
                      round(st["trips"], 3), flush=True)
    common.save("robust6.json", res)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Robustness analyses (set 7), one gated script, output results/robust7.json.
(A) E6 with the reclose back-off per branch instead of feeder-wide: strategies with and without the rumour, and
    one-step vs staged at cold-load pickup factors 1.0-2.0 without the rumour;
(B) staging with 10-min gaps at cold-load pickup factors 1.0-2.0 without the rumour (feeder-wide back-off);
(C) E3 in the transition region (outage warning, reach 0.4, belief 0.25): correction reach x efficacy x latency."""
import numpy as np
import common
import cpss
from e6_compound import STRATS, RUMOUR, OUT, NRUN as N6, stats as s6

NRUN = 100


def main():
    cal = common.calibrate(cpss.cfg())
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    b6 = dict(b6, alarm_from=b6["t0"])
    res = dict(branch={}, branch_clpu={}, gap10_clpu={}, e3_transition=[])
    # ---- (A)
    for name in ("none", "correction", "tap_raise", "staged", "combined"):
        for tag, extra in (("rumour", {}), ("no_rumour", dict(msg=None))):
            c = dict(b6, **STRATS[name], **extra, backoff="branch")
            st = s6(common.runmany([dict(c, seed=70000 + i) for i in range(N6)]))
            res["branch"]["%s_%s" % (name, tag)] = st
            print("branch", name, tag, st["k"], round(st["res_def"], 2), round(st["trips"], 3), flush=True)
    for k in (1.0, 1.5, 2.0):
        for name in ("none", "staged"):
            c = dict(b6, msg=None, clpu_k=k, **STRATS[name], backoff="branch")
            st = s6(common.runmany([dict(c, seed=72000 + i) for i in range(N6)]))
            res["branch_clpu"]["%.1f_%s" % (k, name)] = st
            print("branch_clpu", k, name, st["k"], round(st["res_def"], 2), round(st["trips"], 3), flush=True)
    # ---- (B)
    for k in (1.0, 1.5, 2.0):
        c = dict(b6, msg=None, clpu_k=k, outage=dict(OUT, staged=True, n_stage=3, stage_gap=10))
        st = s6(common.runmany([dict(c, seed=72000 + i) for i in range(N6)]))
        res["gap10_clpu"]["%.1f" % k] = st
        print("gap10", k, st["k"], round(st["res_def"], 2), round(st["trips"], 3), flush=True)
    # ---- (C)
    b3 = common.apply_cal(cpss.cfg(msg="outage", seed_reach=0.4, pi_bar=0.25, strategy=("correct",), dO_med=10.0), cal)
    o = common.runmany([dict(b3, strategy=(), seed=40000 + i) for i in range(NRUN)])
    res["e3_transition"].append(dict(r_c=None, eps=None, L=None, k=sum(x["viol"] for x in o), k10=sum(x["viol10"] for x in o),
                                     viol_min=float(np.mean([x["viol_min"] for x in o]))))
    print("e3t none", res["e3_transition"][-1], flush=True)
    for rc in (0.2, 0.4, 0.8):
        for eps in (0.3, 0.6, 0.9):
            for L in (0, 10, 30):
                o = common.runmany([dict(b3, r_c=rc, eps=eps, t_force_alarm=b3["t0"] + L, seed=40000 + i) for i in range(NRUN)])
                res["e3_transition"].append(dict(r_c=rc, eps=eps, L=L, k=sum(x["viol"] for x in o),
                                                 k10=sum(x["viol10"] for x in o),
                                                 viol_min=float(np.mean([x["viol_min"] for x in o]))))
            print("e3t", rc, eps, [(x["k"], x["k10"]) for x in res["e3_transition"][-3:]], flush=True)
    common.save("robust7.json", res)


if __name__ == "__main__":
    main()

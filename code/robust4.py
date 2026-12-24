#!/usr/bin/env python3
"""Robustness analyses (set 4), output results/robust4.json:
(3) automatic OLTC with line-drop compensation as an operator-free baseline: regulator point bus 6 (index 5), lower
    threshold = lowest daily minimum at that bus over 60 normal days minus 0.001 pu (it never acts on a normal day),
    band 0.02 pu, 2-min delay, 3 steps of 0.625 %; E6 scenario with and without rumour, and the E2/E3 events at 19:00;
(2a) E4 theft with the feeder planned on true load (feeder head sees the stolen load), same events as E4;
(2b) E1 population size with the household load per customer fixed so that total household load equals the default
    (s = s_2700 * 2700 / N), no replanning."""
import numpy as np
import common
import cpss
import e4_hidden
from e1_validation import R_GRID
from e6_compound import STRATS, RUMOUR, OUT

NRUN = 100


def main():
    cal = common.calibrate(cpss.cfg())
    res = dict(oltc={}, theft_true=[], n_fixed={})
    # ---- (3) regulator threshold from normal days
    b0 = common.apply_cal(cpss.cfg(), cal)
    o = common.runmany([dict(b0, seed=3000 + i, ret=["V"], keep=True) for i in range(60)])
    vmin_reg = [float(np.nanmin(np.asarray(x["V"])[:, 5])) for x in o]
    low = min(vmin_reg) - 0.001
    res["oltc"]["oltc_low"] = low; res["oltc"]["normal_min_at_reg"] = [min(vmin_reg), float(np.median(vmin_reg))]
    ol = dict(auto_oltc=True, oltc_bus=5, oltc_low=low, oltc_band=0.02, oltc_delay=2)
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    b6 = dict(b6, alarm_from=b6["t0"])
    for name, kw in (("auto_oltc", ol), ("auto_oltc_correction", dict(ol, **STRATS["correction"]))):
        for tag, extra in (("", {}), ("_no_rumour", dict(msg=None))):
            out = common.runmany([dict(b6, **kw, **extra, seed=70000 + i) for i in range(200)])
            from e6_compound import stats as s6
            res["oltc"][name + tag] = s6(out)
            print("oltc", name + tag, res["oltc"][name + tag]["k"], res["oltc"][name + tag]["res_def"], flush=True)
    for r in (0.4, 0.6):
        for tag, kw in (("plain", {}), ("auto_oltc", ol)):
            c = dict(common.apply_cal(cpss.cfg(msg="outage", seed_reach=r, pi_bar=0.4), cal), **kw)
            out = common.runmany([dict(c, seed=40000 + i) for i in range(NRUN)])
            k = sum(x["viol"] for x in out); tv = [x["t_v"] for x in out if x["viol"]]
            res["oltc"]["event_r%.1f_%s" % (r, tag)] = dict(k=k, p=common.wilson(k, NRUN),
                                                            tv_med=float(np.median(tv)) if tv else None,
                                                            viol_min=float(np.mean([x["viol_min"] for x in out])))
            print("oltc event", r, tag, k, flush=True)
    # ---- (2a) theft planned on true load
    for where, ts in (("all", 0.1), ("all", 0.2), ("end", 0.1), ("end", 0.2)):
        c0 = cpss.cfg(theft_share=ts, theft_frac=0.5, theft_where=where, plan_on_true=True)
        calt = common.calibrate(c0)
        b = common.apply_cal(c0, calt)
        noev = common.runmany_det([dict(b, seed=50000 + i) for i in range(NRUN)])
        ev = common.runmany_det([dict(b, **e4_hidden.EVENT, seed=50000 + i) for i in range(NRUN)])
        res["theft_true"].append(dict(where=where, share=ts, s=float(calt["s"]), noevent=e4_hidden.stats(noev),
                                      event=e4_hidden.stats(ev)))
        print("theft_true", where, ts, calt["s"], res["theft_true"][-1]["event"]["k"], flush=True)
    # ---- (2b) population size with fixed household load per customer (no replanning)
    for N in (900, 5400):
        s_fix = float(cal["s"]) * 2700 / N
        c = dict(common.apply_cal(cpss.cfg(N=N, msg="outage", d_med=30.0, d_sig=0.8), cal), s=s_fix)
        nn = common.runmany([dict(c, msg=None, seed=3000 + i) for i in range(60)])
        out = common.runmany([dict(c, seed_reach=r, seed=10000 + i) for r in R_GRID for i in range(NRUN)])
        rows = []
        for j, r in enumerate(R_GRID):
            oo = out[j * NRUN:(j + 1) * NRUN]
            tv = [x["t_v"] for x in oo if x["viol"]]
            rows.append(dict(r=r, k=sum(x["viol"] for x in oo), tv_med=float(np.median(tv)) if tv else None))
        res["n_fixed"][str(N)] = dict(s=s_fix, normal_viol=sum(x["viol"] for x in nn), rows=rows)
        print("n_fixed", N, s_fix, res["n_fixed"][str(N)]["normal_viol"], [x["k"] for x in rows], flush=True)
    common.save("robust4.json", res)


if __name__ == "__main__":
    main()

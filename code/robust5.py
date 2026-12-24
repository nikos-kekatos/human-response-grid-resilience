#!/usr/bin/env python3
"""Robustness analyses (set 5), one gated script, output results/robust5.json.
(A) day-level load variability unknown to planning and bands (day_err 0.03 / 0.06, common shift +-30 min):
    normal days (violations, feeder-head false alarms from 15:00 and from 19:00), E5-like events, E2 sub-map;
(B) E3 grid subset with automatic OLTC, and the 10-minute violation metric with and without it;
(C) E6 sequence of ten events with the belief logit centred on a fixed trust of 0.6;
(D) E6 without rumour at high cold-load pickup factors: one-step vs staged restoration."""
import numpy as np
import common
import cpss
import e3_race
from e6_compound import STRATS, RUMOUR, OUT, NRUN as N6, stats as s6

NRUN = 100
DAY = [(0.03, 30), (0.06, 30)]
HEAD = "head_k5_m1.00"


def det_summary(out):
    tv = [x for x in out if x["viol"]]
    lead = [x["t_v_abs"] - x["det"][HEAD] for x in tv if x["det"][HEAD] is not None and x["det"][HEAD] <= x["t_v_abs"]]
    return dict(k=len(tv), head_before=len(lead), head_lead_med=float(np.median(lead)) if lead else None,
                k10=sum(x["viol10"] for x in out))


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(), cal)
    res = dict(day={}, e3_oltc=[], seq_fixed_centre=[], staged_noclpu={})
    # ---- (A)
    for de, ds in DAY:
        tag = "%.2f" % de
        d = res["day"][tag] = {}
        for frm, lab in ((cpss.hm(15), "from15"), (cpss.hm(19), "from19")):
            out = common.runmany_det([dict(base, day_err=de, day_shift=ds, alarm_from=frm, seed=3000 + i) for i in range(60)])
            d["normal_" + lab] = dict(viol=sum(x["viol"] for x in out),
                                      head_alarms=sum(x["det"][HEAD] is not None for x in out))
            print("day", tag, lab, d["normal_" + lab], flush=True)
        for r in (0.4, 0.6):
            e = dict(msg="outage", seed_reach=r, pi_bar=0.4, info_phi=0.05, alarm_from=cpss.hm(19))
            out = common.runmany_det([dict(base, **e, day_err=de, day_shift=ds, seed=60000 + i) for i in range(NRUN)])
            d["event_r%.1f" % r] = det_summary(out)
            print("day", tag, "event", r, d["event_r%.1f" % r], flush=True)
        m = d["map"] = []
        for r in (0.1, 0.2, 0.4):
            for p in (0.25, 0.4):
                out = common.runmany([dict(base, msg="outage", seed_reach=r, pi_bar=p, day_err=de, day_shift=ds,
                                           seed=10000 + i) for i in range(NRUN)])
                tv = [x["t_v"] for x in out if x["viol"]]
                m.append(dict(r=r, pi=p, k=sum(x["viol"] for x in out), tv_med=float(np.median(tv)) if tv else None))
                print("day", tag, "map", r, p, m[-1]["k"], flush=True)
    # ---- (B)
    b3 = common.apply_cal(cpss.cfg(**e3_race.SCEN, strategy=("correct",), dO_med=10.0), cal)
    ol = dict(auto_oltc=True, oltc_bus=5, oltc_low=0.9716102941224617, oltc_band=0.02, oltc_delay=2)  # robust4.json
    for tag, kw in (("plain", {}), ("auto_oltc", ol)):
        out = common.runmany([dict(b3, **kw, strategy=(), seed=40000 + i) for i in range(NRUN)])
        res["e3_oltc"].append(dict(variant=tag, r_c=None, eps=None, L=None, k=sum(x["viol"] for x in out),
                                   k10=sum(x["viol10"] for x in out), viol_min=float(np.mean([x["viol_min"] for x in out]))))
        for rc in (0.4, 0.8):
            for eps in (0.6, 0.9):
                for L in (0, 10, 30):
                    out = common.runmany([dict(b3, **kw, r_c=rc, eps=eps, t_force_alarm=b3["t0"] + L, seed=40000 + i)
                                          for i in range(NRUN)])
                    res["e3_oltc"].append(dict(variant=tag, r_c=rc, eps=eps, L=L, k=sum(x["viol"] for x in out),
                                               k10=sum(x["viol10"] for x in out),
                                               viol_min=float(np.mean([x["viol_min"] for x in out]))))
                print("e3", tag, rc, eps, [x["k"] for x in res["e3_oltc"][-3:]], [x["k10"] for x in res["e3_oltc"][-3:]], flush=True)
    # ---- (C) same update rules and seeds as e6_seq_t0.py, logit centred on 0.6
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    b6 = dict(b6, alarm_from=b6["t0"])
    for policy in ("correction", "dr_call"):
        tau, kappa0, kinf, hh, delta, rec = 0.6, 0.6, 0.2, 3.0, 0.3, 0.05
        for n_ev in range(10):
            kappa = kinf + (kappa0 - kinf) * np.exp(-n_ev / hh)
            c = dict(b6, outage=None, tau_mean=float(tau), tau_center=0.6, kappa=float(kappa), **STRATS[policy])
            out = common.runmany([dict(c, seed=71000 + 1000 * n_ev + i) for i in range(N6)])
            st = s6(out); bel = float(np.mean([x["believers"] for x in out]))
            res["seq_fixed_centre"].append(dict(policy=policy, event=n_ev + 1, tau=float(tau), kappa=float(kappa),
                                                believers=bel, **st))
            print("seq", policy, n_ev + 1, round(tau, 3), round(bel, 3), st["k"], flush=True)
            tau = min(0.95, tau * (1 - delta * bel) + rec * (0.6 - tau))
    # ---- (D)
    for k in (1.0, 1.5, 2.0):
        for name in ("none", "staged"):
            c = dict(b6, msg=None, clpu_k=k, **STRATS[name])
            res["staged_noclpu"]["%.1f_%s" % (k, name)] = s6(common.runmany([dict(c, seed=72000 + i) for i in range(N6)]))
            print("stage", k, name, res["staged_noclpu"]["%.1f_%s" % (k, name)]["k"],
                  res["staged_noclpu"]["%.1f_%s" % (k, name)]["res_def"], flush=True)
    common.save("robust5.json", res)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""E1 post-processing: repeat the mean-field predictions with the AC critical increment (volt-var
included). kappa*_AC(t) = kappa*_lin(t) x ratio(t), where ratio = AC/LinDistFlow at the 12 evening minutes
of E1(a), interpolated in time and held constant outside 17:00-22:30."""
import json
import os

import numpy as np

import analysis as A
import common
import cpss
from e1_validation import DELAYS, R_GRID


def main():
    f = os.path.join(common.RES, "e1_main.json")
    d = json.load(open(f))
    case = common.case()
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(msg="outage"), cal)
    # event-consistent critical acting fraction: LinDistFlow on volt-var margins vs AC with volt-var,
    # with battery inverters losing reactive headroom while they precharge
    t = np.array(d["kappa_acc"]["t"])
    al, aa, an = [], [], []
    for tt in t:
        l_, a_, n_ = [], [], []
        for sd in (3100, 3101, 3102, 3103):
            cc = dict(base, seed=sd)
            pop = cpss.population(case, cc, np.random.default_rng(sd))
            l_.append(A.crit_fraction(case, cc, pop, int(tt), lin=True, vv=True))
            a_.append(A.crit_fraction(case, cc, pop, int(tt)))
            n_.append(A.crit_fraction(case, cc, pop, int(tt), vv=False))
        al.append(float(np.mean(l_))); aa.append(float(np.mean(a_))); an.append(float(np.mean(n_)))
    d["afrac_acc"] = dict(t=t.tolist(), lin_vv=al, ac_vv=aa, ac_novv=an)
    print("a* lin/ac", list(zip(al, aa)), flush=True)
    ratio = np.array(aa) / np.array(al)
    kl = np.array(d["2700"]["kstar"])
    kac = kl * np.interp(np.arange(len(kl)), t, ratio)
    out = {}
    for dn, (dm, dsg) in DELAYS.items():
        c = dict(base, d_med=dm, d_sig=dsg)
        S, K, Ki = A.kernel(case, c, [0, 1, 2])
        pe = A.pi_eff(c); kb = A.mean_degree(case, c)
        rows = dict(pred=[], lower=[], upper=[], pred_lin=[])
        for r in R_GRID:
            E = A.mf_exposure(dict(c, seed_reach=r), kb, pi_eff=pe)
            P = A.acting_power(E, S, K, pe); Pi = A.acting_power(E, S, Ki, pe)
            t0 = c["t0"]
            rows["pred"].append(A.first_cross(P, kac, t0))
            rows["lower"].append(A.first_cross(Pi, kac, t0))
            rows["upper"].append(A.upper_bound(E, S, K, pe, kac, t0))
            rows["pred_lin"].append(A.first_cross(P, kl, t0))
        out[dn] = rows
        print(dn, rows, flush=True)
    d["mf_ac"] = out
    d["kstar_ac"] = kac.tolist()
    d["ratio_ac_lin"] = ratio.tolist()
    json.dump(d, open(f, "w"), indent=1)


if __name__ == "__main__":
    main()

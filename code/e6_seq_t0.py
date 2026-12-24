#!/usr/bin/env python3
"""E6 with the operator alerted only from the rumour time (alarm_from = t0 = 18:30), for the parts of E6 that
e6_timing.py does not cover: the cold-load pickup sweep (operator strategies) and the sequence of ten rumour events.
Same seeds, update rules and strategies as e6_compound.py. Output results/e6_t0_extra.json."""
import numpy as np
import common
import cpss
from e6_compound import STRATS, RUMOUR, OUT, NRUN, stats


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    base = dict(base, alarm_from=base["t0"])
    res = dict(clpu={}, sequence=[])
    for k in (0.3, 0.6, 1.0):
        for name in ("none", "staged", "combined"):
            c = dict(base, clpu_k=k, **STRATS[name])
            res["clpu"]["%.1f_%s" % (k, name)] = stats(common.runmany([dict(c, seed=72000 + i) for i in range(NRUN)]))
    for policy in ("correction", "dr_call"):
        tau, kappa0, kinf, hh, delta, rec = 0.6, 0.6, 0.2, 3.0, 0.3, 0.05
        for n_ev in range(10):
            kappa = kinf + (kappa0 - kinf) * np.exp(-n_ev / hh)
            c = dict(base, outage=None, tau_mean=float(tau), kappa=float(kappa), **STRATS[policy])
            out = common.runmany([dict(c, seed=71000 + 1000 * n_ev + i) for i in range(NRUN)])
            st = stats(out)
            bel = float(np.mean([x["believers"] for x in out]))
            ta = [x["t_action"] for x in out if x["t_action"] is not None]
            res["sequence"].append(dict(policy=policy, event=n_ev + 1, tau=float(tau), kappa=float(kappa),
                                        believers=bel, n_action=len(ta), **st))
            print(policy, n_ev + 1, round(tau, 3), round(kappa, 3), st["k"], flush=True)
            tau = min(0.95, tau * (1 - delta * bel) + rec * (0.6 - tau))
    common.save("e6_t0_extra.json", res)


if __name__ == "__main__":
    main()

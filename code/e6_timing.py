#!/usr/bin/env python3
"""E6 timing check: when does the operator act relative to the rumour at 18:30?
(a) the E6 design (combined channel, alarms from 15:00), with alarm and action times recorded;
(b) the operator alerted only from the rumour time (alarm_from = 18:30), with and without the rumour.
Same seeds as e6_compound.py. Output results/e6_timing.json. Does not touch e6_compound.json."""
import numpy as np
import common
import cpss
from e6_compound import STRATS, RUMOUR, OUT, NRUN, stats


def timing(o, t0):
    ta = [x["t_action"] for x in o if x["t_action"] is not None]
    tl = [x["t_alarm"] for x in o if x["t_alarm"] is not None]
    return dict(n_alarm=len(tl), n_action=len(ta),
                alarm_med=float(np.median(tl)) if tl else None,
                action_med=float(np.median(ta)) if ta else None,
                action_before_rumour=int(sum(t < t0 for t in ta)))


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    t0 = base["t0"]
    res = dict(t0=t0, a={}, b={}, b_no_rumour={})
    for name, kw in STRATS.items():
        if name == "none":
            continue
        c = dict(base, **kw)
        o = common.runmany([dict(c, seed=70000 + i) for i in range(NRUN)])
        res["a"][name] = dict(timing=timing(o, t0), **stats(o))
        cb = dict(c, alarm_from=t0)
        o = common.runmany([dict(cb, seed=70000 + i) for i in range(NRUN)])
        res["b"][name] = dict(timing=timing(o, t0), **stats(o))
        o = common.runmany([dict(cb, msg=None, seed=70000 + i) for i in range(NRUN)])
        res["b_no_rumour"][name] = dict(timing=timing(o, t0), **stats(o))
        print(name, res["a"][name]["timing"], res["b"][name]["k"], res["b"][name]["res_def"], flush=True)
    common.save("e6_timing.json", res)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Robustness: (a) E6 stage gap 10 and 20 min (30 min is in e6_timing.json), operator
alerted from 18:30; (b) E3 with an operator who abandons the action after three failed retries.
Output results/robust_ops.json. Same seeds as e6_timing.py and e3_race.py."""
import common
import cpss
import e3_race
from e6_compound import STRATS, RUMOUR, OUT, NRUN, stats


def main():
    cal = common.calibrate(cpss.cfg())
    res = dict(stage={}, abandon=[])
    base = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    base = dict(base, alarm_from=base["t0"])
    for gap in (10, 20):
        for name in ("staged", "combined"):
            kw = dict(STRATS[name]); kw["outage"] = dict(OUT, staged=True, n_stage=3, stage_gap=gap)
            c = dict(base, **kw)
            res["stage"]["%d_%s" % (gap, name)] = stats(common.runmany([dict(c, seed=70000 + i) for i in range(NRUN)]))
            res["stage"]["%d_%s_no_rumour" % (gap, name)] = stats(
                common.runmany([dict(c, msg=None, seed=70000 + i) for i in range(NRUN)]))
            print("stage", gap, name, res["stage"]["%d_%s" % (gap, name)]["res_def"], flush=True)
    b3 = common.apply_cal(cpss.cfg(**e3_race.SCEN, strategy=("correct",), dO_med=10.0), cal)
    for h in (0.01, 0.1, 0.3):
        for L in (0, 30):
            o = common.runmany([dict(b3, hep=h, abandon=True, t_force_alarm=b3["t0"] + L, seed=41000 + i)
                                for i in range(e3_race.NRUN)])
            res["abandon"].append(dict(hep=h, L=L, n_action=sum(x["t_action"] is not None for x in o),
                                       **e3_race.stats(o)))
            print("abandon", h, L, res["abandon"][-1]["k"], res["abandon"][-1]["viol_min"], flush=True)
    common.save("robust_ops.json", res)


if __name__ == "__main__":
    main()

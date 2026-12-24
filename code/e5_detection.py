#!/usr/bin/env python3
"""E5: situational awareness. Detection delay of each observation channel against the time to
violation, and false alarms on normal, herding and benign-chatter days."""
import sys
import numpy as np
import common
import cpss

NRUN = 100


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(), cal)
    # "t0" mode (2026-11-15): detection and false-alarm window start at the injection time 19:00, so a burst of
    # unrelated posts before the message cannot count as an early detection. Default mode keeps 15:00.
    T0MODE = len(sys.argv) > 1 and sys.argv[1] == "t0"
    if T0MODE:
        base = dict(base, alarm_from=cpss.hm(19))
    res = dict(events=[], negatives={})
    ev_cfgs = []
    for msg in ("outage", "discount"):
        for r in (0.4, 0.6, 0.8):
            for p in (0.4, 0.5):
                for phi in (0.01, 0.05):
                    ev_cfgs.append(dict(msg=msg, seed_reach=r, pi_bar=p, info_phi=phi))
    for k, e in enumerate(ev_cfgs):
        out = common.runmany_det([dict(base, **e, info_burst_p=0.3, seed=60000 + 100 * k + i) for i in range(NRUN)])
        res["events"].append(dict(cfg=e, runs=[dict(viol=o["viol"], t_v_abs=o["t_v_abs"], det=o["det"]) for o in out]))
        print(e, sum(o["viol"] for o in out), flush=True)
    negs = dict(normal=dict(), herding=dict(timer_share=0.9, timer_rand=0),
                chatter=dict(info_burst_p=1.0), chatter_strong=dict(info_burst_p=1.0, info_burst_rate=3.0))
    for name, kw in negs.items():
        out = common.runmany_det([dict(base, **kw, seed=3000 + i) for i in range(60)])
        res["negatives"][name] = [dict(viol=o["viol"], det=o["det"]) for o in out]
        print(name, sum(o["viol"] for o in out), flush=True)
    common.save("e5_detection_t0.json" if T0MODE else "e5_detection.json", res)


if __name__ == "__main__":
    main()

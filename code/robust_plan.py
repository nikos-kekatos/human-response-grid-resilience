#!/usr/bin/env python3
"""Robustness: E2 outage risk map with the feeder planned to another target.
Run as CPSS_VPLAN=0.96 python3 robust_plan.py -> results/e2_plan_0.960.json (same seeds as E2)."""
import common
import cpss
from e2_riskmap import stats, NRUN


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(msg="outage"), cal)
    R = [0.05, 0.1, 0.2, 0.4, 0.6, 0.8]; PI = [0.05, 0.15, 0.25, 0.4, 0.5]
    cfgs = [dict(base, seed_reach=r, pi_bar=p, seed=20000 + i) for r in R for p in PI for i in range(NRUN)]
    out = common.runmany(cfgs)
    res = dict(v_plan=common.V_PLAN, s=float(cal["s"]),
               rpi_outage=[dict(r=r, pi=p, **stats(out[(a * len(PI) + b) * NRUN:(a * len(PI) + b + 1) * NRUN]))
                           for a, r in enumerate(R) for b, p in enumerate(PI)])
    common.save("e2_plan_%.3f.json" % common.V_PLAN, res)
    print("done", common.V_PLAN, cal["s"], flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Mean-field final acting share A_inf = pi_eff * E_inf for the E3 and E6 scenarios and the edge of the reported
ranges, against the critical acting fraction 0.085 (RESULTS.md 1a). Writes results/acting_share.json."""
import json, os
import analysis as A
import common
import cpss
case = common.case(); cal = common.calibrate(cpss.cfg())
out = {}
for name, kw in (("E3 r0.6 pi0.4", dict(seed_reach=0.6, pi_bar=0.4)), ("E6 r0.4 pi0.4", dict(seed_reach=0.4, pi_bar=0.4, t0=cpss.hm(18, 30))),
                 ("reported edge r0.3 pi0.27", dict(seed_reach=0.3, pi_bar=0.27)), ("E1 default r0.2 pi0.25", dict(seed_reach=0.2, pi_bar=0.25))):
    c = common.apply_cal(cpss.cfg(msg="outage", **kw), cal)
    kb = A.mean_degree(case, c); pe = A.pi_eff(c); E = A.mf_exposure(c, kb, pi_eff=pe)
    out[name] = dict(A_inf=float(pe * E[-1]), ratio=float(pe * E[-1] / 0.085))
    print(name, out[name])
json.dump(out, open(os.path.join(common.RES, "acting_share.json"), "w"), indent=1)

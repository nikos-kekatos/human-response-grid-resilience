#!/usr/bin/env python3
"""E4 incremental risk of the rumour under hidden behaviour (theft, volt-var override, charger cap override).
Reruns every E4 configuration with the seeds of e4_hidden.py (paired: day i with and without the rumour shares
the seed) and stores per-run violation indicator, minutes below 0.95 pu and the under-voltage integral.
Delta P_v = P(viol | rumour, hidden) - P(viol | no rumour, hidden), paired Wilson interval on the discordance
(Newcombe method 10 for paired proportions) and a paired bootstrap interval of the change in mean violation minutes.
Output results/e4_increment.json and results/e4_increment.md. Does not touch e4_hidden.json."""
import json, math, os
import numpy as np
import common
import cpss
from e4_hidden import EVENT, NRUN


def newcombe_paired(a, b, c, d, z=1.96):
    """difference p1 - p2 for paired binary data; a = both 1, b = rumour 1 only, c = no-rumour 1 only, d = neither."""
    n = a + b + c + d
    p1, p2 = (a + b) / n, (a + c) / n
    _, l1, u1 = common.wilson(a + b, n, z); _, l2, u2 = common.wilson(a + c, n, z)
    dlt = p1 - p2
    A = (a + b) * (c + d) * (a + c) * (b + d)
    phi = 0.0 if A == 0 else (a * d - b * c) / math.sqrt(A)
    if a * d - b * c > 0:   # Newcombe continuity-free variant: phi* uses max(ad - bc - n/2, 0)
        phi = 0.0 if A == 0 else max(a * d - b * c - n / 2, 0) / math.sqrt(A)
    dl = math.sqrt(max((p1 - l1) ** 2 - 2 * phi * (p1 - l1) * (u2 - p2) + (u2 - p2) ** 2, 0))
    du = math.sqrt(max((u1 - p1) ** 2 - 2 * phi * (u1 - p1) * (p2 - l2) + (p2 - l2) ** 2, 0))
    return dlt, max(-1.0, dlt - dl), min(1.0, dlt + du)


def boot_diff(x, y, B=2000, seed=0):
    x, y = np.asarray(x, float), np.asarray(y, float); d = x - y
    rng = np.random.default_rng(seed)
    m = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)]
    return float(d.mean()), float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def pair(b, seed0):
    noev = common.runmany([dict(b, seed=seed0 + i) for i in range(NRUN)])
    ev = common.runmany([dict(b, **EVENT, seed=seed0 + i) for i in range(NRUN)])
    vr = np.array([x["viol"] for x in ev]); vn = np.array([x["viol"] for x in noev])
    a = int((vr & vn).sum()); bb = int((vr & ~vn).sum()); c = int((~vr & vn).sum()); d = int((~vr & ~vn).sum())
    dp = newcombe_paired(a, bb, c, d)
    mr = [x["viol_min"] for x in ev]; mn = [x["viol_min"] for x in noev]
    ur = [x["under_int"] for x in ev]; un = [x["under_int"] for x in noev]
    return dict(k_rumour=int(vr.sum()), k_no_rumour=int(vn.sum()), table=dict(both=a, rumour_only=bb, no_rumour_only=c, neither=d),
                p_rumour=common.wilson(int(vr.sum()), NRUN), p_no_rumour=common.wilson(int(vn.sum()), NRUN),
                dP=dp, share_due_to_rumour=dp[0] / (vr.mean()) if vr.mean() > 0 else None,
                vmin_rumour=float(np.mean(mr)), vmin_no_rumour=float(np.mean(mn)), dvmin=boot_diff(mr, mn),
                under_rumour=float(np.mean(ur)), under_no_rumour=float(np.mean(un)), dunder=boot_diff(ur, un))


def main():
    cal = common.calibrate(cpss.cfg())
    rows = []
    for where in ("all", "end", "near"):
        for ts in (0.0, 0.05, 0.10, 0.20):
            if ts == 0 and where != "all":
                continue
            b = common.apply_cal(cpss.cfg(theft_share=ts, theft_frac=0.5, theft_where=where), cal)
            rows.append(dict(family="theft", config="%s %.2f" % (where, ts), **pair(b, 50000)))
            print(rows[-1]["family"], rows[-1]["config"], rows[-1]["k_rumour"], rows[-1]["k_no_rumour"], flush=True)
    for pvs in (0.2, 0.4):
        calp = common.calibrate(cpss.cfg(pv_share=pvs))
        for ov in (0.0, 0.15, 0.3, 0.6, 1.0):
            b = common.apply_cal(cpss.cfg(pv_share=pvs, override_share=ov), calp)
            rows.append(dict(family="override", config="PV %.1f, override %.2f" % (pvs, ov), **pair(b, 51000)))
            print(rows[-1]["family"], rows[-1]["config"], rows[-1]["k_rumour"], rows[-1]["k_no_rumour"], flush=True)
    for cs in (0.0, 0.25, 0.5):
        b = common.apply_cal(cpss.cfg(cap_override_share=cs), cal)
        rows.append(dict(family="cap_override", config="%.2f" % cs, **pair(b, 53000)))
        print(rows[-1]["family"], rows[-1]["config"], rows[-1]["k_rumour"], rows[-1]["k_no_rumour"], flush=True)
    # consistency with the stored E4 counts
    st = json.load(open(os.path.join(common.RES, "e4_hidden.json")))
    stored = [(r["event"]["k"], r["noevent"]["k"]) for fam in ("theft", "override", "capov") for r in st[fam]]
    match = [(r["k_rumour"], r["k_no_rumour"]) == s for r, s in zip(rows, stored)]
    common.save("e4_increment.json", dict(n=NRUN, event=EVENT, rows=rows, matches_e4_hidden=all(match), match=match))
    L = ["# E4 incremental risk of the rumour under hidden behaviour (%d paired days per configuration)" % NRUN, "",
         "Event: outage rumour, seed reach 0.4, belief 0.4 (as E4). Pairs share the seed (common random numbers).",
         "Delta P_v = P(viol | rumour, hidden) - P(viol | no rumour, hidden), 95%% paired Newcombe-Wilson interval. "
         "Share due to rumour = Delta P_v / P(viol | rumour). Viol min = mean minutes with feeder minimum below 0.95 pu; "
         "Delta viol min with 95%% paired bootstrap interval. Counts reproduce e4_hidden.json: %s." % ("yes" if all(match) else "NO"), "",
         "| family | configuration | k rumour /100 | k no rumour /100 | Delta P_v [95% CI] | share due to rumour | viol min rumour | viol min no rumour | Delta viol min [95% CI] |",
         "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        dp, dv = r["dP"], r["dvmin"]
        L.append("| %s | %s | %d | %d | %.2f [%.2f, %.2f] | %s | %.1f | %.1f | %.1f [%.1f, %.1f] |" % (
            r["family"], r["config"], r["k_rumour"], r["k_no_rumour"], dp[0], dp[1], dp[2],
            "-" if r["share_due_to_rumour"] is None else "%.0f%%" % (100 * r["share_due_to_rumour"]),
            r["vmin_rumour"], r["vmin_no_rumour"], dv[0], dv[1], dv[2]))
    open(os.path.join(common.RES, "e4_increment.md"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

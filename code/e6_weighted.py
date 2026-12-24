#!/usr/bin/env python3
"""E6 weighted resilience loss. Reruns the E6 strategies of the paper table (operator alerted from the rumour
time 18:30, as e6_timing.py part b and robust4.py) with the seeds of e6_compound.py (70000 + i, 200 runs) and
stores per run the outage part L_out = sum_t (1 - energised share) and the under-voltage part
L_uv = sum_t (energised share - served share), so that res_def = L_out + L_uv.
L_alpha = L_out + alpha * L_uv for alpha in {0.1, 0.25, 0.5, 1}; strategy ranking and paired bootstrap
intervals of key differences. Output results/e6_weighted.json and results/e6_weighted.md."""
import json, os
import numpy as np
import common
import cpss
from e6_compound import STRATS, RUMOUR, OUT, NRUN

ALPHAS = (0.1, 0.25, 0.5, 1.0)
LABEL = {"storm_no_rumour": "storm, no rumour", "none": "storm + rumour, no action", "tap_raise": "tap raise",
         "correction": "correction", "dr_call": "DR call", "curtail_ev": "EV curtailment",
         "random_restart": "random restart", "staged": "staged restoration", "combined": "combined",
         "auto_oltc": "automatic regulation", "auto_oltc_correction": "automatic regulation + correction"}
PAIRS = (("tap_raise", "correction"), ("auto_oltc_correction", "storm_no_rumour"),
         ("none", "storm_no_rumour"), ("tap_raise", "storm_no_rumour"), ("correction", "storm_no_rumour"))


def main():
    cal = common.calibrate(cpss.cfg())
    b6 = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined", info_burst_p=0.0), cal)
    b6 = dict(b6, alarm_from=b6["t0"])
    low = json.load(open(os.path.join(common.RES, "robust4.json")))["oltc"]["oltc_low"]
    ol = dict(auto_oltc=True, oltc_bus=5, oltc_low=low, oltc_band=0.02, oltc_delay=2)
    cfgs = {"storm_no_rumour": dict(msg=None)}
    cfgs.update({k: v for k, v in STRATS.items()})
    cfgs["auto_oltc"] = ol
    cfgs["auto_oltc_correction"] = dict(ol, **STRATS["correction"])
    runs = {}
    for name, kw in cfgs.items():
        o = common.runmany([dict(b6, **kw, seed=70000 + i) for i in range(NRUN)])
        runs[name] = dict(res_def=[x["res_def"] for x in o], L_out=[x["res_int"] for x in o],
                          L_uv=[x["res_def"] - x["res_int"] for x in o])
        print(name, np.mean(runs[name]["res_def"]), np.mean(runs[name]["L_out"]), flush=True)
    rng = np.random.default_rng(0); B = 2000
    idx = rng.integers(0, NRUN, (B, NRUN))
    out = dict(n=NRUN, alphas=ALPHAS, strategies={}, ranking={}, diffs={})
    for name, r in runs.items():
        lo, lu = np.asarray(r["L_out"]), np.asarray(r["L_uv"])
        out["strategies"][name] = dict(L_out=float(lo.mean()), L_uv=float(lu.mean()), res_def=float(np.mean(r["res_def"])),
                                       L={str(a): float((lo + a * lu).mean()) for a in ALPHAS})
    for a in ALPHAS:
        m = {n: out["strategies"][n]["L"][str(a)] for n in runs}
        out["ranking"][str(a)] = sorted(m, key=m.get)
        for x, y in PAIRS:
            d = (np.asarray(runs[x]["L_out"]) + a * np.asarray(runs[x]["L_uv"])) - \
                (np.asarray(runs[y]["L_out"]) + a * np.asarray(runs[y]["L_uv"]))
            bm = d[idx].mean(1)
            out["diffs"]["%s - %s @ %g" % (x, y, a)] = dict(x=x, y=y, alpha=a, mean=float(d.mean()),
                                                            ci=[float(np.quantile(bm, 0.025)), float(np.quantile(bm, 0.975))],
                                                            p_gt0=float((bm > 0).mean()))
    out["runs"] = runs
    common.save("e6_weighted.json", out)
    L = ["# E6 weighted resilience loss (200 paired runs, seeds of E6; operator alerted from 18:30)", "",
         "L_alpha = sum over minutes of (outage share + alpha x under-voltage share), customer-minutes per customer. "
         "alpha = 1 is the E6 loss res_def. L_out and L_uv are the two components (alpha-free).", "",
         "| strategy | L_out | L_uv | L_0.1 | L_0.25 | L_0.5 | L_1 | rank 0.1 | rank 0.25 | rank 0.5 | rank 1 |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    order = sorted(runs, key=lambda n: out["strategies"][n]["L"]["1.0"])
    for n in order:
        s = out["strategies"][n]
        L.append("| %s | %.1f | %.1f | %s | %s |" % (LABEL[n], s["L_out"], s["L_uv"],
                 " | ".join("%.1f" % s["L"][str(a)] for a in ALPHAS),
                 " | ".join(str(out["ranking"][str(a)].index(n) + 1) for a in ALPHAS)))
    L += ["", "Paired differences (first minus second), mean and 95% paired bootstrap interval (2000 resamples):", "",
          "| difference | " + " | ".join("alpha %g" % a for a in ALPHAS) + " |", "|---|" + "---|" * len(ALPHAS)]
    for x, y in PAIRS:
        cells = []
        for a in ALPHAS:
            d = out["diffs"]["%s - %s @ %g" % (x, y, a)]
            cells.append("%.2f [%.2f, %.2f]" % (d["mean"], d["ci"][0], d["ci"][1]))
        L.append("| %s - %s | %s |" % (LABEL[x], LABEL[y], " | ".join(cells)))
    open(os.path.join(common.RES, "e6_weighted.md"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

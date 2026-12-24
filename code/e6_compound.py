#!/usr/bin/env python3
"""E6: compound extreme event and adaptive restoration. A storm trips the lateral below bus 25
(0-indexed; buses 25-32) at 16:00; it is restored at 18:00 with cold-load pickup and synchronised EV
restart; a fake "second outage tonight" message is injected at 18:30. Protection trips sustained
overloads. Eight strategies, and a sequence of ten events with trust and compliance dynamics."""
import numpy as np
import common
import cpss

NRUN = 200
OUT = dict(bus=25, t_fail=cpss.hm(16), dur=120, clpu=True)
RUMOUR = dict(msg="outage", t0=cpss.hm(18, 30), seed_reach=0.4, pi_bar=0.4)
STRATS = {
    "none": dict(),
    "correction": dict(strategy=("correct",)),
    "dr_call": dict(strategy=("dr",)),
    "tap_raise": dict(strategy=("tap",)),
    "curtail_ev": dict(strategy=("curtail",)),
    "random_restart": dict(rand_restart=30),
    "staged": dict(outage=dict(OUT, staged=True, n_stage=3, stage_gap=30)),
    "combined": dict(strategy=("correct", "tap", "curtail"), rand_restart=30,
                     outage=dict(OUT, staged=True, n_stage=3, stage_gap=30)),
}


def stats(o):
    k = sum(x["viol"] for x in o); n = len(o)
    g = lambda key: [x[key] for x in o]
    rt = [x["t_restored"] for x in o if x["t_restored"] is not None]
    return dict(n=n, k=k, p=common.wilson(k, n), ens_mean=float(np.mean(g("ens"))),
                ens_q=[float(np.quantile(g("ens"), q)) for q in (0.05, 0.5, 0.95)],
                res_def=float(np.mean(g("res_def"))), res_def_ci=_ci(g("res_def")),
                viol_min=float(np.mean(g("viol_min"))), viol_busmin=float(np.mean(g("viol_busmin"))),
                trips=float(np.mean(g("n_trips"))), p_trip=common.wilson(sum(x["n_trips"] > 0 for x in o), n),
                vmin_med=float(np.median(g("vmin"))), t_restored_med=float(np.median(rt)) if rt else None,
                n_restored=len(rt))


def _ci(x, B=1000):
    x = np.asarray(x); rng = np.random.default_rng(0)
    m = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(B)]
    return [float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))]


def main():
    cal = common.calibrate(cpss.cfg())
    base = common.apply_cal(cpss.cfg(**RUMOUR, outage=OUT, trip=True, channel="combined",
                                     info_burst_p=0.0), cal)
    res = dict(strategies={}, no_rumour={}, sequence=[])
    for name, kw in STRATS.items():
        c = dict(base, **kw)
        out = common.runmany([dict(c, seed=70000 + i) for i in range(NRUN)])
        res["strategies"][name] = stats(out)
        o2 = common.runmany([dict(c, msg=None, seed=70000 + i) for i in range(NRUN)])
        res["no_rumour"][name] = stats(o2)
        print(name, res["strategies"][name]["k"], res["strategies"][name]["ens_mean"],
              res["no_rumour"][name]["k"], flush=True)
    # cold-load pickup sensitivity
    res["clpu"] = {}
    for k in (0.3, 0.6, 1.0):
        for name in ("none", "staged", "combined"):
            c = dict(base, clpu_k=k, **STRATS[name])
            res["clpu"]["%.1f_%s" % (k, name)] = stats(common.runmany([dict(c, seed=72000 + i) for i in range(NRUN)]))
    # sequence of ten rumour events (no outage): trust and DR fatigue on the slow time scale
    for policy in ("correction", "dr_call"):
        tau, kappa0, kinf, hh, delta, rec = 0.6, 0.6, 0.2, 3.0, 0.3, 0.05
        for n_ev in range(10):
            kappa = kinf + (kappa0 - kinf) * np.exp(-n_ev / hh)
            c = dict(base, outage=None, tau_mean=float(tau), kappa=float(kappa), **STRATS[policy])
            out = common.runmany([dict(c, seed=71000 + 1000 * n_ev + i) for i in range(NRUN)])
            st = stats(out)
            bel = float(np.mean([x["believers"] for x in out]))
            res["sequence"].append(dict(policy=policy, event=n_ev + 1, tau=float(tau), kappa=float(kappa),
                                        believers=bel, **st))
            print(policy, n_ev + 1, round(tau, 3), round(kappa, 3), st["k"], flush=True)
            tau = min(0.95, tau * (1 - delta * bel) + rec * (0.6 - tau))   # fooled customers lose trust
    common.save("e6_compound.json", res)


if __name__ == "__main__":
    main()

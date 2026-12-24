#!/usr/bin/env python3
"""Figures for the paper from results/*.json (grey-scale friendly, one figure per function)."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "figure.dpi": 150, "savefig.bbox": "tight",
                     "font.family": "serif"})
C = ["#1b1b1b", "#d95f02", "#1f78b4", "#33a02c", "#6a3d9a", "#e7298a", "#a6761d", "#666666"]


def load(name):
    p = os.path.join(RES, name)
    return json.load(open(p)) if os.path.exists(p) else None


def clock(t):
    return (12 + t / 60.0) % 24


def fig_e1():
    d = load("e1_main.json")
    if d is None:
        return
    dd = d["2700"]
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.0), sharey=True)
    for ax, key, ttl in zip(axs, ["zero", "LN15", "LN30", "LN60"],
                            ["(A) zero delay", "(B) median 15 min", "(C) median 30 min", "(D) median 60 min"]):
        rows = dd[key]
        r = np.array([x["r"] for x in rows])
        med = np.array([x["tv_med"] if x["tv_med"] is not None else np.nan for x in rows])
        q1 = np.array([x["tv_q"][1] if x["tv_q"] else np.nan for x in rows])
        q3 = np.array([x["tv_q"][2] if x["tv_q"] else np.nan for x in rows])
        mf = d.get("mf_ac", {}).get(key)
        ax.fill_between(r, q1, q3, color="0.85", label="simulation IQR")
        ax.plot(r, med, "o-", color=C[0], ms=3, label="simulation median")
        if mf:
            ax.plot(r, [np.nan if v is None else v for v in mf["pred"]], "s--", color=C[2], ms=3, label="mean field")
            ax.plot(r, [np.nan if v is None else v for v in mf["lower"]], "v:", color=C[1], ms=3, label="lower bound")
            ax.plot(r, [np.nan if v is None else v for v in mf["upper"]], "^:", color=C[3], ms=3, label="upper bound")
        for x in rows:
            ax.annotate("%d" % x["k"], (x["r"], 78), fontsize=6, ha="center", color="0.35")
        ax.set_ylim(0, 84)
        ax.set_title(ttl); ax.set_xlabel("broadcast reach $r$")
    axs[0].set_ylabel("time to violation (min)")
    h, l = axs[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.legend(h, l, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(os.path.join(FIG, "e1_tv.pdf"))


def fig_e2_maps():
    d = load("e2_grid.json")
    if d is None:
        return
    fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.3), sharey=True)
    for ax, key, ttl in zip(axs, ["rpi_outage", "rpi_discount"], ["(A) false outage warning", "(B) false discount"]):
        rows = d[key]
        R = sorted({x["r"] for x in rows}); P = sorted({x["pi"] for x in rows})
        M = np.zeros((len(P), len(R)))
        for x in rows:
            M[P.index(x["pi"]), R.index(x["r"])] = x["p"][0]
        im = ax.imshow(M, origin="lower", cmap="Greys", vmin=0, vmax=1, aspect="auto")
        for i in range(len(P)):
            for j in range(len(R)):
                ax.text(j, i, "%.2f" % M[i, j], ha="center", va="center", fontsize=6,
                        color="white" if M[i, j] > 0.5 else "black")
        ax.set_xticks(range(len(R))); ax.set_xticklabels(R); ax.set_yticks(range(len(P))); ax.set_yticklabels(P)
        ax.set_xlabel("broadcast reach $r$"); ax.set_title(ttl)
    axs[0].set_ylabel(r"belief $\bar\pi$")
    fig.colorbar(im, ax=axs, shrink=0.8, label="P(violation)")
    fig.savefig(os.path.join(FIG, "e2_maps.pdf"))


def fig_e2_factors():
    d = load("e2_grid.json"); s = load("e2_sobol.json")
    if d is None:
        return
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.0))
    ax = axs[0]
    D = sorted({x["d"] for x in d["delay"]})
    for k, dm in enumerate(D):
        rows = [x for x in d["delay"] if x["d"] == dm]
        ax.plot([x["r"] for x in rows], [x["p"][0] for x in rows], "o-", ms=2.5, color=C[k], label="%g" % dm)
    ax.set_xlabel("broadcast reach $r$"); ax.set_ylabel("P(violation)"); ax.set_title("(A) median delay (min)")
    ax.legend(frameon=False, fontsize=6)
    ax = axs[1]
    rows = d["t0"]
    t0 = [clock(x["t0"]) for x in rows]
    p = np.array([x["p"] for x in rows])
    ax.errorbar(t0, p[:, 0], yerr=[np.maximum(0, p[:, 0] - p[:, 1]), np.maximum(0, p[:, 2] - p[:, 0])], fmt="o-", ms=3, color=C[0], capsize=2)
    ax.set_xlabel("injection time (h)"); ax.set_ylabel("P(violation)"); ax.set_title("(B) timing ($r$ = 0.4)")
    ax = axs[2]
    # 45 % EVs: the feeder cannot be planned to 0.955 pu (calibration not bracketed, timer peak alone
    # violates on 55 of 60 normal days), so the curve is not comparable and is left out (text, Section E2)
    for k, ev in enumerate(sorted({x["ev"] for x in d["ev"] if x["ev"] < 0.4})):
        rows = [x for x in d["ev"] if x["ev"] == ev]
        ax.plot([x["r"] for x in rows], [x["p"][0] for x in rows], "o-", ms=2.5, color=C[k], label="%d%%" % (100 * ev))
    ax.set_xlabel("broadcast reach $r$"); ax.set_ylabel("P(violation)"); ax.set_title("(C) EV share"); ax.legend(frameon=False, fontsize=6)
    ax = axs[3]
    if s:
        m = s["viol"]                       # violation indicator, as in the text
        y = np.arange(len(m["par"]))
        st, s1 = np.array(m["ST"]), np.array(m["S1"]); stc, s1c = np.array(m["ST_ci"]).T, np.array(m["S1_ci"]).T
        ax.barh(y + 0.2, st, 0.4, color="0.3", label="total", xerr=[st - stc[:, 0], stc[:, 1] - st], capsize=1.5,
                error_kw=dict(lw=0.6))
        s1p = np.maximum(s1, 0)
        ax.barh(y - 0.2, s1p, 0.4, color="0.7", label="first order",
                xerr=[s1p - np.maximum(s1c[:, 0], 0), s1c[:, 1] - s1p], capsize=1.5, error_kw=dict(lw=0.6))
        lab = {"seed_reach": "reach", "pi_bar": "belief", "d_med": "delay", "beta": "spread",
               "t0": "injection time", "app_scale": "appliance power", "batt_share": "battery share"}
        ax.set_yticks(y); ax.set_yticklabels([lab.get(p, p) for p in m["par"]])
        ax.set_xlim(0, 1.0); ax.set_xlabel("Sobol index")
        ax.set_title("(D) Sobol indices"); ax.legend(frameon=False, fontsize=6, loc="center right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e2_factors.pdf"))


def fig_e3():
    d = load("e3_race.json")
    if d is None:
        return
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.1), sharey=True)
    for ax, rc in zip(axs, (0.2, 0.4, 0.8)):
        for k, eps in enumerate((0.3, 0.6, 0.9)):
            rows = [x for x in d["grid"] if x["r_c"] == rc and x["eps"] == eps]
            L = [x["L"] for x in rows]
            ax.plot(L, [x["viol_min"] for x in rows], "o-", ms=2.5, color=C[k], label=r"$\varepsilon$ = %.1f" % eps)
            for l, x in zip(L, rows):              # violating runs out of 100 where a correction prevents some
                if x["k"] < 100:
                    ax.annotate("%d" % x["k"], (l, x["viol_min"]), textcoords="offset points", xytext=(3, -8 if k % 2 == 0 else 3),
                                fontsize=6, color=C[k])
        ax.axhline(d["none"]["viol_min"], color="0.5", ls="--", lw=0.8)
        ax.set_xlim(-4, 100)
        ax.set_title("(%s) correction reach %.1f" % ("ABC"[[0.2, 0.4, 0.8].index(rc)], rc)); ax.set_xlabel("alarm latency $L$ (min)")
    axs[0].set_ylabel("mean minutes below 0.95 pu"); axs[0].legend(frameon=False, fontsize=6)
    fig.savefig(os.path.join(FIG, "e3_race.pdf"))


def fig_e6():
    d = load("e6_compound.json"); tm = load("e6_timing.json"); ex = load("e6_t0_extra.json")
    r4 = load("robust4.json"); r5 = load("robust5.json")
    if d is None:
        return
    if tm:      # 2026-11-15: operator alerted from the rumour time (strategies without an operator are unchanged)
        for n, x in tm["b"].items():
            d["strategies"][n] = x
    if ex:
        d["sequence"] = ex["sequence"]
    if r4:      # automatic tap changer (sensitivity, robust4.json)
        d["strategies"]["auto_oltc"] = r4["oltc"]["auto_oltc"]
        d["strategies"]["auto_oltc_correction"] = r4["oltc"]["auto_oltc_correction"]
    LAB = {"none": "no action", "correction": "correction", "dr_call": "DR call", "tap_raise": "tap raise",
           "curtail_ev": "EV curtailment", "random_restart": "random restart", "staged": "staged restoration",
           "combined": "combined", "auto_oltc": "automatic tap changer",
           "auto_oltc_correction": "automatic tap changer + correction"}
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4))
    ax = axs[0]
    names = list(d["strategies"].keys())
    ens = [d["strategies"][n]["res_def"] for n in names]
    ci = np.array([d["strategies"][n]["res_def_ci"] for n in names])
    y = np.arange(len(names))
    ax.barh(y, ens, color="0.6", xerr=[np.array(ens) - ci[:, 0], ci[:, 1] - np.array(ens)], capsize=2)
    ax.set_yticks(y); ax.set_yticklabels([LAB.get(n, n) for n in names])
    ax.set_xlabel("resilience loss (customer-minutes per customer)"); ax.invert_yaxis(); ax.set_title("(A) strategies")
    ax = axs[1]
    for k, pol in enumerate(("correction", "dr_call")):
        rows = [x for x in d["sequence"] if x["policy"] == pol]
        p = np.array([x["p"] for x in rows]); ev = np.array([x["event"] for x in rows])
        ax.errorbar(ev, p[:, 0], yerr=[p[:, 0] - p[:, 1], p[:, 2] - p[:, 0]], fmt="o-", ms=3, capsize=2, color=C[k],
                    label={"correction": "correction", "dr_call": "DR call"}[pol])
        if r5 and r5.get("seq_fixed_centre"):
            rows = [x for x in r5["seq_fixed_centre"] if x["policy"] == pol]
            p = np.array([x["p"] for x in rows])
            ax.errorbar(ev + 0.15, p[:, 0], yerr=[p[:, 0] - p[:, 1], p[:, 2] - p[:, 0]], fmt="s--", ms=2.5, capsize=2,
                        color=C[k], alpha=0.6, label={"correction": "correction", "dr_call": "DR call"}[pol] + ", fixed center")
    ax.set_ylim(0, 1.05); ax.set_title("(B) repeated events")
    ax.set_xlabel("event number"); ax.set_ylabel("P(violation), 95% interval"); ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "e6_strategies.pdf"))


if __name__ == "__main__":
    for f in sys.argv[1:] or ["e1", "e2_maps", "e2_factors", "e3", "e6"]:
        globals()["fig_" + f]()

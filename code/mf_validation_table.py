#!/usr/bin/env python3
"""Summary of the E1 mean-field validation from stored results only (no simulation or mean-field reruns).
Sources: e1_main.json (warning 19:00, belief 0.25, N 2700, four delay models; AC-corrected prediction in mf_ac,
uncorrected LinDistFlow prediction and bounds in each row's mf), e1_900_5400.json (19:00, LN30, N 900 and 5400;
LinDistFlow only), robust3.json e1_offpeak (16:00, 17:00, 21:00, belief 0.4, LN30, N 2700; LinDistFlow only).
Per block: configurations, MF crossings, mean/max |MF - simulated median| (min), missed (no MF crossing but
k > 50 of 100), false alarms (MF crossing but k < 50), and the simulated median against the bounds.
Writes results/mf_validation_table.json and results/mf_validation_table.md."""
import json, os
import numpy as np
import common

R = lambda f: json.load(open(os.path.join(common.RES, f)))
e1 = R("e1_main.json"); e1n = R("e1_900_5400.json"); r3 = R("robust3.json")
DEL = ("zero", "LN15", "LN30", "LN60")


def rows_e1(N, dn, src, ac):
    out = []
    for j, x in enumerate(src[dn]):
        if ac == "ac":
            m = e1["mf_ac"][dn]; pred, lo, up = m["pred"][j], m["lower"][j], m["upper"][j]
        elif ac == "lin3":
            pred, lo, up = e1["mf_ac"][dn]["pred_lin"][j], None, None
        else:
            pred, lo, up = x["mf"]["pred"], x["mf"]["lower"], x["mf"]["upper"]
        out.append(dict(N=N, delay=dn, r=x["r"], k=x["k"], tv_med=x["tv_med"], pred=pred, lower=lo, upper=up))
    return out


def summarize(rows):
    cr = [x for x in rows if x["pred"] is not None]
    err = [x["pred"] - x["tv_med"] for x in cr if x["tv_med"] is not None]
    lo = [x for x in rows if x["lower"] is not None and x["tv_med"] is not None]
    both = [x for x in rows if x["lower"] is not None and x["upper"] is not None and x["tv_med"] is not None]
    return dict(n=len(rows), n_cross=len(cr), n_cross_with_median=len(err),
                mean_abs=float(np.mean(np.abs(err))) if err else None, max_abs=float(np.max(np.abs(err))) if err else None,
                n_early=sum(e < 0 for e in err), n_same=sum(e == 0 for e in err), n_late=sum(e > 0 for e in err),
                missed=sum(1 for x in rows if x["pred"] is None and x["k"] > 50),
                false_alarm=sum(1 for x in rows if x["pred"] is not None and x["k"] < 50),
                n_lower=len(lo), lower_ok=sum(x["tv_med"] >= x["lower"] for x in lo),
                n_both=len(both), inside=sum(x["lower"] <= x["tv_med"] <= x["upper"] for x in both),
                cross_k_min=min((x["k"] for x in cr), default=None),
                nocross_k_max=max((x["k"] for x in rows if x["pred"] is None), default=None))


blocks = []
def add(name, pred_kind, rows):
    blocks.append(dict(block=name, prediction=pred_kind, summary=summarize(rows), rows=rows))

KIND = {"ac": "AC-corrected (3-sample kernel, e1_post)", "lin3": "LinDistFlow (3-sample kernel, e1_post; bounds not stored)",
        "lin1": "LinDistFlow (1-sample kernel, e1_validation)"}
for ac in ("ac", "lin3", "lin1"):
    kind = KIND[ac]
    allr = []
    for dn in DEL:
        rr = rows_e1(2700, dn, e1["2700"], ac); allr += rr
        add(f"19:00, belief 0.25, N 2700, delay {dn}", kind, rr)
    add("19:00, belief 0.25, N 2700, all four delays", kind, allr)
for N in ("900", "5400"):
    add(f"19:00, belief 0.25, N {N}, delay LN30", KIND["lin1"], rows_e1(int(N), "LN30", e1n[N], "lin1"))
for h, rr in r3["e1_offpeak"].items():
    add(f"{h}:00, belief 0.4, N 2700, delay LN30", KIND["lin1"] + " [robust3]",
        [dict(N=2700, delay="LN30", r=x["r"], k=x["k"], tv_med=x["tv_med"], pred=x["mf"]["pred"],
              lower=x["mf"]["lower"], upper=x["mf"]["upper"]) for x in rr])

# the per-row LinDistFlow prediction (1-sample kernel) differs from mf_ac pred_lin (3-sample kernel) in a few cells
chk = all(e1["mf_ac"][dn]["pred_lin"][j] == x["mf"]["pred"] for dn in DEL for j, x in enumerate(e1["2700"][dn]))
ratio = dict(t_min_after_noon=e1["kappa_acc"]["t"], ac_over_lin=e1["ratio_ac_lin"])
json.dump(dict(blocks=blocks, pred_lin_rows_equal_mf_ac_pred_lin=chk, ratio_ac_lin=ratio),
          open(os.path.join(common.RES, "mf_validation_table.json"), "w"), indent=1)

f = lambda v: "-" if v is None else (f"{v:.1f}" if isinstance(v, float) else str(v))
L = ["E1 mean-field validation, from stored results. Times in min after the warning. 100 runs per configuration (reach r in 0.1, 0.2, 0.3, 0.4, 0.6, 0.8).",
     "Error = MF time - simulated median over violating runs (early/same/late counts the sign). Missed = MF predicts no crossing but k > 50 of 100 violate; false alarm = MF crossing but k < 50.",
     "Lower bound respected = simulated median >= instant-response lower bound, over configurations where the lower bound is finite; inside = lower <= median <= upper, over configurations where both bounds are finite.",
     "Only the 19:00, N 2700 runs have an AC-corrected prediction stored (e1_post.py, response kernel averaged over 3 sampled populations). The N 900/5400 and 16:00/17:00/21:00 predictions are uncorrected LinDistFlow with a kernel from 1 sampled population (mf_predict in e1_validation.py, reused by robust3.py). The 3-sample LinDistFlow prediction (pred_lin) is stored without bounds.", "",
     "| Block | Prediction | configs | MF crossing | mean abs err | max abs err | early/same/late | missed (k>50) | false alarm (k<50) | min k with crossing | max k without crossing | lower bound respected | inside both bounds |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for b in blocks:
    s = b["summary"]
    L.append(f"| {b['block']} | {b['prediction']} | {s['n']} | {s['n_cross']} | {f(s['mean_abs'])} | {f(s['max_abs'])} | "
             f"{s['n_early']}/{s['n_same']}/{s['n_late']} | {s['missed']} | {s['false_alarm']} | {f(s['cross_k_min'])} | {f(s['nocross_k_max'])} | "
             f"{s['lower_ok']}/{s['n_lower']} | {s['inside']}/{s['n_both']} |")
L += ["", "AC/LinDistFlow critical-fraction ratio used for the AC correction (piecewise-linear in time between the 12 evening minutes, held constant outside 17:00-22:30):", "",
      "| clock | " + " | ".join(f"{12 + t // 60}:{t % 60:02d}" for t in ratio["t_min_after_noon"]) + " |",
      "|---" * (len(ratio["t_min_after_noon"]) + 1) + "|",
      "| AC/Lin | " + " | ".join(f"{v:.3f}" for v in ratio["ac_over_lin"]) + " |", "",
      f"1-sample and 3-sample LinDistFlow predictions identical in every cell: {chk}."]
open(os.path.join(common.RES, "mf_validation_table.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

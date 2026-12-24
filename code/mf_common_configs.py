#!/usr/bin/env python3
"""E1: AC-corrected vs LinDistFlow mean-field timing error on the configurations where both predict a crossing.
Reads results/e1_main.json; writes results/mf_common_configs.md."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
d = json.load(open(os.path.join(RES, "e1_main.json")))
rows = []
for dn in ("zero", "LN15", "LN30", "LN60"):
    m = d["mf_ac"][dn]
    for j, x in enumerate(d["2700"][dn]):
        a, l = m["pred"][j], m["pred_lin"][j]
        if a is not None and l is not None:
            rows.append((dn, x["r"], x["k"], x["tv_med"], a, l))
ea = [abs(a - s) for *_, s, a, l in rows]; el = [abs(l - s) for *_, s, a, l in rows]
L = ["| delay | r | k/100 | sim median | AC pred | Lin pred |", "|---|---|---|---|---|---|"]
L += ["| %s | %s | %d | %.1f | %d | %d |" % r for r in rows]
L += ["", "Common configurations: %d. AC mean abs error %.1f min (max %d); LinDistFlow mean abs error %.1f min (max %d)."
      % (len(rows), sum(ea) / len(ea), max(ea), sum(el) / len(el), max(el))]
open(os.path.join(RES, "mf_common_configs.md"), "w").write("\n".join(L) + "\n"); print("\n".join(L[-1:]))

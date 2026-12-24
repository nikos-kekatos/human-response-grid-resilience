#!/usr/bin/env python3
"""Write pgfplots/TikZ sources of the result figures (E1, E2, E3, E6) from the stored results (no simulation).
The style 'fr' is defined in the preamble of main.tex."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
FIG = os.path.join(HERE, "..", "figures")
COL = ["black", "frorange", "frblue", "frgreen", "frpurple"]
MK = ["*", "square*", "triangle*", "diamond*", "pentagon*"]


def load(n):
    p = os.path.join(RES, n)
    return json.load(open(p)) if os.path.exists(p) else None


def co(xs, ys):
    return " ".join("(%g,%s)" % (x, "nan" if y is None else "%g" % y) for x, y in zip(xs, ys))


def write(name, lines):
    open(os.path.join(FIG, name), "w").write("\n".join(lines) + "\n")


def e1():
    d = load("e1_main.json"); dd = d["2700"]
    keys = ["zero", "LN15", "LN30", "LN60"]
    ttl = ["(A) zero delay", "(B) median delay 15 min", "(C) median delay 30 min", "(D) median delay 60 min"]
    o = [r"""\begin{tikzpicture}
\begin{groupplot}[fr, group style={group size=4 by 1, horizontal sep=0.3cm, y descriptions at=edge left},
  width=4.6cm, height=4.0cm, xmin=0.04, xmax=0.86, ymin=0, ymax=92, xtick={0.2,0.4,0.6,0.8}, ytick={0,20,40,60,80},
  xlabel={message reach $r$}, unbounded coords=jump,
  legend columns=5, legend style={/tikz/every even column/.append style={column sep=10pt}}]"""]
    for i, (k, t) in enumerate(zip(keys, ttl)):
        rows = dd[k]; r = [x["r"] for x in rows]
        q1 = [x["tv_q"][1] if x["tv_q"] else None for x in rows]
        q3 = [x["tv_q"][2] if x["tv_q"] else None for x in rows]
        mf = d["mf_ac"][k]
        o.append(r"\nextgroupplot[title={%s}%s]" % (t, ", ylabel={time to violation (min)}, legend style={at={(2.13,-0.42)}, anchor=north}" if i == 0 else ""))
        pts = [(a, b, c) for a, b, c in zip(r, q1, q3) if b is not None]
        poly = " ".join("(%g,%g)" % (a, b) for a, b, _ in pts) + " " + " ".join("(%g,%g)" % (a, c) for a, _, c in reversed(pts))
        o.append(r"\addplot[draw=none, fill=black!14, area legend] coordinates {%s} -- cycle;" % poly)
        o.append(r"\addplot[black, mark=*] coordinates {%s};" % co(r, [x["tv_med"] for x in rows]))
        o.append(r"\addplot[frblue, dashed, mark=square*, mark options={solid}] coordinates {%s};" % co(r, mf["pred"]))
        o.append(r"\addplot[frorange, densely dotted, mark=triangle*, mark options={solid, rotate=180}] coordinates {%s};" % co(r, mf["lower"]))
        o.append(r"\addplot[frgreen, densely dotted, mark=triangle*, mark options={solid}] coordinates {%s};" % co(r, mf["upper"]))
        if i == 0:
            o.append(r"\legend{simulation interquartile range, simulation median, mean-field prediction, lower bound, upper bound}")
        for j, x in enumerate(rows):
            o.append(r"\node[frsmall, text=black!60] at (axis cs:%g,%d) {%d};" % (x["r"], 86 if j % 2 == 0 else 80, x["k"]))
    o.append(r"""\end{groupplot}
\end{tikzpicture}""")
    write("e1_tv.tex", o)


def e2_maps():
    d = load("e2_grid.json"); cw, ch = 1.0, 0.62
    o = [r"\begin{tikzpicture}[frtick]"]
    for p, (key, t) in enumerate([("rpi_outage", "(A) false outage warning"), ("rpi_discount", "(B) false discount")]):
        rows = d[key]; R = sorted({x["r"] for x in rows}); P = sorted({x["pi"] for x in rows})
        x0 = p * (len(R) * cw + 0.9); W, H = len(R) * cw, len(P) * ch
        for x in rows:
            j, i = R.index(x["r"]), P.index(x["pi"]); v = x["p"][0]
            o.append(r"\fill[black!%d] (%.3f,%.3f) rectangle ++(%g,%g);" % (round(v * 100), x0 + j * cw, i * ch, cw, ch))
            o.append(r"\node[text=%s] at (%.3f,%.3f) {%.2f};" % ("white" if v > 0.5 else "black", x0 + j * cw + cw / 2, i * ch + ch / 2, v))
        o.append(r"\draw[black!70] (%.3f,0) rectangle ++(%g,%g);" % (x0, W, H))
        for j, r in enumerate(R):
            o.append(r"\draw[black!70] (%.3f,0) -- ++(0,-0.07) node[below, inner sep=2pt] {%g};" % (x0 + j * cw + cw / 2, r))
        o.append(r"\node[frlabel] at (%.3f,-0.72) {message reach $r$};" % (x0 + W / 2))
        o.append(r"\node[frlabel] at (%.3f,%.3f) {%s};" % (x0 + W / 2, H + 0.28, t))
        if p == 0:
            for i, b in enumerate(P):
                o.append(r"\draw[black!70] (%.3f,%.3f) -- ++(-0.07,0) node[left, inner sep=2pt] {%g};" % (x0, i * ch + ch / 2, b))
            o.append(r"\node[frlabel, rotate=90] at (%.3f,%.3f) {belief $p_{b,0}$};" % (x0 - 0.9, H / 2))
    xc = 2 * W + 0.9 + 0.45
    o.append(r"\shade[bottom color=white, top color=black] (%.3f,0) rectangle ++(0.25,%g);" % (xc, H))
    o.append(r"\draw[black!70] (%.3f,0) rectangle ++(0.25,%g);" % (xc, H))
    for v in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
        o.append(r"\draw[black!70] (%.3f,%.3f) -- ++(0.07,0) node[right, inner sep=2pt] {%.1f};" % (xc + 0.25, v * H, v))
    o.append(r"\node[frlabel, rotate=90] at (%.3f,%.3f) {violation probability};" % (xc + 1.0, H / 2))
    o.append(r"\end{tikzpicture}")
    write("e2_maps.tex", o)


def e2_factors():
    d = load("e2_grid.json")
    o = [r"""\begin{tikzpicture}
\begin{groupplot}[fr, group style={group size=3 by 1, horizontal sep=0.35cm, y descriptions at=edge left}, width=6.0cm, height=4.0cm,
  ymin=-0.03, ymax=1.03, ytick={0,0.2,0.4,0.6,0.8,1}, yticklabel style={/pgf/number format/fixed},
  legend columns=-1, legend style={at={(0.5,-0.42)}, anchor=north, /tikz/every even column/.append style={column sep=5pt}}]"""]
    o.append(r"\nextgroupplot[title={(A) median response delay}, xlabel={message reach $r$}, ylabel={violation probability}]")
    D = sorted({x["d"] for x in d["delay"]})
    for k, dm in enumerate(D):
        rows = [x for x in d["delay"] if x["d"] == dm]
        o.append(r"\addplot[%s, mark=%s] coordinates {%s};" % (COL[k % 5], MK[k % 5], co([x["r"] for x in rows], [x["p"][0] for x in rows])))
    o.append(r"\legend{%s}" % ", ".join("%g min" % dm for dm in D))
    rows = d["t0"]
    o.append(r"\nextgroupplot[title={(B) injection time, $r = 0.4$}, xlabel={injection time (h)}]")
    o.append(r"\addplot[black, mark=*, error bars/.cd, y dir=both, y explicit, error mark options={rotate=90, mark size=1.5pt}] coordinates {%s};" %
             " ".join("(%g,%g) +- (0,0)" % ((12 + x["t0"] / 60.0) % 24, x["p"][0]) for x in rows))
    # asymmetric Wilson intervals
    o[-1] = r"\addplot[black, mark=*, error bars/.cd, y dir=both, y explicit] coordinates {%s};" % " ".join(
        "(%g,%g) += (0,%g) -= (0,%g)" % ((12 + x["t0"] / 60.0) % 24, x["p"][0], max(0, x["p"][2] - x["p"][0]), max(0, x["p"][0] - x["p"][1])) for x in rows)
    o.append(r"\nextgroupplot[title={(C) EV share}, xlabel={message reach $r$}]")
    evs = sorted({x["ev"] for x in d["ev"] if x["ev"] < 0.4})
    for k, ev in enumerate(evs):
        rows = [x for x in d["ev"] if x["ev"] == ev]
        o.append(r"\addplot[%s, mark=%s] coordinates {%s};" % (COL[k % 5], MK[k % 5], co([x["r"] for x in rows], [x["p"][0] for x in rows])))
    o.append(r"\legend{%s}" % ", ".join("%d\\%%" % round(100 * ev) for ev in evs))
    o.append(r"\end{groupplot}" "\n" r"\end{tikzpicture}")
    write("e2_factors.tex", o)


def e3():
    d = load("e3_race.json")
    o = [r"""\begin{tikzpicture}
\begin{groupplot}[fr, group style={group size=3 by 1, horizontal sep=0.3cm, y descriptions at=edge left},
  width=6.0cm, height=4.2cm, xmin=-4, xmax=100, xtick={0,20,40,60,80}, xlabel={alarm latency $L$ (min)},
  ymin=0, ymax=100, clip=false, legend columns=4, legend style={/tikz/every even column/.append style={column sep=10pt}}]"""]
    for p, rc in enumerate((0.2, 0.4, 0.8)):
        o.append(r"\nextgroupplot[title={(%s) correction reach %.1f}%s]" % ("ABC"[p], rc, ", ylabel={mean minutes below 0.95 pu}, legend style={at={(1.55,-0.42)}, anchor=north}" if p == 0 else ""))
        for k, eps in enumerate((0.3, 0.6, 0.9)):
            rows = [x for x in d["grid"] if x["r_c"] == rc and x["eps"] == eps]
            c = COL[k + 1]
            o.append(r"\addplot[%s, mark=%s] coordinates {%s};" % (c, MK[k + 1], co([x["L"] for x in rows], [x["viol_min"] for x in rows])))
            for x in rows:
                if x["k"] < 100:
                    o.append(r"\node[frsmall, text=%s, anchor=%s] at (axis cs:%g,%g) {%d};" % (c, "north west" if k == 2 else "south", x["L"], x["viol_min"] + (0 if k == 2 else 2), x["k"]))
        o.append(r"\addplot[black!55, dashed, domain=-4:100, samples=2] {%g};" % d["none"]["viol_min"])
        if p == 0:
            o.append(r"\legend{$p_{c,0}$ = 0.3, $p_{c,0}$ = 0.6, $p_{c,0}$ = 0.9, no correction}")
    o.append(r"""\end{groupplot}
\end{tikzpicture}""")
    write("e3_race.tex", o)


def e6():
    d = load("e6_compound.json"); tm = load("e6_timing.json"); ex = load("e6_t0_extra.json"); r4 = load("robust4.json")
    if tm:      # operator alerted from the time of the false message (strategies without an operator are unchanged)
        for n, x in tm["b"].items():
            d["strategies"][n] = x
    if r4:
        d["strategies"]["auto_oltc"] = r4["oltc"]["auto_oltc"]
        d["strategies"]["auto_oltc_correction"] = r4["oltc"]["auto_oltc_correction"]
    LAB = {"none": "no action", "correction": "correction", "dr_call": "DR call", "tap_raise": "tap raise",
           "curtail_ev": "EV curtailment", "random_restart": "random restart", "staged": "staged restoration",
           "combined": "combined", "auto_oltc": "automatic tap changer",
           "auto_oltc_correction": "automatic tap changer and correction"}
    names = list(d["strategies"].keys())
    o = [r"""\begin{tikzpicture}
\begin{axis}[fr, xbar, width=10cm, height=6.4cm, bar width=7pt, y dir=reverse, xmin=0,
  xlabel={resilience loss (customer-minutes per customer)}, ytick=data, yticklabels={%s},
  ytick style={draw=none}, enlarge y limits=0.06, xmajorgrids, grid style={black!12}]""" % ", ".join(LAB.get(n, n) for n in names)]
    pts = []
    for i, n in enumerate(names):
        s = d["strategies"][n]; v = s["res_def"]; lo, hi = s["res_def_ci"]
        pts.append("(%g,%d) += (%g,0) -= (%g,0)" % (v, i, hi - v, v - lo))
    o.append(r"\addplot[fill=black!40, draw=black!70, error bars/.cd, x dir=both, x explicit] coordinates {%s};" % " ".join(pts))
    o.append(r"\end{axis}" "\n" r"\end{tikzpicture}")
    write("e6_strategies.tex", o)


if __name__ == "__main__":
    e1(); e2_maps(); e2_factors(); e3(); e6()

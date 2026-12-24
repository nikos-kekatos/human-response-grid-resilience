#!/usr/bin/env python3
"""Calibration (planning scale s, thermal ratings, detection bands), parallel Monte Carlo runner,
per-run summaries and statistics (Wilson / Clopper-Pearson intervals, Okamoto run count)."""
import hashlib
import json
import math
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import multiprocessing as mp

import numpy as np

import cpss
import grid

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RES, exist_ok=True)
V_PLAN = float(os.environ.get("CPSS_VPLAN", "0.955"))   # planning target of the median daily minimum voltage
JOBS = int(os.environ.get("CPSS_JOBS", "4"))   # worker cap (one heavy job at a time, max 4 workers)
CAL_SEEDS = list(range(1000, 1012))      # calibration (training) seeds, never used in tests
NORMAL_SEEDS = list(range(2000, 2060))   # 60 normal days for detection bands
_CASE = None


def case():
    global _CASE
    if _CASE is None:
        _CASE = grid.load_case()
    return _CASE


# ---------------------------------------------------------------- statistics
def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def clopper(k, n, a=0.05):
    from scipy.stats import beta
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return k / n, float(lo), float(hi)


def okamoto(eps, delta):
    return math.ceil(math.log(2 / delta) / (2 * eps * eps))


# ---------------------------------------------------------------- calibration
PLAN_KEYS = ("N", "ev_share", "timer_share", "timer_rand", "p_ev", "pv_share", "pv_kw", "batt_share",
             "batt_kw", "vv")


def _rollmax(x, h):
    """running maximum over +-h minutes along axis 0 (smooths the per-minute band)"""
    x = np.asarray(x)
    out = np.copy(x)
    for k in range(1, h + 1):
        out = np.maximum(out, np.roll(x, k, axis=0)); out = np.maximum(out, np.roll(x, -k, axis=0))
    return out


THEFT_KEYS = ("theft_share", "theft_frac", "theft_where")


def _plan_keys(c):
    """planning keys; theft enters only when the feeder is planned on true (feeder-head) load (2026-11-15)"""
    return PLAN_KEYS + (THEFT_KEYS if c.get("theft_share", 0) > 0 and c.get("plan_on_true", False) else ())


def _key(c, keys=None):
    keys = keys or _plan_keys(c)
    d = {k: c[k] for k in keys}
    if V_PLAN != 0.955:                     # other planning targets get their own calibration files
        d["V_PLAN"] = V_PLAN
    return hashlib.md5(json.dumps(d, sort_keys=True).encode()).hexdigest()[:10]


def _minv(args):
    c = args
    r = cpss.run(case(), c)
    return float(np.nanmin(r["Vmin"])), r


def calibrate(c, pool=None):
    """planning scale s: the median over CAL_SEEDS of the no-event daily minimum voltage equals V_PLAN.
    Also thermal ratings (1.3 x median daily peak branch current) and detection bands from NORMAL_SEEDS."""
    key = _key(c)
    f = os.path.join(RES, "calib_%s.json" % key)
    if os.path.exists(f):
        d = json.load(open(f))
        return dict(s=d["s"], rating=np.array(d["rating"]), band=dict(head=np.array(d["head"]),
                    ami=np.array(d["ami"]), v=V_PLAN), info_thr=d["info_thr"])
    own = pool is None
    pool = pool or mp.Pool(JOBS)
    base = {k: c[k] for k in _plan_keys(c)}

    def med(s):
        cs = [cpss.cfg(**base, s=s, seed=sd, keep=False) for sd in CAL_SEEDS]
        return float(np.median([m for m, _ in pool.map(_minv, cs)]))
    lo, hi = 0.5, 1.5
    flo, fhi = med(lo) - V_PLAN, med(hi) - V_PLAN
    # widen the bracket until it contains the target (the original [0.5, 1.5] stays when it does,
    # so calibrations that were bracketed are unchanged); 2026-11-15 fix for N = 900/5400, EV 0.3/0.45
    while flo < 0 and lo > 0.02:
        hi, fhi = lo, flo
        lo = lo / 2; flo = med(lo) - V_PLAN
    while fhi > 0 and hi < 20:
        lo, flo = hi, fhi
        hi = hi * 2; fhi = med(hi) - V_PLAN
    bracketed = flo >= 0 >= fhi
    if not bracketed:
        print("calibrate: target not bracketed, lo %.3f (%.4f) hi %.3f (%.4f)" % (lo, flo, hi, fhi), flush=True)
    for _ in range(14):                     # regula falsi / bisection on s
        mid = 0.5 * (lo + hi)
        fm = med(mid) - V_PLAN
        if abs(fm) < 2e-4:
            break
        if fm > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    s = mid
    # normal days: ratings, bands
    cs = [cpss.cfg(**base, s=s, seed=sd, keep=True) for sd in NORMAL_SEEDS]
    outs = [r for _, r in pool.map(_minv, cs)]
    rating = 1.3 * np.median(np.array([r["Jpk"] for r in outs]), axis=0)
    rating[case()["slack"]] = np.inf
    H = np.array([r["head"] for r in outs]); AM = np.array([r["ami"] for r in outs])
    head_band = _rollmax(np.quantile(H, 0.99, axis=0), 15) * 1.03 + 0.02
    ami_band = _rollmax(np.quantile(AM, 0.99, axis=0), 15) * 1.10 + 0.002
    lam = c["info_bg"] * c["info_win"]
    from scipy.stats import poisson
    info_thr = int(poisson.ppf(1 - 1e-5, lam))
    d = dict(s=s, bracketed=bool(bracketed), lo=lo, hi=hi, rating=rating.tolist(), head=head_band.tolist(), ami=ami_band.tolist(),
             info_thr=info_thr, base=base, minv_normal=[float(np.nanmin(r["Vmin"])) for r in outs])
    json.dump(d, open(f, "w"))
    if own:
        pool.close()
    return calibrate(c)


def apply_cal(c, cal):
    c = dict(c); c["s"] = cal["s"]; c["rating"] = cal["rating"]; c["band"] = cal["band"]
    c["info_thr"] = cal["info_thr"]
    return c


# ---------------------------------------------------------------- summaries
def summary(c, r):
    t0 = c["t0"] if c["msg"] else 0
    V = r["Vmin"]
    under = np.clip(grid.V_MIN - np.nan_to_num(V, nan=1.0), 0, None)
    ens = float(((r["load_dem"] - r["load_served"]) / 60.0).sum() / 1000.0)    # MWh unserved
    res_def = float((1 - r["served"]).sum())                                     # customer-fraction-minutes
    tv = r["t_v"]
    out = dict(viol=tv is not None, t_v=None if tv is None else tv - t0, t_v_abs=tv,
               viol_min=int((V < grid.V_MIN).sum()), viol_busmin=int(r["viol_bus"].sum()),
               vmin=float(np.nanmin(V)), vmax=float(np.nanmax(r["Vmax"])),
               over_min=int((r["Vmax"] > grid.V_MAX).sum()), under_int=float(under.sum()), ens=ens, res_def=res_def,
               t_alarm=r["t_alarm"], t_action=r["t_action"], acted=r["acted"] / r["N"],
               exposed=r["exposed_tot"] / r["N"], believers=r["believers"] / r["N"],
               n_trips=r["n_trips"], jmax=float(np.nanmax(r["Jmax"])) if np.isfinite(r["Jmax"]).any() else None)
    # restoration time: first minute after which all customers are served within limits for 30 min
    ok = r["served"] >= 0.999
    rt = None
    for t in range(len(ok) - 30):
        if ok[t:t + 30].all() and (t > 0 and not ok[t - 1]):
            rt = t
    out["t_restored"] = rt
    # longest spell below the limit (min); viol10 = a spell of at least 10 consecutive minutes
    b = np.concatenate([[0], (np.nan_to_num(V, nan=1.0) < grid.V_MIN).astype(int), [0]])
    d = np.diff(b); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
    out["spell_max"] = int((en - st).max()) if len(st) else 0
    out["viol10"] = out["spell_max"] >= 10
    out["res_int"] = float((1 - r["energ"]).sum()) if "energ" in r else None    # interruption part of res_def
    return out


def _work(c):
    r = cpss.run(case(), c)
    s = summary(c, r)
    if c.get("ret"):
        for k in c["ret"]:
            s[k] = r[k].tolist() if hasattr(r[k], "tolist") else r[k]
    return s


def runmany(cfgs, procs=None):
    with mp.Pool(procs or JOBS) as p:
        return p.map(_work, cfgs, chunksize=1)


def save(name, obj):
    json.dump(obj, open(os.path.join(RES, name), "w"), indent=1, default=float)


# ---------------------------------------------------------------- offline detectors (E4, E5)
def detect(c, r, cal, ks=(3, 5, 10), mults=(1.0, 1.05, 1.10), frm=None):
    """first alarm minute (>= t0 - 60) per channel and setting, computed from the recorded series.
    head: SCADA feeder-head P above band for k consecutive minutes (1-min data);
    ami: any bus 15-min mean metered P above band, available 15 min after the interval ends;
    info: posts in a 10-min window above the Poisson background threshold (x mult on threshold);
    volt: minimum feeder voltage below 0.955 (end-of-feeder sensors)."""
    head, ami, posts, V = np.asarray(r["head"]), np.asarray(r["ami"]), np.asarray(r["posts"]), np.asarray(r["Vmin"])
    T = len(head)
    frm = c["alarm_from"] if frm is None else frm
    head = head.copy(); head[:frm] = -np.inf
    V = V.copy(); V[:frm] = np.inf
    posts = posts.copy(); posts[:frm] = 0
    out = {}
    for m in mults:
        hb = cal["band"]["head"] * m
        over = head > hb
        for k in ks:
            run = np.convolve(over.astype(int), np.ones(k, int), "full")[:T] >= k
            out["head_k%d_m%.2f" % (k, m)] = _first(run)
        ab = cal["band"]["ami"] * m
        al = np.zeros(T, bool)
        for t in range(max(29, frm), T, 15):
            e = ami[t - 29:t - 14].mean(0)
            if np.any(e > ab[t - 14]):
                al[t] = True
        out["ami_m%.2f" % m] = _first(al)
        thr = cal["info_thr"] * m
        win = np.convolve(posts, np.ones(10), "full")[:T]
        out["info_m%.2f" % m] = _first(win > thr)
    out["volt"] = _first(V < V_PLAN)
    return out


def _first(mask):
    idx = np.flatnonzero(mask)
    return int(idx[0]) if len(idx) else None


def _work_det(c):
    r = cpss.run(case(), c)
    s = summary(c, r)
    cal = dict(band=c["band"], info_thr=c["info_thr"])
    s["det"] = detect(c, r, cal)
    return s


def runmany_det(cfgs, procs=None):
    with mp.Pool(procs or JOBS) as p:
        return p.map(_work_det, cfgs, chunksize=1)

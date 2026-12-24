#!/usr/bin/env python3
"""Cyber-physical-social distribution grid: a network of stochastic hybrid automata (households, EV
drivers, prosumers, operator, information source) composed with AC power flow on IEEE 33-bus.

Semantics (paper, Section 2). Each customer i is an automaton with modes
    U (unaware) -> E (exposed) -> B (believes, waiting; clock c_i <= d_i) -> A (acting) -> D (done)
                               \-> C (dismissed / corrected)
with orthogonal flags (EV owner, timer user, PV, battery, theft share, inverter override, cap override).
Exposure is a discrete-time SIR process on a two-layer graph (local ties inside a bus, online ties
across the feeder) plus a broadcast seed. Belief is a logit in trust. Delay is log-normal.
A correction spreads as a competing cascade. The operator is an automaton
Normal -> Alerted -> Deciding (delay d_O) -> Acting (fails with probability h, retried).
The physical layer is solved every minute (grid.solve) with steady-state volt-var.

Time: 1-min steps over a 24 h horizon that starts at 12:00 (index 0 = 12:00, 360 = 18:00,
660 = 23:00, 1439 = 11:59 next day).

All parameter values are defaults for sweeps, not claims; sources are in PARAMS.md.
"""
import csv
import datetime as dt
import glob
import os

import numpy as np
from scipy import sparse

import grid

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
EVDATA = os.path.join(DATA, "norway_sintef", "Dataset1_EV_charging_reports.csv")   # Sorensen et al. 2021, CC BY 4.0
T = 1440
H0 = 720                      # horizon starts at 12:00 of the household profile day


def hm(h, m=0):
    """clock time -> horizon index"""
    return int(((h * 60 + m) - H0) % 1440)


# ---------------------------------------------------------------- data
_PROF = None
_SESS = None


def profiles():
    """100 household profiles (kW, 1-min, 1440) from the IEEE European LV test feeder, rolled so that
    index 0 = 12:00"""
    global _PROF
    if _PROF is None:
        fs = sorted(glob.glob(os.path.join(DATA, "ieee_eulv", "profiles", "Load_profile_*.csv")),
                    key=lambda f: int(f.split("_")[-1].split(".")[0]))
        a = np.array([np.loadtxt(f, delimiter=",", skiprows=1, usecols=1) for f in fs])
        _PROF = np.roll(a, -H0, axis=1)
    return _PROF


def sessions():
    """SINTEF residential sessions with plug-in between 14:00 and 23:59 and >= 2 kWh:
    array of (plugin index, plugout index, kWh) in horizon minutes"""
    global _SESS
    if _SESS is None:
        rows = []
        for r in csv.DictReader(open(EVDATA), delimiter=";"):
            if r["End_plugout"] in ("", "NA") or r["User_type"] != "Private":
                continue
            s = dt.datetime.strptime(r["Start_plugin"], "%d.%m.%Y %H:%M")
            e = dt.datetime.strptime(r["End_plugout"], "%d.%m.%Y %H:%M")
            kwh = float(r["El_kWh"].replace(",", "."))
            if e <= s or kwh < 2 or not (14 <= s.hour <= 23):
                continue
            a = hm(s.hour, s.minute)
            b = min(T - 1, a + int((e - s).total_seconds() // 60))
            rows.append((a, b, kwh))
        _SESS = np.array(rows, dtype=float)
    return _SESS


# ---------------------------------------------------------------- configuration
DEFAULT = dict(
    seed=0, N=2700, s=None,
    # assets
    ev_share=0.15, timer_share=0.5, t_timer=hm(23), timer_rand=10, p_ev=7.2, p_ev_override=11.0,
    cap_override_share=0.0,
    pv_share=0.2, pv_kw=4.0, batt_share=0.5, batt_kw=3.0, batt_kwh=10.0, batt_soc0=0.5,
    vv=True, override_share=0.0,
    theft_share=0.0, theft_frac=0.5, theft_where="all",
    # information source (K5)
    msg=None, t0=hm(19), seed_reach=0.05, beta=0.004, gamma=1 / 60, k_loc=4, k_onl=8,
    pi_bar=0.25, a_tau=2.0, tau_mean=0.6, tau_conc=6.0, d_med=30.0, d_sig=0.8,
    win=(hm(18), hm(21)), app_kw=(1.0, 2.5), app_dur=(45, 120),
    # observation and operator (K4, K6)
    post_lag=15.0, info_burst_p=0.0, info_burst_rate=1.0, info_burst_dur=30,
    channel="head", k_alarm=5, fa_q=0.995, info_phi=0.05, info_bg=0.2, info_win=10,
    strategy=(), dO_med=10.0, dO_sig=0.6, hep=0.0, retry=3, abandon=False,
    r_c=0.4, beta_c=0.002, eps=0.6, eps_A=0.3, r_dr=0.4, kappa=0.6, dr_cut=0.15, dr_dur=120,
    tap_steps=3, curtail_share=0.5, curtail_kw=1.4, curtail_dur=180,
    auto_oltc=False, oltc_bus=5, oltc_low=0.97, oltc_band=0.02, oltc_delay=2,
    t_force_alarm=None, alarm_from=hm(15),
    # outage / restoration (K7 trigger, E6)
    outage=None,
    # protection
    trip=False, trip_heat=10.0, rating=None, reclose=30, clpu_k=0.6, rand_restart=0,
    keep=False,
)


def cfg(**kw):
    c = dict(DEFAULT); c.update(kw)
    return c


# ---------------------------------------------------------------- population
def population(case, c, rng):
    n, N = case["n"], c["N"]
    w = case["p0"] / case["p0"].sum()
    Nb = np.floor(w * N).astype(int)
    Nb[np.argsort(-(w * N - Nb))[: N - Nb.sum()]] += 1
    bus = np.repeat(np.arange(n), Nb)
    P = profiles()
    prof = rng.integers(0, P.shape[0], N)
    shift = rng.integers(-20, 21, N)
    base = np.array([np.roll(P[prof[i]], shift[i]) for i in range(N)])        # kW (N, T)
    if c.get("day_err", 0.0) > 0:
        # day-level load error unknown to planning and detection bands: one lognormal
        # factor per day and a common time shift of up to +-day_shift min; separate generator, so other draws are unchanged
        rd = np.random.default_rng(c["seed"] + 7919)
        fac = float(np.exp(c["day_err"] * rd.standard_normal()))
        sh = int(rd.integers(-c.get("day_shift", 0), c.get("day_shift", 0) + 1))
        base = np.roll(base, sh, axis=1) * fac
    pf_tan = np.where(case["p0"] > 0, case["q0"] / np.maximum(case["p0"], 1e-12), 0.0)[bus]
    ev = rng.random(N) < c["ev_share"]
    timer = ev & (rng.random(N) < c["timer_share"])
    S = sessions(); k = rng.integers(0, len(S), N)
    plug_in, plug_out, kwh = S[k, 0].astype(int), S[k, 1].astype(int), S[k, 2]
    pv = rng.random(N) < c["pv_share"]
    batt = pv & (rng.random(N) < c["batt_share"])
    capov = ev & (rng.random(N) < c["cap_override_share"])
    pev = np.where(capov, c["p_ev_override"], c["p_ev"])
    vvoff = (pv | batt) & (rng.random(N) < c["override_share"])
    # theft: share of customers, located on all / end-of-feeder / near-substation buses
    elig = np.ones(N, bool)
    if c["theft_where"] == "end":
        elig = np.isin(bus, END_BUSES)
    elif c["theft_where"] == "near":
        elig = np.isin(bus, NEAR_BUSES)
    nth = int(round(c["theft_share"] * N))
    theft = np.zeros(N)
    if nth:
        idx = rng.choice(np.flatnonzero(elig), size=min(nth, elig.sum()), replace=False)
        theft[idx] = c["theft_frac"]
    tau = rng.beta(c["tau_mean"] * c["tau_conc"], (1 - c["tau_mean"]) * c["tau_conc"], N)
    # two-layer social graph
    rows, cols = [], []
    for b in range(n):
        ids = np.flatnonzero(bus == b)
        if len(ids) < 2:
            continue
        for _ in range(c["k_loc"] // 2):
            perm = rng.permutation(ids)
            rows += list(ids); cols += list(perm)
    for _ in range(c["k_onl"] // 2):
        rows += list(range(N)); cols += list(rng.permutation(N))
    A = sparse.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N)).tocsr()
    A = ((A + A.T) > 0).astype(np.float64)
    A.setdiag(0); A.eliminate_zeros()
    return dict(N=N, Nb=Nb, bus=bus, base=base, pf_tan=pf_tan, ev=ev, timer=timer, plug_in=plug_in,
                plug_out=plug_out, kwh=kwh, pv=pv, batt=batt, pev=pev, vvoff=vvoff, theft=theft,
                tau=tau, A=A)


END_BUSES = [14, 15, 16, 17, 29, 30, 31, 32]     # 0-indexed: far ends of the main feeder and lateral 3
NEAR_BUSES = [1, 2, 3, 18, 19, 22, 23]


def pv_shape():
    h = (np.arange(T) + H0) / 60.0 % 24
    return np.clip(np.sin(np.pi * (h - 6) / 14), 0, None) * 0.8 * ((h > 6) & (h < 20))


def ev_schedule(pop, c, rng):
    """normal (no-message) EV charging start per customer and minutes needed"""
    start = pop["plug_in"].copy()
    tstart = c["t_timer"] + rng.integers(0, c["timer_rand"] + 1, pop["N"])
    start = np.where(pop["timer"], np.maximum(start, tstart), start)
    need = np.ceil(pop["kwh"] / pop["pev"] * 60).astype(int)
    return start, need


# ---------------------------------------------------------------- volt-var (IEEE 1547 Cat B shape)
def vv_curve(V):
    """reactive demand per unit of available kvar (+ absorb, - inject)"""
    up = np.clip((V - 1.02) / 0.06, 0, 1)
    dn = np.clip((0.98 - V) / 0.06, 0, 1)
    return up - dn


# ---------------------------------------------------------------- one run
def run(case, c, pop=None, rng=None):
    rng = rng or np.random.default_rng(c["seed"])
    pop = pop or population(case, c, rng)
    N, n, bus = pop["N"], case["n"], pop["bus"]
    s = c["s"] if c["s"] is not None else 1.0
    # theft: theta = unmetered load as a fraction of the metered (planned) load of that customer
    th = pop["theft"]
    base = pop["base"] * s * (1 + th[:, None])                      # true household base, kW
    pop["curt"] = np.zeros(N, bool)
    reclose = []
    trips_br = {}
    ev_start, ev_need = ev_schedule(pop, c, rng)
    ev_left = ev_need.copy().astype(float)            # charging minutes still to deliver
    pvp = pv_shape()
    batt_soc = np.full(N, c["batt_soc0"]) * pop["batt"]
    # ---- automaton state
    INF = 10 ** 9
    t_exp = np.full(N, INF); belief = np.zeros(N, bool); spreading = np.zeros(N, bool)
    t_act = np.full(N, INF); acting = np.zeros(N, bool); done = np.zeros(N, bool)
    cancelled = np.zeros(N, bool); inoc = np.zeros(N, bool)
    corr_seen = np.zeros(N, bool); corr_spread = np.zeros(N, bool)
    app_kw = rng.uniform(*c["app_kw"], N); app_dur = rng.integers(c["app_dur"][0], c["app_dur"][1] + 1, N)
    app_end = np.full(N, -1)
    d = np.exp(np.log(max(c["d_med"], 1e-9)) + c["d_sig"] * rng.standard_normal(N)) if c["d_med"] > 0 \
        else np.zeros(N)
    logit = np.log(c["pi_bar"] / (1 - c["pi_bar"])) if 0 < c["pi_bar"] < 1 else (50 if c["pi_bar"] >= 1 else -50)
    tc = c["tau_mean"] if c.get("tau_center") is None else c["tau_center"]   # optional fixed centre
    pi_i = 1 / (1 + np.exp(-(logit + c["a_tau"] * (pop["tau"] - tc))))
    u_belief = rng.random(N)
    A = pop["A"]
    # ---- operator automaton
    op_mode, op_t, op_tries = "N", INF, 0
    t_alarm, actions, t_action = INF, [], INF
    curtail_until, dr_until, tap = -1, -1, 0
    auto_tap, low_cnt, high_cnt = 0, 0, 0          # automatic OLTC with line-drop compensation (2026-11-15)
    dr_comply = np.zeros(N, bool)
    # ---- outage state
    # energised[k] is the state of the switch that feeds bus k; a bus is live only if every switch on
    # its path from the substation is closed (2026-11-15: topology-aware energisation; before, a stage
    # or a reclose could energise a block below a dead section and re-apply cold-load pickup)
    energised = np.ones(n, bool); t_restore_bus = np.full(n, -1); out_since = np.full(n, -1)
    anc = (case["M"] > 0).T.astype(int)              # anc[j, k] = 1 if switch k is on the path of bus j
    live_of = lambda: (anc @ (~energised).astype(int)) == 0
    live = live_of()
    O = c["outage"]
    if O:
        down = np.flatnonzero(case["M"][O["bus"]] > 0)
        blocks = [down] if not O.get("staged") else np.array_split(down, O.get("n_stage", 3))
    clpu = np.zeros(n)
    over_cnt = np.zeros(n)
    rating = c["rating"]
    restart_delay = np.zeros(N, int)
    # ---- detection thresholds (from calibrate())
    band = c.get("band")
    info_thr = c.get("info_thr")
    # ---- records
    Vmin = np.zeros(T); Vmax = np.zeros(T); Vall = np.zeros((T, n)) if c["keep"] else None
    Jmax = np.zeros(T); head = np.zeros(T); head_meter = np.zeros(T); acting_n = np.zeros(T)
    exposed_n = np.zeros(T); served = np.zeros(T); energ = np.zeros(T); load_served = np.zeros(T); load_dem = np.zeros(T)
    viol_bus = np.zeros(T); posts = np.zeros(T)
    ami_bus = np.zeros((T, n))
    alarm_hist = np.zeros(T, bool)
    S_cap = np.maximum(c["pv_kw"] * pop["pv"], c["batt_kw"] * pop["batt"]) * 1.1
    vv_on = (pop["pv"] | pop["batt"]) & (~pop["vvoff"]) & bool(c["vv"])
    ptan = pop["pf_tan"]
    run_cnt = 0; n_trips = 0; Jpk = np.zeros(n); post_rate = 0.0
    burst_t = int(rng.integers(0, T - c["info_burst_dur"])) if rng.random() < c["info_burst_p"] else None
    Vc = np.ones(n, dtype=complex)
    for t in range(T):
        # ---------- outage events
        if O:
            if t == O["t_fail"]:
                energised[down] = False
            if t >= O["t_fail"] + O["dur"]:
                for j, blk in enumerate(blocks):
                    tr = O["t_fail"] + O["dur"] + j * O.get("stage_gap", 15)
                    if t == tr:
                        energised[blk] = True
        for tr, k_sw in reclose:
            if t == tr:
                energised[k_sw] = True
        live_new = live_of()
        went_dead = live & ~live_new
        out_since[went_dead] = t
        came_back = live_new & ~live                   # cold-load pickup and EV restart only on re-energisation
        if came_back.any():
            cb = np.flatnonzero(came_back)
            t_restore_bus[cb] = t
            clpu[cb] = c["clpu_k"] * np.minimum(1, (t - out_since[cb]) / 120.0)
            cust = np.isin(bus, cb)
            restart_delay[cust] = t + (rng.integers(0, c["rand_restart"] + 1, cust.sum())
                                       if c["rand_restart"] > 0 else 0)
        live = live_new
        # ---------- information source S
        if c["msg"] and t == c["t0"]:
            seeds = rng.random(N) < c["seed_reach"]
            newly = seeds & (t_exp == INF)
            _expose(newly, t, t_exp, belief, spreading, cancelled, inoc, pi_i, u_belief, t_act, d, pop, c,
                    ev_start)
        elif c["msg"] and t > c["t0"]:
            cnt = A @ spreading.astype(np.float64)
            p = 1 - (1 - c["beta"]) ** cnt
            newly = (t_exp == INF) & (rng.random(N) < p)
            _expose(newly, t, t_exp, belief, spreading, cancelled, inoc, pi_i, u_belief, t_act, d, pop, c,
                    ev_start)
            stop = spreading & (rng.random(N) < c["gamma"])
            spreading[stop] = False
        # ---------- correction cascade
        if "correct" in actions:
            if t == t_action:
                newc = (rng.random(N) < c["r_c"]) & ~corr_seen
            else:
                cnt = A @ corr_spread.astype(np.float64)
                newc = (~corr_seen) & (rng.random(N) < 1 - (1 - c["beta_c"]) ** cnt)
            if newc.any():
                corr_seen[newc] = True
                acc = newc & (rng.random(N) < c["eps"] * (0.5 + pop["tau"]))   # trust in the utility scales uptake
                corr_spread[acc] = True
                pend = acc & belief & ~acting & ~done & ~cancelled
                cancelled[pend] = True; spreading[pend] = False
                inoc[acc & (t_exp == INF)] = True
                rev = newc & acting & (rng.random(N) < c["eps_A"])
                _stop(rev, acting, done, app_end, t)
            corr_spread[corr_spread & (rng.random(N) < c["gamma"])] = False
        # ---------- household actions (B -> A)
        start = belief & ~acting & ~done & ~cancelled & (t >= t_act)
        if start.any():
            acting[start] = True
            app_end[start] = np.maximum(t, _win_start(c, t)) + app_dur[start]
        # ---------- device power per customer (kW)
        p = base[:, t] * (1 + clpu[bus] * np.exp(-np.maximum(t - t_restore_bus[bus], 0) / 40.0)
                          * (t_restore_bus[bus] >= 0))
        if dr_until >= t:
            p = p * np.where(dr_comply, 1 - c["dr_cut"], 1.0)
        # EVs: normal schedule or acted earlier (timer override)
        ev_go = pop["ev"] & (ev_left > 0) & (t >= pop["plug_in"]) & (t <= pop["plug_out"])
        sched = ev_go & (t >= ev_start)
        act_ev = ev_go & acting & pop["timer"] & (c["msg"] in ("discount", "outage"))
        on = sched | act_ev
        on &= t >= restart_delay
        pe = np.where(on, pop["pev"], 0.0)
        if curtail_until >= t:
            pe = np.where(pop["curt"], np.minimum(pe, c["curtail_kw"]), pe)
        # appliances shifted by the message
        appl = acting & (t < app_end) & (t >= _win_start(c, t)) & (c["msg"] == "discount")
        appl |= acting & (t < app_end) & (c["msg"] == "outage") & ~pop["ev"]
        pa = np.where(appl, app_kw, 0.0)
        # batteries: precharge (outage / discount), discharge for export rumour, else idle
        pb = np.zeros(N)
        if c["msg"] in ("outage", "discount"):
            ch = acting & pop["batt"] & (batt_soc < 1)
            pb = np.where(ch, c["batt_kw"], 0.0)
            batt_soc = np.minimum(1, batt_soc + pb / 60 / c["batt_kwh"])
        elif c["msg"] == "export":
            dis = acting & pop["batt"] & (batt_soc > 0.1) & (t < app_end)
            pb = np.where(dis, -c["batt_kw"], 0.0)
            batt_soc = np.maximum(0, batt_soc + pb / 60 / c["batt_kwh"])
        ppv = -c["pv_kw"] * pvp[t] * pop["pv"]
        cust_on = live[bus]
        p_tot = (p + pe + pa + pb + ppv) * cust_on
        q_tot = (p * ptan) * cust_on
        ev_left = ev_left - (pe > 0) * cust_on * (pe / pop["pev"])
        # metered: theft share of base and of shifted appliance load is not metered
        p_meter = p_tot - (th / (1 + th)) * (p + pa) * cust_on
        # ---------- physics
        Pb = np.bincount(bus, p_tot, n) / 1000.0
        Qb = np.bincount(bus, q_tot, n) / 1000.0
        qavail = np.sqrt(np.maximum(S_cap ** 2 - (pb + ppv) ** 2, 0)) * vv_on * cust_on * \
            ((pvp[t] > 0) | pop["batt"])
        Qcap_b = np.bincount(bus, qavail, n) / 1000.0
        qfun = (lambda V: Qcap_b[None, :] * vv_curve(V)) if (c["vv"] and Qcap_b.any()) else None
        vs = 1.0 + max(tap, auto_tap) * grid.TAP_STEP
        V, J, Vc = grid.solve(case, Pb, Qb, vs=vs, qfun=qfun, tol=1e-7, V0=Vc)
        V, J = V[0], J[0]
        V = np.where(live, V, np.nan)
        if c.get("auto_oltc", False):
            # the regulator sees the voltage at its compensation point (the load centre that line-drop compensation
            # estimates) and moves one step after oltc_delay minutes outside the band
            vl = V[c.get("oltc_bus", 5)]
            low_cnt = low_cnt + 1 if (np.isfinite(vl) and vl < c.get("oltc_low", 0.97)) else 0
            high_cnt = high_cnt + 1 if (np.isfinite(vl) and vl > c.get("oltc_low", 0.97) + c.get("oltc_band", 0.02)) else 0
            if low_cnt >= c.get("oltc_delay", 2) and auto_tap < c["tap_steps"]:
                auto_tap += 1; low_cnt = 0
            if high_cnt >= c.get("oltc_delay", 2) and auto_tap > 0:
                auto_tap -= 1; high_cnt = 0
        # protection: sustained overload trips the branch (and everything below it)
        if c["trip"] and rating is not None:
            # inverse-time thermal element: heat += (I/I_rat)^2 - 1 per minute, trips at trip_heat
            over_cnt = np.maximum(0.0, over_cnt + np.where(live, (J / rating) ** 2 - 1, -1))
            tripped = np.flatnonzero(over_cnt >= c["trip_heat"])
            if len(tripped):
                k = tripped[np.argmax(case["M"][tripped].sum(1))]
                blk = np.flatnonzero(case["M"][k] > 0)
                energised[k] = False; over_cnt[blk] = 0         # open the switch of branch k only
                live_new = live_of(); out_since[live & ~live_new] = t; live = live_new
                if c.get("backoff", "feeder") == "branch":       # back-off per branch
                    nb_k = trips_br.get(k, 0); trips_br[k] = nb_k + 1
                    reclose.append((t + c["reclose"] * 2 ** nb_k, k)); n_trips += 1
                else:
                    reclose.append((t + c["reclose"] * 2 ** n_trips, k)); n_trips += 1   # back-off after failed recloses
        Vmin[t] = np.nanmin(V) if np.isfinite(V).any() else np.nan
        Vmax[t] = np.nanmax(V) if np.isfinite(V).any() else np.nan
        Jmax[t] = np.max(J / rating) if rating is not None else np.nan
        Jpk = np.maximum(Jpk, np.where(live, J, 0))
        if c["keep"]:
            Vall[t] = V
        head[t] = Pb.sum(); head_meter[t] = p_meter.sum() / 1000.0
        ami_bus[t] = np.bincount(bus, p_meter, n) / 1000.0
        acting_n[t] = acting.sum(); exposed_n[t] = (t_exp < INF).sum()
        okv = live & (np.nan_to_num(V, nan=0) >= grid.V_MIN)
        served[t] = okv[bus].mean()
        energ[t] = live[bus].mean()          # share of customers energised (interruption part of the loss)
        viol_bus[t] = (live & (np.nan_to_num(V, nan=9) < grid.V_MIN)).sum()
        dem = (p + pe + pa + pb).sum()
        load_dem[t] = dem; load_served[t] = ((p + pe + pa + pb) * cust_on).sum()
        # ---------- observation channels and operator automaton O
        newbel = ((t_exp == t) & belief).sum()
        post_rate = post_rate * (1 - 1 / c["post_lag"]) + newbel / c["post_lag"]   # posting lag (exp. kernel)
        burst = c["info_burst_rate"] if (burst_t is not None and burst_t <= t < burst_t + c["info_burst_dur"]) else 0.0
        posts[t] = rng.poisson(c["info_phi"] * post_rate + c["info_bg"] + burst)
        fire = False
        if band is not None:
            if c["channel"] in ("head", "combined"):
                run_cnt = run_cnt + 1 if head[t] > band["head"][t] else 0
                fire |= run_cnt >= c["k_alarm"]
            if c["channel"] in ("ami", "combined") and t % 15 == 14 and t >= 29:
                e = ami_bus[t - 29:t - 14].mean(0)                      # 15-min energy, 15-min latency
                fire |= bool(np.any(e > band["ami"][t - 14]))
            if c["channel"] in ("info", "combined") and info_thr is not None:
                fire |= posts[max(0, t - c["info_win"] + 1):t + 1].sum() > info_thr
            if c["channel"] == "volt":
                fire |= Vmin[t] < band.get("v", 0.955)
        if t < c["alarm_from"]:
            fire = False
        if c["t_force_alarm"] is not None and t == c["t_force_alarm"]:
            fire = True
        alarm_hist[t] = fire
        if op_mode == "N" and fire and c["strategy"]:
            op_mode = "D"; t_alarm = t
            op_t = t + max(1, int(round(np.exp(np.log(c["dO_med"]) + c["dO_sig"] * rng.standard_normal()))))
        if op_mode == "D" and t >= op_t:
            fail = rng.random() < c["hep"]
            if fail and op_tries < c["retry"]:
                op_tries += 1
                op_t = t + max(1, int(round(np.exp(np.log(c["dO_med"]) + c["dO_sig"] * rng.standard_normal()))))
            elif fail and c["abandon"]:              # 2026-11-15: action given up after the retries
                op_mode = "F"
            else:
                op_mode = "A"; t_action = t + 1; actions = list(c["strategy"])
                if "dr" in actions:
                    dr_comply = (rng.random(N) < c["r_dr"]) & (rng.random(N) < c["kappa"])
                    dr_until = t + c["dr_dur"]
                    stopn = dr_comply & acting
                    _stop(stopn, acting, done, app_end, t)
                    canc = dr_comply & belief & ~acting & ~done
                    cancelled[canc] = True
                if "tap" in actions:
                    tap = c["tap_steps"]
                if "curtail" in actions:
                    pop["curt"] = pop["ev"] & (rng.random(N) < c["curtail_share"])
                    curtail_until = t + c["curtail_dur"]
    viol = Vmin < grid.V_MIN
    t_v = int(np.argmax(viol)) if viol.any() else None
    out = dict(Vmin=Vmin, Vmax=Vmax, Jmax=Jmax, Jpk=Jpk, head=head, head_meter=head_meter, acting=acting_n, exposed=exposed_n,
               served=served, energ=energ, viol_bus=viol_bus, posts=posts, ami=ami_bus, alarm=alarm_hist,
               load_dem=load_dem, load_served=load_served,
               t_v=t_v, t_alarm=None if t_alarm == INF else int(t_alarm),
               t_action=None if t_action == INF else int(t_action),
               believers=int(belief.sum()), exposed_tot=int((t_exp < INF).sum()),
               acted=int((acting | done).sum()), N=N, n_trips=n_trips)
    if c["keep"]:
        out["V"] = Vall
    return out


def _win_start(c, t):
    return c["win"][0] if c["msg"] == "discount" else t


def _expose(newly, t, t_exp, belief, spreading, cancelled, inoc, pi_i, u, t_act, d, pop, c, ev_start):
    if not newly.any():
        return
    t_exp[newly] = t
    bel = newly & (u < pi_i) & ~inoc
    belief[bel] = True; spreading[bel] = True
    ta = t + np.ceil(d).astype(int)
    if c["msg"] in ("discount", "outage"):
        # an EV timer user acts only once plugged in; non-EV households act at the delay
        ta = np.where(pop["ev"], np.maximum(ta, pop["plug_in"]), ta)
    if c["msg"] in ("export", "discount"):
        ta = np.maximum(ta, c["win"][0])
    t_act[bel] = ta[bel]


def _stop(mask, acting, done, app_end, t):
    acting[mask] = False; done[mask] = True; app_end[mask] = t

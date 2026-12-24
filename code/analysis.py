#!/usr/bin/env python3
"""Mean-field abstraction of the automaton network and the closed-form quantities of Section 3:

  Prop 1 (critical mass)   kappa*(t) = min_j m_j(t) / sum_b R_jb N_b       [kW per customer]
                            a*(t)     = kappa*(t) / pbar(t)                 [fraction of customers]
  Prop 2 (time to violation) T_v = inf{ t : pi (dE * K)(t) >= kappa*(t) }, with
                            lower bound from K_inst >= K (instant response, no completion) and
                            upper bound from a window argument on K.
  Prop 3 (race)             latest safe correction time t_c* from the correction reach and efficacy.
  Prop 4 (hidden state)     shift of kappa* by theft and inverter override.
Everything here is computed from the same population and baseline as the simulator.
"""
import numpy as np

import cpss
import grid


# ---------------------------------------------------------------- baseline margins
def baseline(case, c, seeds):
    """mean no-event bus voltages (T, n) and mean volt-var support"""
    Vs = []
    for sd in seeds:
        cc = dict(c); cc.update(seed=sd, msg=None, keep=True, strategy=())
        Vs.append(cpss.run(case, cc)["V"])
    return np.mean(Vs, axis=0)


def sens(case, Nb):
    """sum_b R_jb N_b / 1000 : voltage drop (pu) at bus j per kW added at every customer"""
    return (case["R"] @ Nb) / 1000.0


def kappa_star(case, Vbar, Nb):
    m = Vbar - grid.V_MIN                                   # (T, n)
    S = sens(case, Nb)                                      # (n,)
    ratio = np.where(S[None, :] > 0, m / np.where(S > 0, S, 1.0)[None, :], np.inf)
    return np.min(ratio, axis=1)                            # (T,) kW per customer


def kappa_star_bfs(case, c, cal_s, seeds, t_list, pbar_fun=None):
    """exact critical uniform increment (kW per customer) by bisection with the full AC power flow and
    volt-var, at selected minutes, on the mean of several no-event days"""
    out = []
    for t in t_list:
        vals = []
        for sd in seeds:
            rng = np.random.default_rng(sd)
            cc = dict(c); cc.update(seed=sd, s=cal_s)
            pop = cpss.population(case, cc, rng)
            vals.append(_bisect_inc(case, cc, pop, t))
        out.append(float(np.mean(vals)))
    return np.array(out)


def _snapshot(case, c, pop, t, inc):
    """bus P, Q and volt-var capacity of a no-event day at minute t with a uniform increment inc kW"""
    rng = np.random.default_rng(c["seed"] + 7)
    ev_start, _ = cpss.ev_schedule(pop, c, rng)
    s = c["s"]; N = pop["N"]; bus = pop["bus"]; n = case["n"]
    p = pop["base"][:, t] * s
    ev_on = pop["ev"] & (t >= pop["plug_in"]) & (t <= pop["plug_out"]) & (t >= ev_start) & \
        (t < ev_start + np.ceil(pop["kwh"] / pop["pev"] * 60))
    pe = np.where(ev_on, pop["pev"], 0)
    ppv = -c["pv_kw"] * cpss.pv_shape()[t] * pop["pv"]
    P = np.bincount(bus, p + pe + ppv + inc, n) / 1000
    Q = np.bincount(bus, p * pop["pf_tan"], n) / 1000
    S_cap = np.maximum(c["pv_kw"] * pop["pv"], c["batt_kw"] * pop["batt"]) * 1.1
    vv_on = (pop["pv"] | pop["batt"]) & ~pop["vvoff"] & bool(c["vv"])
    qav = np.sqrt(np.maximum(S_cap ** 2 - ppv ** 2, 0)) * vv_on * ((cpss.pv_shape()[t] > 0) | pop["batt"])
    Qc = np.bincount(bus, qav, n) / 1000
    return P, Q, Qc


def _bisect_inc(case, c, pop, t, vv=True):
    def vmin(inc):
        P, Q, Qc = _snapshot(case, c, pop, t, inc)
        qf = (lambda V: Qc[None, :] * cpss.vv_curve(V)) if (vv and c["vv"] and Qc.any()) else None
        V, _ = grid.solve(case, P, Q, qfun=qf, tol=1e-8)
        return V.min()
    if vmin(0) < grid.V_MIN:
        return 0.0
    lo, hi = 0.0, 0.5
    while vmin(hi) >= grid.V_MIN:
        hi *= 2
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if vmin(mid) >= grid.V_MIN:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def kappa_star_lin_snapshot(case, c, pop, t):
    """LinDistFlow critical increment on the same snapshot (no volt-var)"""
    P, Q, Qc = _snapshot(case, c, pop, t, 0.0)
    V, _ = grid.solve(case, P, Q)
    m = V[0] - grid.V_MIN
    S = sens(case, pop["Nb"].astype(float))
    return float(np.min(np.where(S > 0, m / np.where(S > 0, S, 1.0), np.inf)))


# ---------------------------------------------------------------- response kernel K(s, t)
def kernel(case, c, seeds, T=cpss.T, ds=1):
    """K[s, t]: expected extra power (kW) at minute t of a believer first exposed at minute s,
    averaged over the population (presence, delay, device type, completion), by Monte Carlo over
    customers. Returned on a coarse grid of exposure times s (every ds minutes) from t0."""
    t0 = c["t0"]
    S = np.arange(t0, T, ds)
    K = np.zeros((len(S), T)); Kinst = np.zeros((len(S), T))
    cnt = 0
    for sd in seeds:
        rng = np.random.default_rng(sd)
        cc = dict(c); cc["seed"] = sd
        pop = cpss.population(case, cc, rng)
        ev_start, ev_need = cpss.ev_schedule(pop, cc, rng)
        N = pop["N"]
        d = np.exp(np.log(max(c["d_med"], 1e-9)) + c["d_sig"] * rng.standard_normal(N)) if c["d_med"] > 0 \
            else np.zeros(N)
        app_kw = rng.uniform(*c["app_kw"], N); app_dur = rng.integers(c["app_dur"][0], c["app_dur"][1] + 1, N)
        for i, s in enumerate(S):
            ta = s + np.ceil(d).astype(int)
            if c["msg"] in ("discount", "outage"):
                ta = np.where(pop["ev"], np.maximum(ta, pop["plug_in"]), ta)
            if c["msg"] == "discount":
                ta = np.maximum(ta, c["win"][0])
            k, ki = _device_power(cc, pop, ev_start, ev_need, ta, app_kw, app_dur, s, T)
            K[i] += k; Kinst[i] += ki
        cnt += 1
    return S, K / cnt, Kinst / cnt


def _iv(diff, a, b, w, T):
    """add weight w on [a, b) to a difference array (vectorised, clipped to [0, T])"""
    a = np.clip(a, 0, T); b = np.clip(b, 0, T)
    ok = b > a
    np.add.at(diff, a[ok], w[ok]); np.add.at(diff, b[ok], -w[ok])


def _device_power(c, pop, ev_start, ev_need, ta, app_kw, app_dur, s, T, w=None):
    """mean over customers of the extra power profile when acting from ta, and the instant-response
    envelope (act at s, never complete). w: optional per-customer thinning weight."""
    N = len(ta)
    w = np.ones(N) if w is None else w
    ev, timer, batt = pop["ev"], pop["timer"], pop["batt"]
    tot = np.zeros(T + 1); inst = np.zeros(T + 1)
    big = np.full(N, T)
    if c["msg"] in ("outage", "discount"):
        who = ~ev if c["msg"] == "outage" else np.ones(N, bool)
        _iv(tot, ta[who], (ta + app_dur)[who], (app_kw * w)[who], T)
        _iv(inst, np.full(who.sum(), s), big[who], app_kw[who], T)
        tv = timer & (ev_start > ta)
        end = np.minimum(ta + ev_need, pop["plug_out"] + 1)
        _iv(tot, ta[tv], end[tv], (pop["pev"] * w)[tv], T)
        moved = tv & (ta + ev_need <= ev_start)
        endn = np.minimum(ev_start + ev_need, pop["plug_out"] + 1)
        _iv(tot, ev_start[moved], endn[moved], -(pop["pev"] * w)[moved], T)
        tvi = timer & (ev_start > s)
        _iv(inst, np.maximum(s, pop["plug_in"])[tvi], big[tvi], pop["pev"][tvi], T)
        dur = int(np.ceil((1 - c["batt_soc0"]) * c["batt_kwh"] / c["batt_kw"] * 60))
        _iv(tot, ta[batt], ta[batt] + dur, np.full(batt.sum(), c["batt_kw"]) * w[batt], T)
        _iv(inst, np.full(batt.sum(), s), big[batt], np.full(batt.sum(), c["batt_kw"]), T)
    return np.cumsum(tot)[:T] / N, np.cumsum(inst)[:T] / N


# ---------------------------------------------------------------- mean-field exposure
def mf_exposure(c, kbar, T=cpss.T, pi_eff=None):
    """discrete-time mean-field SIR on a graph of mean degree kbar; returns cumulative exposure E(t)"""
    pi_ = c["pi_bar"] if pi_eff is None else pi_eff
    E = np.zeros(T); y = 0.0; e = 0.0
    for t in range(T):
        if t == c["t0"]:
            e = c["seed_reach"]; y = pi_ * e
        elif t > c["t0"]:
            new = (1 - e) * (1 - (1 - c["beta"]) ** (kbar * y))
            e += new; y = y * (1 - c["gamma"]) + pi_ * new
        E[t] = e
    return E


def acting_power(E, S, K, pi_eff):
    """mean extra power per customer pi * sum_s dE(s) K(s, t)"""
    dE = np.diff(np.concatenate([[0.0], E]))
    w = dE[S]
    return pi_eff * (w[:, None] * K).sum(0)


def first_cross(x, thr, frm):
    idx = np.flatnonzero(x[frm:] >= thr[frm:])
    return None if len(idx) == 0 else int(idx[0])


def upper_bound(E, S, K, pi_eff, kstar, t0, wins=(10, 20, 30, 60, 90)):
    """T_upper = min over (s, w, tau) with pi (E(s)-E(s-w)) min_{u in [tau, tau+w]} Kbar(u) >= kappa*(s+tau),
    where Kbar(u) = min over exposure times of K(s', s'+u) (stationary lower envelope of the kernel)."""
    T = len(E)
    Kmin = np.full(T, np.inf)
    for i, s in enumerate(S):
        L = T - s
        Kmin[:L] = np.minimum(Kmin[:L], K[i, s:])
    Kmin[~np.isfinite(Kmin)] = 0
    best = None
    for w in wins:
        roll = np.array([Kmin[u:u + w + 1].min() if u + w < T else 0 for u in range(T)])
        for s in range(t0, T):
            mass = pi_eff * (E[s] - E[s - w - 1] if s - w - 1 >= t0 else E[s])
            if mass <= 0:
                continue
            cand = np.flatnonzero(mass * roll[: T - s] >= kstar[s: T])
            if len(cand):
                tv = s + int(cand[0]) - t0
                best = tv if best is None else min(best, tv)
    return best


def pi_eff(c, seeds=(0, 1, 2)):
    """population mean of the logit belief probability"""
    vals = []
    for sd in seeds:
        rng = np.random.default_rng(sd)
        tau = rng.beta(c["tau_mean"] * c["tau_conc"], (1 - c["tau_mean"]) * c["tau_conc"], 200000)
        lg = np.log(c["pi_bar"] / (1 - c["pi_bar"]))
        vals.append(np.mean(1 / (1 + np.exp(-(lg + c["a_tau"] * (tau - c["tau_mean"]))))))
    return float(np.mean(vals))


def mean_degree(case, c, seed=0):
    pop = cpss.population(case, c, np.random.default_rng(seed))
    return float(pop["A"].sum() / pop["N"])


# ---------------------------------------------------------------- Prop 3: race with a correction
def mf_reach(t_c, r_c, beta_c, gamma, kbar, acc, T=cpss.T):
    """mean-field reach R(t) of a correction seeded at t_c (fraction r_c), spread by acceptors (prob acc)"""
    R = np.zeros(T); y = 0.0; e = 0.0
    for t in range(T):
        if t == t_c:
            e = r_c; y = acc * e
        elif t > t_c:
            new = (1 - e) * (1 - (1 - beta_c) ** (kbar * y))
            e += new; y = y * (1 - gamma) + acc * new
        R[t] = e
    return R


def acc_mean(c, n=200000, seed=7):
    """population-mean correction acceptance E[min(1, eps (0.5 + tau_i))] over the Beta trust distribution"""
    rng = np.random.default_rng(seed)
    tau = rng.beta(c["tau_mean"] * c["tau_conc"], (1 - c["tau_mean"]) * c["tau_conc"], n)
    return float(np.mean(np.minimum(1.0, c["eps"] * (0.5 + tau))))


def race_curve(case, c, kstar, t_c_list, seeds=(0,)):
    """for each correction issue time t_c: mean-field peak excess pi (dE*K_c)(t) - kappa*(t) and the
    predicted first crossing; K_c thins each believer's action by 1 - eps_eff R(ta) and reverts acting
    customers with eps_A R(t)."""
    pe = pi_eff(c); kb = mean_degree(case, c)
    E = mf_exposure(c, kb, pi_eff=pe)
    acc = acc_mean(c)
    out = []
    for t_c in t_c_list:
        R = mf_reach(t_c, c["r_c"], c["beta_c"], c["gamma"], kb, acc)
        S, K = kernel_corr(case, c, seeds, R, acc)
        P = pe * (np.diff(np.concatenate([[0.0], E]))[S][:, None] * K).sum(0)
        out.append(dict(t_c=int(t_c), cross=first_cross(P, kstar, c["t0"]),
                        excess=float((P - kstar)[c["t0"]:].max())))
    return out


def kernel_corr(case, c, seeds, R, acc, T=cpss.T):
    t0 = c["t0"]
    S = np.arange(t0, min(T, t0 + 300))
    K = np.zeros((len(S), T))
    for sd in seeds:
        rng = np.random.default_rng(sd)
        cc = dict(c); cc["seed"] = sd
        pop = cpss.population(case, cc, rng)
        ev_start, ev_need = cpss.ev_schedule(pop, cc, rng)
        N = pop["N"]
        d = np.exp(np.log(max(c["d_med"], 1e-9)) + c["d_sig"] * rng.standard_normal(N)) if c["d_med"] > 0 \
            else np.zeros(N)
        app_kw = rng.uniform(*c["app_kw"], N); app_dur = rng.integers(c["app_dur"][0], c["app_dur"][1] + 1, N)
        accp = np.minimum(1, c["eps"] * (0.5 + pop["tau"]))
        for i, s in enumerate(S):
            ta = s + np.ceil(d).astype(int)
            if c["msg"] in ("discount", "outage"):
                ta = np.where(pop["ev"], np.maximum(ta, pop["plug_in"]), ta)
            keep = 1 - accp * R[np.minimum(ta, T - 1)]
            prof = _device_power_w(cc, pop, ev_start, ev_need, ta, app_kw, app_dur, s, T, keep)
            revert = 1 - c["eps_A"] * np.maximum(R - R[np.minimum(s, T - 1)], 0)
            K[i] += prof * revert
    return S, K / len(seeds)


def _device_power_w(c, pop, ev_start, ev_need, ta, app_kw, app_dur, s, T, w):
    return _device_power(c, pop, ev_start, ev_need, ta, app_kw, app_dur, s, T, w)[0]


# ---------------------------------------------------------------- event-consistent critical fraction
def action_vector(c, pop, t, rng=None):
    """increment (kW) of each customer if it acts at minute t under message c['msg'] (outage warning):
    appliances for non-EV households, EV charging for timer users plugged in before their timer start,
    battery charging for battery owners"""
    rng = rng or np.random.default_rng(c["seed"] + 11)
    ev_start, _ = cpss.ev_schedule(pop, c, rng)
    app = rng.uniform(*c["app_kw"], pop["N"])
    inc = np.where(~pop["ev"], app, 0.0)
    tv = pop["timer"] & (t >= pop["plug_in"]) & (t <= pop["plug_out"]) & (t < ev_start)
    inc += np.where(tv, pop["pev"], 0.0)
    inc += np.where(pop["batt"], c["batt_kw"], 0.0)
    return inc


def crit_fraction(case, c, pop, t, vv=True, lin=False):
    """critical acting fraction a*: every customer adds a x its own action increment; battery inverters
    lose reactive headroom in proportion to the share of them that charge"""
    inc = action_vector(c, pop, t)
    P0, Q, Qc0 = _snapshot(case, c, pop, t, 0.0)
    bus = pop["bus"]; n = case["n"]
    dP = np.bincount(bus, inc, n) / 1000
    S = c["batt_kw"] * 1.1
    lost = np.bincount(bus, pop["batt"] * (S - np.sqrt(S ** 2 - c["batt_kw"] ** 2)), n) / 1000
    if lin:
        qf0 = (lambda V: Qc0[None, :] * cpss.vv_curve(V)) if (vv and Qc0.any()) else None
        V, _ = grid.solve(case, P0, Q, qfun=qf0, tol=1e-8)
        m = V[0] - grid.V_MIN
        drop = case["R"] @ dP
        return float(np.min(np.where(drop > 0, m / np.where(drop > 0, drop, 1), np.inf)))

    def vmin(a):
        P = P0 + a * dP
        Qc = np.maximum(Qc0 - a * lost, 0)
        qf = (lambda V: Qc[None, :] * cpss.vv_curve(V)) if (vv and Qc.any()) else None
        V, _ = grid.solve(case, P, Q, qfun=qf, tol=1e-8)
        return V.min()
    if vmin(0) < grid.V_MIN:
        return 0.0
    lo, hi = 0.0, 1.0
    if vmin(hi) >= grid.V_MIN:
        return float("inf")
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if vmin(mid) >= grid.V_MIN else (lo, mid)
    return 0.5 * (lo + hi)

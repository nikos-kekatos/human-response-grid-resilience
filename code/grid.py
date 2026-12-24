#!/usr/bin/env python3
"""Physical layer: radial distribution feeder, fixed-point AC power flow in path-impedance form,
LinDistFlow sensitivities, branch currents, OLTC.

Feeder data: IEEE 33-bus Baran-Wu (pandapower case33bw).
The power flow is the same backward/forward sweep written as V = vs - Zp conj(S / V), where
Zp[b, c] is the impedance of the path shared by buses b and c. validate() compares it with
pandapower Newton-Raphson.
"""
import warnings

import numpy as np

warnings.filterwarnings("ignore")

V_MIN, V_MAX = 0.95, 1.05          # planning band (ANSI C84.1 Range A / EN 50160 style)
TAP_STEP, TAP_MAX = 0.00625, 16    # OLTC step and range


def load_case(name="case33bw"):
    import pandapower.networks as nw
    net = getattr(nw, name)()
    n = len(net.bus)
    vn_kv = float(net.bus.vn_kv.iloc[0])
    zbase = vn_kv ** 2 / 1.0
    parent = -np.ones(n, dtype=int)
    z = np.zeros(n, dtype=complex)
    for _, ln in net.line.iterrows():
        if not ln.in_service:
            continue
        f, t = int(ln.from_bus), int(ln.to_bus)
        parent[t] = f
        z[t] = (ln.r_ohm_per_km + 1j * ln.x_ohm_per_km) * ln.length_km / zbase
    slack = int(net.ext_grid.bus.iloc[0])
    assert parent[slack] == -1 and (parent >= 0).sum() == n - 1, "feeder must be radial"
    p0 = np.zeros(n); q0 = np.zeros(n)
    for _, ld in net.load.iterrows():
        p0[int(ld.bus)] += ld.p_mw; q0[int(ld.bus)] += ld.q_mvar
    # downstream incidence M[k, b] = 1 if bus b is at or below the branch feeding bus k
    M = np.zeros((n, n))
    for b in range(n):
        k = b
        while k != slack:
            M[k, b] = 1.0
            k = parent[k]
    Zp = M.T @ np.diag(z) @ M      # shared path impedance
    return dict(name=name, n=n, parent=parent, z=z, p0=p0, q0=q0, slack=slack, vn_kv=vn_kv,
                M=M, Zp=Zp, R=Zp.real, X=Zp.imag)


def solve(case, P, Q, vs=1.0, qfun=None, tol=1e-9, it_max=80, V0=None):
    """P, Q: (T, n) bus demand in MW / Mvar on a 1 MVA base. vs: scalar or (T,).
    qfun(V) -> (T, n) extra reactive demand from volt-var inverters (Mvar, + = absorbing).
    Returns |V| (T, n) and branch current magnitudes |J| (T, n) in pu (J[:, k] feeds bus k)."""
    P = np.atleast_2d(P); Q = np.atleast_2d(Q)
    T, n = P.shape
    vs = np.broadcast_to(np.asarray(vs, dtype=float), (T,))[:, None]
    V = np.ones((T, n), dtype=complex) * vs if V0 is None else np.array(V0, dtype=complex).reshape(T, n)
    Zt = case["Zp"].T
    for _ in range(it_max):
        Qt = Q if qfun is None else Q + qfun(np.abs(V))
        I = np.conj((P + 1j * Qt) / V)
        Vn = vs - I @ Zt
        if np.max(np.abs(Vn - V)) < tol:
            V = Vn; break
        V = 0.3 * V + 0.7 * Vn if qfun is not None else Vn   # damping when volt-var is active
    Qt = Q if qfun is None else Q + qfun(np.abs(V))
    I = np.conj((P + 1j * Qt) / V)
    J = I @ case["M"].T
    if V0 is not None:
        return np.abs(V), np.abs(J), V
    return np.abs(V), np.abs(J)


def validate(k=20, seed=0):
    import pandapower as pp
    import pandapower.networks as nw
    rng = np.random.default_rng(seed)
    case = load_case(); err = 0.0
    for _ in range(k):
        s = rng.uniform(0.2, 1.6, size=case["n"])
        net = nw.case33bw()
        for i, ld in net.load.iterrows():
            net.load.at[i, "p_mw"] *= s[int(ld.bus)]; net.load.at[i, "q_mvar"] *= s[int(ld.bus)]
        pp.runpp(net, numba=False, tolerance_mva=1e-10)
        v, _ = solve(case, case["p0"] * s, case["q0"] * s)
        err = max(err, float(np.max(np.abs(v[0] - net.res_bus.vm_pu.values))))
    return err


def lindistflow_dv(case, dP, dQ):
    """first-order voltage change (pu) for bus injections dP, dQ (MW, Mvar demand), V ~ 1"""
    return -(dP @ case["R"].T + dQ @ case["X"].T)


if __name__ == "__main__":
    print("max |V| difference vs pandapower NR over 20 random cases: %.2e pu" % validate())

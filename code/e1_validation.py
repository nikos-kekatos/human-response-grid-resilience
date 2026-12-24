#!/usr/bin/env python3
"""E1: abstraction accuracy. (a) critical increment kappa*: LinDistFlow vs AC power flow with volt-var;
(b) time to violation and violation probability: simulation vs mean-field prediction and the
Prop. 2 bounds, for four response-delay models (zero = instant-response assumption of prior work);
(c) population size N."""
import sys
import numpy as np
import analysis as A
import common
import cpss

R_GRID = [0.1, 0.2, 0.3, 0.4, 0.6, 0.8]
DELAYS = {"zero": (0.0, 0.0), "LN15": (15.0, 0.8), "LN30": (30.0, 0.8), "LN60": (60.0, 0.8)}
NRUN = 100


def mf_predict(case, c, kstar):
    S, K, Ki = A.kernel(case, c, [0], ds=1)
    pe = A.pi_eff(c); kb = A.mean_degree(case, c)
    out = {}
    for r in R_GRID:
        cc = dict(c, seed_reach=r)
        E = A.mf_exposure(cc, kb, pi_eff=pe)
        P = A.acting_power(E, S, K, pe); Pi = A.acting_power(E, S, Ki, pe)
        t0 = c["t0"]
        out[r] = dict(pred=A.first_cross(P, kstar, t0), lower=A.first_cross(Pi, kstar, t0),
                      upper=A.upper_bound(E, S, K, pe, kstar, t0), peak=float((P - kstar)[t0:].max()),
                      E_inf=float(E[-1]))
    return out


def main():
    case = common.case()
    res = {}
    # (b) delays x reach
    for N in ([2700] if len(sys.argv) < 2 else [int(x) for x in sys.argv[1:]]):
        cal = common.calibrate(cpss.cfg(N=N))
        base = common.apply_cal(cpss.cfg(N=N, msg="outage"), cal)
        pop = cpss.population(case, base, np.random.default_rng(0))
        Vbar = A.baseline(case, base, [3000, 3001, 3002, 3003, 3004, 3005])
        kstar = A.kappa_star(case, Vbar, pop["Nb"].astype(float))
        resN = dict(kstar=kstar.tolist(), s=cal["s"])
        for dn, (dm, dsg) in DELAYS.items():
            if N != 2700 and dn != "LN30":
                continue
            c = dict(base, d_med=dm, d_sig=dsg)
            mf = mf_predict(case, c, kstar)
            cfgs = [dict(c, seed_reach=r, seed=10000 + i, ret=["exposed"]) for r in R_GRID for i in range(NRUN)]
            out = common.runmany(cfgs)
            rows = []
            for j, r in enumerate(R_GRID):
                o = out[j * NRUN:(j + 1) * NRUN]
                k = sum(x["viol"] for x in o)
                tv = [x["t_v"] for x in o if x["viol"]]
                ex = np.mean([x["exposed"] for x in o])
                rows.append(dict(r=r, n=NRUN, k=k, p=common.wilson(k, NRUN),
                                 tv_med=float(np.median(tv)) if tv else None,
                                 tv_q=[float(np.quantile(tv, q)) for q in (0.1, 0.25, 0.75, 0.9)] if tv else None,
                                 tv_min=min(tv) if tv else None, tv_max=max(tv) if tv else None,
                                 exposed_sim=float(ex), acted_sim=float(np.mean([x["acted"] for x in o])),
                                 vmin_med=float(np.median([x["vmin"] for x in o])),
                                 mf=mf[r]))
                print(N, dn, r, k, rows[-1]["tv_med"], mf[r], flush=True)
            resN[dn] = rows
        res[str(N)] = resN
    # (a) kappa* accuracy at evening minutes (N = 2700)
    cal = common.calibrate(cpss.cfg())
    c = common.apply_cal(cpss.cfg(msg="outage"), cal)
    tl = [cpss.hm(h, m) for h in (17, 18, 19, 20, 21, 22) for m in (0, 30)]
    lin, bfs, bfs_novv = [], [], []
    for t in tl:
        l, b, bn = [], [], []
        for sd in (3100, 3101, 3102, 3103):
            cc = dict(c, seed=sd)
            pop = cpss.population(case, cc, np.random.default_rng(sd))
            l.append(A.kappa_star_lin_snapshot(case, cc, pop, t))
            b.append(A._bisect_inc(case, cc, pop, t, vv=True))
            bn.append(A._bisect_inc(case, cc, pop, t, vv=False))
        lin.append(float(np.mean(l))); bfs.append(float(np.mean(b))); bfs_novv.append(float(np.mean(bn)))
    res["kappa_acc"] = dict(t=tl, lin=lin, ac_vv=bfs, ac_novv=bfs_novv)
    print(res["kappa_acc"])
    tag = "_".join(sys.argv[1:]) or "main"
    common.save("e1_%s.json" % tag, res)


if __name__ == "__main__":
    main()

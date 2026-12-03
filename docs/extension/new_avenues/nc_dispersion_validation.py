"""
NC registrant-turnout validation of the dispersion route (DISP_gpt_proposal §§3-6) and of
M-SHARP's Theta_I, under pooled LCE (M0), 2x2: group 1 = Black (race_code B), group 0 = rest.
Population plug-in: the precincts ARE the population (no sampling, no CI).
Usage: python3 -I nc_dispersion_validation.py RAW_DIR OUT_DIR   (RAW_DIR: unzipped ncvoter/ncvhis{ID}.txt)
Prep (cached to OUT_DIR/precincts.csv): registrants in the current snapshot (status A/I/S) whose
registr_dt <= the election's registration deadline, current precinct; turnout = vote record in ncvhis.
"""
import sys, os, numpy as np, pandas as pd
from scipy.optimize import linprog, minimize

RAW, OUT = sys.argv[1], sys.argv[2]
COUNTIES = [26, 32, 34, 41, 60, 92]   # Cumberland Durham Forsyth Guilford Mecklenburg Wake
EL = {"2020": ("11/03/2020", "2020-10-09"), "2024": ("11/05/2024", "2024-10-11")}
MIN_N, KG = 200, 2001

def prep():
    f = os.path.join(OUT, "precincts.csv")
    if os.path.exists(f): return pd.read_csv(f, dtype={"pid": str, "el": str})
    rows = []
    for c in COUNTIES:
        v = pd.read_csv(f"{RAW}/ncvoter{c}.txt", sep="\t", dtype=str, encoding="latin-1",
                        usecols=["ncid", "status_cd", "registr_dt", "race_code", "precinct_abbrv"])
        v = v[v.status_cd.isin(["A", "I", "S"]) & v.precinct_abbrv.notna()].copy()
        v["rd"] = pd.to_datetime(v.registr_dt, format="%m/%d/%Y", errors="coerce")
        h = pd.read_csv(f"{RAW}/ncvhis{c}.txt", sep="\t", dtype=str, encoding="latin-1",
                        usecols=["ncid", "election_lbl"])
        for e, (lbl, dl) in EL.items():
            p = v[v.rd <= dl].copy()
            p["vote"] = p.ncid.isin(set(h.ncid[h.election_lbl == lbl])).astype(int)
            p["b"] = (p.race_code == "B").astype(int); p["vb"] = p.vote * p.b
            g = p.groupby("precinct_abbrv").agg(N=("vote", "size"), N1=("b", "sum"), V=("vote", "sum"), V1=("vb", "sum"))
            g["pid"], g["el"] = str(c) + "_" + g.index, e
            rows.append(g.reset_index(drop=True))
        print("county", c, "registrants(2024 pop)", int((v.rd <= EL["2024"][1]).sum()), "status counts",
              dict(v.status_cd.value_counts()))
    d = pd.concat(rows); d.to_csv(f, index=False); return d

def units(d, e, rev=False):
    s = d[(d.el == e) & (d.N >= MIN_N)].copy()
    if rev: s["N1"], s["V1"] = s.N - s.N1, s.V - s.V1
    s = s[(s.N1 > 0) & (s.N1 < s.N)]       # interior compositions only (2x2 tomography)
    X, N, T = s.N1 / s.N, s.N.astype(float), s.V / s.N
    W1, W0 = s.V1 / s.N1, (s.V - s.V1) / (s.N - s.N1)
    return dict(pid=s.pid.values, X=X.values, N=N.values, T=T.values, W1=W1.values, W0=W0.values)

def lu(X, T): return np.maximum(0, (T + X - 1) / X), np.minimum(1, T / X)

def qfit(u):                               # N-weighted quadratic E[T|X] = Q11 x^2 + 2Q12 x(1-x) + Q22 (1-x)^2
    X, N, T = u["X"], u["N"], u["T"]
    A = np.c_[X**2, 2 * X * (1 - X), (1 - X)**2] * np.sqrt(N)[:, None]
    return np.linalg.lstsq(A, T * np.sqrt(N), rcond=None)[0]

m1 = lambda Q, x, k: Q[0] * x + (Q[1] + k) * (1 - x)
m0 = lambda Q, x, k: (Q[1] - k) * x + Q[2] * (1 - x)

def theta_O(Q, X):
    lo, hi = -1.0, 1.0
    for x in (X.min(), X.max()):          # m1 = a1 + k(1-x) in [0,1];  m0 = a0 - k x in [0,1]
        a1, a0 = m1(Q, x, 0), m0(Q, x, 0)
        lo, hi = max(lo, -a1 / (1 - x), (a0 - 1) / x), min(hi, (1 - a1) / (1 - x), a0 / x)
    return lo, hi

def bins(u, nb, by_n=False):
    w = u["N"] * u["X"]; o = np.argsort(u["X"]); cw = np.cumsum(w[o]) / w.sum()
    b = np.empty(len(w), int); b[o] = np.minimum((cw * nb - 1e-12).astype(int), nb - 1)
    if by_n:                              # split each X bin at its median N
        b = 2 * b + np.array([u["N"][i] > np.median(u["N"][b == j]) for i, j in zip(range(len(b)), b)], int)
    return b

def targets(u, Q, k):
    X, N = u["X"], u["N"]; k = np.atleast_1d(k)[:, None]
    B1 = (N * X * m1(Q, X, k)).sum(1) / (N * X).sum()
    B0 = (N * (1 - X) * m0(Q, X, k)).sum(1) / (N * (1 - X)).sum()
    return B1, B1 - B0

def truth(u):
    X, N = u["X"], u["N"]
    B1 = (N * X * u["W1"]).sum() / (N * X).sum(); B0 = (N * (1 - X) * u["W0"]).sum() / (N * (1 - X)).sum()
    return B1, B1 - B0

def theta_I(u, Q, b, O, g0=False):        # binned E[L|bin] <= E[m1(X;k)|bin] <= E[U|bin], weights N X
    L, U = lu(u["X"], u["T"]); w = u["N"] * u["X"]; lo, hi = O
    if g0:                                # + group-0 rows: E[L0|bin] <= E[m0] = E[a0] - k E[x] <= E[U0], weights N(1-X)
        L0, U0 = lu(1 - u["X"], u["T"]); w0 = u["N"] * (1 - u["X"])
        for j in np.unique(b):
            i = b == j; sw = w0[i].sum(); a = (w0[i] * m0(Q, u["X"][i], 0)).sum() / sw; s = (w0[i] * u["X"][i]).sum() / sw
            lo, hi = max(lo, (a - (w0[i] * U0[i]).sum() / sw) / s), min(hi, (a - (w0[i] * L0[i]).sum() / sw) / s)
    for j in np.unique(b):
        i = b == j; sw = w[i].sum(); a = (w[i] * m1(Q, u["X"][i], 0)).sum() / sw
        s = (w[i] * (1 - u["X"][i])).sum() / sw
        lo, hi = max(lo, ((w[i] * L[i]).sum() / sw - a) / s), min(hi, ((w[i] * U[i]).sum() / sw - a) / s)
    return lo, hi

def Fbin(u, Q, b, ks):
    """Min required E[(W1-m1(X;k))^2 | bin] (clip-to-shifted-mean witness), per bin and k; weights N X."""
    L, U = lu(u["X"], u["T"]); w = u["N"] * u["X"]; out = {}
    for j in np.unique(b):
        i = b == j; M = m1(Q, u["X"][i], ks[:, None]); ww = w[i] / w[i].sum()
        lo, hi = np.full(len(ks), -1.0), np.full(len(ks), 1.0)
        for _ in range(60):
            a = (lo + hi) / 2; z = np.clip(M + a[:, None], L[i], U[i])
            g = ((z - M) * ww).sum(1) > 0; hi = np.where(g, a, hi); lo = np.where(g, lo, a)
        z = np.clip(M + hi[:, None], L[i], U[i]); F = (((z - M)**2) * ww).sum(1)
        F[np.abs(((z - M) * ww).sum(1)) > 1e-7] = np.inf
        out[j] = F
    return out

def ptLB(u, Q, ks):                       # weighted mean of dist(m1(X_i;k), [L_i,U_i])^2
    L, U = lu(u["X"], u["T"]); w = u["N"] * u["X"]; M = m1(Q, u["X"], ks[:, None])
    return ((np.maximum(0, L - M) + np.maximum(0, M - U))**2 * w).sum(1) / w.sum()

def resid_sd(u, b, W="W1"):               # within-bin weighted linear-in-x residual SD (truth)
    w = u["N"] * (u["X"] if W == "W1" else 1 - u["X"]); res = {}
    for j in np.unique(b):
        i = b == j; A = np.c_[np.ones(i.sum()), u["X"][i]] * np.sqrt(w[i])[:, None]
        c = np.linalg.lstsq(A, u[W][i] * np.sqrt(w[i]), rcond=None)[0]
        r = u[W][i] - c[0] - c[1] * u["X"][i]; mb = (w[i] * u[W][i]).sum() / w[i].sum()
        res[j] = (np.sqrt((w[i] * r**2).sum() / w[i].sum()), mb, w[i].sum())
    return res

def interval(ks, ok):
    return (ks[ok].min(), ks[ok].max()) if ok.any() else (np.nan, np.nan)

def sigma_test(u, Q, b, Sig, ks):
    """GPT §6.2 per bin (bin treated as one cell at its mean x): Z_m nonempty and Jensen-QP <= q <= chord-LP."""
    L, U = lu(u["X"], u["T"]); w = u["N"] * u["X"]; ok = np.ones(len(ks), bool)
    for j in np.unique(b):
        i = b == j; ww = w[i] / w[i].sum(); x = (ww * u["X"][i]).sum(); t = u["T"][i]
        d = t - (ww * t).sum(); s11, s10 = Sig[j][0, 0], Sig[j][0, 1]; cT = x * s11 + (1 - x) * s10
        Aeq = np.vstack([ww, ww * d]); bnd = list(zip(L[i], U[i]))
        for kk, k in enumerate(ks):
            if not ok[kk]: continue
            m = (ww * m1(Q, u["X"][i], k)).sum(); q = m * m + s11
            up = linprog(-(ww * (L[i] + U[i])), A_eq=Aeq, b_eq=[m, cT], bounds=bnd, method="highs")
            if up.status != 0: ok[kk] = False; continue
            upper = -up.fun - (ww * L[i] * U[i]).sum()
            def negdual(p):               # dual of min E z^2 s.t. E z = m, E d z = cT, L<=z<=U
                zz = np.clip(p[0] + p[1] * d, L[i], U[i]); c = p[0] + p[1] * d
                return -((ww * (zz * zz - 2 * c * zz)).sum() + 2 * p[0] * m + 2 * p[1] * cT)
            lower = -minimize(negdual, [m, 0.0], method="Nelder-Mead",
                              options=dict(xatol=1e-10, fatol=1e-12, maxiter=4000)).fun
            ok[kk] = lower <= q + 1e-9 and q <= upper + 1e-9
    return ok

def objB(u, Q, b, k):
    """Outer bounds on Var(W1), Var(W0), Cov(W1,W0) per bin at kappa=k (bin as one cell, mean x)."""
    L, U = lu(u["X"], u["T"]); w = u["N"] * u["X"]; out = {}
    for j in np.unique(b):
        i = b == j; ww = w[i] / w[i].sum(); x = (ww * u["X"][i]).sum(); t = u["T"][i]
        d = t - (ww * t).sum(); VT = (ww * d * d).sum(); m = (ww * m1(Q, u["X"][i], k)).sum()
        Aeq, bnd = ww[None, :], list(zip(L[i], U[i]))
        lp = lambda c: linprog(c, A_eq=Aeq, b_eq=[m], bounds=bnd, method="highs")
        r = lp(-(ww * (L[i] + U[i])))
        if r.status != 0: out[j] = None; continue
        Vmax = -r.fun - (ww * L[i] * U[i]).sum() - m * m
        lo, hi = -2.0, 2.0
        for _ in range(60):
            a = (lo + hi) / 2; g = (ww * np.clip(a, L[i], U[i])).sum() > m; hi, lo = (a, lo) if g else (hi, a)
        Vmin = (ww * (np.clip(hi, L[i], U[i]) - m)**2).sum()
        Cmin, Cmax = lp(ww * d).fun, -lp(-(ww * d)).fun
        V0 = [(VT - 2 * x * C + x * x * V) / (1 - x)**2 for V in (Vmin, Vmax) for C in (Cmin, Cmax)]
        C10 = [(C - x * V) / (1 - x) for V in (Vmin, Vmax) for C in (Cmin, Cmax)]
        out[j] = ((max(Vmin, 0), Vmax), (max(min(V0), 0), max(V0)), (min(C10), max(C10)))
    return out

def cov_truth(u, b):
    w = u["N"] * u["X"]; out = {}
    for j in np.unique(b):
        i = b == j; ww = w[i] / w[i].sum()
        a, c = u["W1"][i] - (ww * u["W1"][i]).sum(), u["W0"][i] - (ww * u["W0"][i]).sum()
        out[j] = np.array([[(ww * a * a).sum(), (ww * a * c).sum()], [(ww * a * c).sum(), (ww * c * c).sum()]])
    return out

def run(d, rev=False, full=True):
    tag = "REVERSE (group 1 = non-Black)" if rev else "MAIN (group 1 = Black)"
    u20, u24 = units(d, "2020", rev), units(d, "2024", rev)
    print(f"\n######## {tag}: units 2020={len(u20['X'])} 2024={len(u24['X'])}")
    u = u24; Q = qfit(u); O = theta_O(Q, u["X"]); B1t, Gt = truth(u)
    r = (u["N"] * u["X"] * (1 - u["X"])).sum() / (u["N"] * u["X"]).sum()
    ks = np.linspace(O[0], O[1], KG); B1k, Gk = targets(u, Q, ks)
    kB1 = ks[np.argmin(abs(B1k - B1t))]; kG = ks[np.argmin(abs(Gk - Gt))]
    # true implied kappa from linear fits of the true rates (LCE: m1(0)=Q12+k, m0(1)=Q12-k)
    X, N = u["X"], u["N"]
    f1 = np.polyfit(X, u["W1"], 1, w=np.sqrt(N * X)); f0 = np.polyfit(X, u["W0"], 1, w=np.sqrt(N * (1 - X)))
    ktrue = (np.polyval(f1, 0) - np.polyval(f0, 1)) / 2
    print(f"Q={np.round(Q,4)} truthQ=({np.polyval(f1,1):.4f},{(np.polyval(f1,0)+np.polyval(f0,1))/2:.4f},"
          f"{np.polyval(f0,0):.4f}) r={r:.4f} X-hull=[{X.min():.3f},{X.max():.3f}]")
    print(f"TRUTH 2024: B1={B1t:.4f} gap={Gt:.4f}; k_true(lin fits)={ktrue:.4f} k_B1={kB1:.4f} k_gap={kG:.4f}")
    b10 = bins(u, 10)
    for nm, W in (("W1", "W1"), ("W0", "W0")):
        sd = resid_sd(u, b10, W); xb = [np.average(X[b10 == j]) for j in range(10)]
        w_ = N * (X if W == "W1" else 1 - X); dev = []
        for j in range(10):
            i = b10 == j; dev.append(np.average(u[W][i], weights=w_[i]) - np.polyval(f1 if W == "W1" else f0, xb[j]))
        print(f"  nonlinearity {nm}: 10-bin mean minus linear fit, max|dev|={np.max(np.abs(dev)):.4f}")
    def rep(name, k0, k1):
        b = targets(u, Q, np.array([k0, k1]))
        cv = lambda v, tt: "Y" if min(v) - 1e-9 <= tt <= max(v) + 1e-9 else "N"
        print(f"  {name:34s} k=[{k0:.4f},{k1:.4f}] B1=[{min(b[0]):.4f},{max(b[0]):.4f}] w={abs(b[0][1]-b[0][0]):.4f}"
              f" cov={cv(b[0],B1t)} | gap=[{min(b[1]):.4f},{max(b[1]):.4f}] w={abs(b[1][1]-b[1][0]):.4f} cov={cv(b[1],Gt)}"
              f" | k_true in: {'Y' if k0 <= ktrue <= k1 else 'N'}")
    print("RUNGS (2024, plug-in):"); rep("1 Theta_O", *O)
    TI = {}
    for nb, byn in ((5, 0), (10, 0), (20, 0), (5, 1), (10, 1)):
        bb = bins(u, nb, byn); TI[(nb, byn)] = theta_I(u, Q, bb, O)
        rep(f"2 Theta_I bins X{nb}{'xN2' if byn else ''}", *TI[(nb, byn)])
        rep(f"2 +grp0 rows X{nb}{'xN2' if byn else ''}", *theta_I(u, Q, bb, O, True))
    if not full: return
    # common-intersection + per-precinct share at Theta_I(10) endpoints
    L, U = lu(X, u["T"]); TI10 = TI[(10, 0)]
    for k in TI10:
        inside = [((N*X)[b10 == j] @ m1(Q, X[b10 == j], k) / (N*X)[b10 == j].sum() >= L[b10 == j].max() - 1e-12) and
                  ((N*X)[b10 == j] @ m1(Q, X[b10 == j], k) / (N*X)[b10 == j].sum() <= U[b10 == j].min() + 1e-12)
                  for j in range(10)]
        pp = np.average((m1(Q, X, k) >= L) & (m1(Q, X, k) <= U), weights=N * X)
        print(f"  common-intersection at k={k:.4f}: bins inside [maxL,minU] {sum(inside)}/10; "
              f"precinct share (NX-wt) with m1 in [L_i,U_i] = {pp:.3f}")
    # rung 3: caps from 2020 truth within the same (2024-defined X quantile) bins
    edges = [X[b10 == j].max() for j in range(9)]
    b20 = np.searchsorted(edges, u20["X"], side="left")
    sd20, sd24 = resid_sd(u20, b20), resid_sd(u, b10)
    print("  bin: x_mid | SD20 SD24 (resid W1|X) | rel SD20 SD24 (/sqrt(m(1-m)))")
    for j in range(10):
        rel = lambda s: s[0] / np.sqrt(s[1] * (1 - s[1]))
        print(f"   {j}: {np.median(X[b10==j]):.3f} | {sd20[j][0]:.4f} {sd24[j][0]:.4f} | {rel(sd20[j]):.4f} {rel(sd24[j]):.4f}")
    kI = np.linspace(TI10[0], TI10[1], 801); F = Fbin(u, Q, b10, kI)
    om = np.array([sd24[j][2] for j in range(10)]); om = om / om.sum()
    S1 = np.sqrt(np.max(np.vstack([F[j] for j in range(10)]), 0))
    RMS = np.sqrt(sum(om[j] * F[j] for j in range(10)))
    cap_u = max(sd20[j][0] for j in range(10)); cap_r = np.sqrt(sum(om[j] * sd20[j][0]**2 for j in range(10)))
    print(f"  caps from 2020: uniform={cap_u:.4f}  RMS budget={cap_r:.4f};  2024 truth: max={max(sd24[j][0] for j in range(10)):.4f}"
          f" RMS={np.sqrt(sum(om[j]*sd24[j][0]**2 for j in range(10))):.4f}")
    print(f"  S1 curve: s_min={S1.min():.4f} at k={kI[S1.argmin()]:.4f}, s_all={max(S1[0],S1[-1]):.4f};"
          f" RMS curve: min={RMS.min():.4f}, at ends={RMS[0]:.4f},{RMS[-1]:.4f}")
    rep("3a uniform SD cap (2020 max)", *interval(kI, S1 <= cap_u))
    rep("3b RMS budget (2020, NX-wt)", *interval(kI, RMS <= cap_r))
    rep("3c oracle uniform cap (2024 max)", *interval(kI, S1 <= max(sd24[j][0] for j in range(10))))
    # per-precinct LB vs binned RMS curve, and validity at k_true
    LB = np.sqrt(ptLB(u, Q, kI))
    realized = lambda k: np.sqrt(np.average((u["W1"] - m1(Q, X, k))**2, weights=N * X))
    print(f"  per-precinct RMS LB: min={LB.min():.4f} ends={LB[0]:.4f},{LB[-1]:.4f}; LB<=binned RMS everywhere:"
          f" {bool(np.all(LB <= RMS + 1e-9))}; at k_true LB={np.sqrt(ptLB(u,Q,np.array([ktrue])))[0]:.4f}"
          f" <= realized RMS about m1(X;k_true)={realized(ktrue):.4f}")
    print(f"  LB-implied sets: RMS<=cap_r -> k in {np.round(interval(kI, LB <= cap_r),4)}; "
          f"binned -> {np.round(interval(kI, RMS <= cap_r),4)}")
    for j in (0, 4, 9):
        print(f"   bin {j} curve sqrtF at k = lo/mid/hi: {np.sqrt(F[j][[0,400,800]]).round(4)}")
    # rung 4: specified Sigma by bin from 2020 truth, GPT §6.2, 5 bins, coarse grid
    b5 = bins(u, 5); e5 = [X[b5 == j].max() for j in range(4)]; b5_20 = np.searchsorted(e5, u20["X"], side="left")
    S20, S24 = cov_truth(u20, b5_20), cov_truth(u, b5); kc = np.linspace(TI[(5, 0)][0], TI[(5, 0)][1], 81)
    for nm, S in (("4 Sigma by bin (2020)", S20), ("4' Sigma by bin (2024 oracle)", S24),
                  ("4'' common Sigma (2020)", {j: sum(S20[i] for i in S20) / 5 for j in range(5)})):
        rep(nm, *interval(kc, sigma_test(u, Q, b5, S, kc)))
    print("  Sigma20 vs Sigma24 by bin (s11, s10, s00):")
    for j in range(5): print(f"   {j}: {np.round(S20[j][[0,0,1],[0,1,1]],4)}  {np.round(S24[j][[0,0,1],[0,1,1]],4)}")
    # objective B at Theta_I(5) ends and k_true
    print("  Objective B (5 bins; outer bounds Var1, Var0, Cov10 vs truth):")
    for k in (TI[(5, 0)][0], ktrue, TI[(5, 0)][1]):
        ob = objB(u, Q, b5, k); hits = []
        for j in range(5):
            if ob[j] is None: hits.append("infeas"); continue
            tv = (S24[j][0, 0], S24[j][1, 1], S24[j][0, 1])
            hits.append("".join("Y" if lo - 1e-9 <= t <= hi + 1e-9 else "N" for (lo, hi), t in zip(ob[j], tv)))
        print(f"   k={k:.4f}: per-bin (Var1,Var0,Cov) truth inside: {hits}; bin2 bounds "
              f"{[tuple(np.round(z,4)) for z in ob[2]] if ob[2] else None} truth {np.round(S24[2][[0,1,0],[0,1,1]],4)}")
    # LCE check on 2020 too, and transfer of Theta_I
    Q20 = qfit(u20); O20 = theta_O(Q20, u20["X"]); f1 = np.polyfit(u20["X"], u20["W1"], 1, w=np.sqrt(u20["N"]*u20["X"]))
    f0 = np.polyfit(u20["X"], u20["W0"], 1, w=np.sqrt(u20["N"]*(1-u20["X"])))
    print(f"  2020: Theta_O k=[{O20[0]:.4f},{O20[1]:.4f}], k_true={(np.polyval(f1,0)-np.polyval(f0,1))/2:.4f}")

if __name__ == "__main__":
    d = prep()
    run(d); run(d, rev=True, full=False)
    for e in ("2020", "2024"):
        u = units(d, e); pd.DataFrame(dict(x=u["X"], t=u["T"], n=u["N"])).to_csv(os.path.join(OUT, f"units{e}.csv"), index=False)

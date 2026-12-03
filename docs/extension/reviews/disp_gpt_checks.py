"""Checks for DISP_gpt_proposal.md (sections 2-7). Run: python3 -I disp_gpt_checks.py"""
import itertools, numpy as np
from scipy.optimize import minimize, linprog, brentq
rng = np.random.default_rng(1)
Lf = lambda t, x: np.maximum(0, (t + x - 1) / x)
Uf = lambda t, x: np.minimum(1, t / x)
ok = []
def chk(name, cond, info=""):
    ok.append(bool(cond)); print(("PASS " if cond else "FAIL ") + name, info)

def clipF(t, p, x, m):  # Sec 3: min variance of W1 with mean m by clipping
    L, U = Lf(t, x), Uf(t, x)
    g = lambda a: p @ np.clip(a, L, U) - m
    a = brentq(g, -1, 2) if g(-1) < 0 < g(2) else (0.0 if abs(g(0)) < 1e-12 else 1.0)
    w = np.clip(a, L, U); return p @ (w - m) ** 2, w, a

def qp(t, p, x, m, cap0=None):  # brute force: min Var1 (or min max(Var1,Var0))
    L, U = Lf(t, x), Uf(t, x); tau = p @ t; m0 = (tau - x * m) / (1 - x)
    v1 = lambda w: p @ (w - m) ** 2
    v0 = lambda w: p @ ((t - x * w) / (1 - x) - m0) ** 2
    cons = [{'type': 'eq', 'fun': lambda w: p @ w - m}]
    f = v1 if cap0 is None else (lambda w: max(v1(w), v0(w)))
    best = min((minimize(f, np.clip(rng.uniform(L, U), L, U), bounds=list(zip(L, U)),
                         constraints=cons, method='SLSQP', options={'ftol': 1e-13, 'maxiter': 500})
                for _ in range(8)), key=lambda r: r.fun)
    return best.fun, best.x

# ---- Sec 4 table ----
x = .5; t4 = np.array([.1, .3, .7, .9]); p4 = np.full(4, .25)
X = np.array([.25, .5, .75]); r = np.mean(X * (1 - X)) / np.mean(X)
chk("r = 5/12", abs(r - 5 / 12) < 1e-12)
kO = min(1 / .75, 1 / .75) * .5  # m1(.25)=.5+.75k in [0,1], m0(.75)=.5-.75k in [0,1]
chk("Theta_O kappa=[-2/3,2/3], B1=[.2222,.7778]", abs(kO - 2 / 3) < 1e-12, (.5 - r * kO, .5 + r * kO))
EL, EU = p4 @ Lf(t4, x), p4 @ Uf(t4, x); kI = (EU - .5) / .5
chk("Theta_I kappa=[-.4,.4], B1=[.3333,.6667]", abs(EL - .3) < 1e-12 and abs(kI - .4) < 1e-12, (.5 - r * kI, .5 + r * kI))
# nonneg covariance: monotone witness at every kappa in Theta_I, all three compositions
covmin = 1
for k in np.linspace(-.4, .4, 81):
    for xx, tt, pp in [(.25, np.array([.5]), np.ones(1)), (.5, t4, p4), (.75, np.array([.5]), np.ones(1))]:
        L, U = Lf(tt, xx), Uf(tt, xx); m = .5 + (1 - xx) * k
        q = 0 if pp @ (U - L) == 0 else (m - pp @ L) / (pp @ (U - L)); W1 = (1 - q) * L + q * U
        W0 = (tt - xx * W1) / (1 - xx); covmin = min(covmin, pp @ ((W1 - pp @ W1) * (W0 - pp @ W0)))
        assert abs(pp @ W1 - m) < 1e-12 and W0.min() >= -1e-12 and W0.max() <= 1 + 1e-12
chk("nonneg-cov row: witness Cov>=0 on all of Theta_I", covmin >= -1e-14, covmin)
for m in np.linspace(.3, .4, 6):
    F, w, a = clipF(t4, p4, x, m)
    chk(f"F({m:.2f})=(m-.6)^2+.02 and = QP", abs(F - ((m - .6) ** 2 + .02)) < 1e-12 and abs(F - qp(t4, p4, x, m)[0]) < 1e-7)
mlo = brentq(lambda m: clipF(t4, p4, x, m)[0] - .0625, .3, .5); klo = 2 * (mlo - .5)
chk("SD1<=.25: m=.393845, kappa=-.2123, B1 lo=.4115, reduction 46.9%",
    abs(mlo - (.6 - np.sqrt(.0425))) < 1e-9, (mlo, klo, .5 + r * klo, .5 - r * klo, 1 - abs(klo) / .4))
chk("s_min=sqrt(.045), s_all=sqrt(.11)", abs(clipF(t4, p4, x, .5)[0] - .045) < 1e-12 and abs(clipF(t4, p4, x, .3)[0] - .11) < 1e-12)
sdT = np.sqrt(p4 @ (t4 - .5) ** 2)
chk("both SD<=.25 empty: SD(T|.5)=.3162 > .25", sdT > .25, sdT)
def J(tt, pp, xx, m, p):  # Sec 5 clipped weighted problem
    L, U = Lf(tt, xx), Uf(tt, xx); tau = pp @ tt; R = tt - tau; m0 = (tau - xx * m) / (1 - xx)
    b = (1 - p) * xx / (p * (1 - xx) ** 2 + (1 - p) * xx ** 2)
    g = lambda a: pp @ np.clip(b * R + a, L - m, U - m)
    a = brentq(g, -3, 3); u = np.clip(b * R + a, L - m, U - m); u0 = (R - xx * u) / (1 - xx)
    return pp @ (p * u ** 2 + (1 - p) * u0 ** 2), pp @ u ** 2, pp @ u0 ** 2, pp @ (u * u0)
ps = np.linspace(0, 1, 2001)
mm = max(J(t4, p4, x, .5, p)[0] for p in ps)
chk("Sec5 at kappa=0: min common SD cap = sqrt(max_p J_p) = .3162 > .25 (joint row empty)", abs(mm - .1) < 1e-9, np.sqrt(mm))
# ---- Sec 5 vs brute force + minimax strengthening, random laws ----
worst = 0; covs = []
for it in range(6):
    n = 5; tt = np.sort(rng.uniform(0, 1, n)); pp = rng.dirichlet(np.ones(n)); xx = rng.uniform(.2, .8)
    m = rng.uniform(pp @ Lf(tt, xx), pp @ Uf(tt, xx))
    vals = [J(tt, pp, xx, m, p) for p in ps]; i = int(np.argmax([v[0] for v in vals]))
    bf = qp(tt, pp, xx, m, cap0=True)[0]; worst = max(worst, abs(vals[i][0] - bf))
    covs.append(vals[i][3]); F1 = clipF(tt, pp, xx, m)[0]
    assert F1 <= qp(tt, pp, xx, m)[0] + 1e-7
chk("Sec5 max_p J_p = brute-force min max(Var1,Var0) (6 random laws)", worst < 1e-5, worst)
chk("Sec5 minimax selection has Cov>=0", min(covs) >= -1e-12, min(covs))
# ---- Sec 7 shifted-score row (2) equals F at f=w_a-m, b=a-m; valid for random f,b ----
viol = 0
for it in range(200):
    n = 6; tt = rng.uniform(0, 1, n); pp = rng.dirichlet(np.ones(n)); xx = rng.uniform(.1, .9)
    L, U = Lf(tt, xx), Uf(tt, xx); m = rng.uniform(pp @ L, pp @ U); F, w, a = clipF(tt, pp, xx, m)
    row = lambda f, b: pp @ (2 * np.where(f - b > 0, (f - b) * L, (f - b) * U) - 2 * (f - b) * m - f ** 2)
    assert abs(row(w - m, a - m) - F) < 1e-10
    viol = max(viol, row(rng.normal(0, .3, n), rng.normal(0, .3)) - F)
chk("Sec7 row(2) exact at anchor and <= F otherwise (200 laws)", viol <= 1e-12, viol)
# ---- Sec 6.3 bracket: exact Sec 6.2 test at each composition ----
S11, S10 = .0076, .0075
def law(xx):
    d = {}
    for e in [.1, -.1]: d[round(.5 + e, 10)] = d.get(round(.5 + e, 10), 0) + 3 / 8
    for e1, e0 in itertools.product([.02, -.02], repeat=2):
        tv = round(.5 + xx * e1 + (1 - xx) * e0, 10); d[tv] = d.get(tv, 0) + 1 / 16
    return np.array(list(d)), np.array(list(d.values()))
def feas(k):
    for xx in X:
        tt, pp = law(xx); L, U = Lf(tt, xx), Uf(tt, xx); R = tt - .5
        m = .5 + (1 - xx) * k; cT = xx * S11 + (1 - xx) * S10; q = m * m + S11
        Aeq = np.vstack([pp, pp * R]); beq = [m, cT]; bnd = list(zip(L, U))
        hi = linprog(-(pp * (L + U)), A_eq=Aeq, b_eq=beq, bounds=bnd)
        if hi.status != 0: return False
        if -hi.fun - pp @ (L * U) < q - 1e-12: return False
        lo = minimize(lambda z: pp @ z ** 2, hi.x, bounds=bnd, method='SLSQP',
                      constraints=[{'type': 'eq', 'fun': lambda z: Aeq @ z - beq}], options={'ftol': 1e-15})
        if lo.fun > q + 1e-12: return False
    return True
chk("Sec6.3 variance(T|x) check: x'Sigma x", all(abs(law(xx)[1] @ (law(xx)[0] - .5) ** 2 -
    (xx * xx * S11 + 2 * xx * (1 - xx) * S10 + (1 - xx) ** 2 * S11)) < 1e-12 for xx in X))
chk("Sec6.3 kappa=8/15 feasible, 2/3 infeasible", feas(8 / 15 - 1e-9) and not feas(2 / 3 - 1e-6))
lo_, hi_ = 8 / 15, 2 / 3
for _ in range(40):
    mid = (lo_ + hi_) / 2; lo_, hi_ = (mid, hi_) if feas(mid) else (lo_, mid)
chk("Sec6.3 exact half-width within [.53333,.55159]", 8 / 15 - 1e-9 <= lo_ <= .55160, (lo_, 1 - lo_ / (2 / 3)))
# ---- integer counterexample to Sec 2 (M-COUNT): two units, N1=N0=1, one vote each ----
alloc = [(a, b) for a in [(1, 0), (0, 1)] for b in [(1, 0), (0, 1)]]
res = {}
for (u, w) in alloc:
    W1 = np.array([u[0], w[0]], float); W0 = np.array([u[1], w[1]], float)
    res[W1.mean()] = max(res.get(W1.mean(), -9), np.mean((W1 - W1.mean()) * (W0 - W0.mean())))
chk("integer: m1=.5 needs Cov=-.25 (continuous: Cov=0 at W=(.5,.5))", res[.5] == -.25 and res[0] == 0 and res[1] == 0, res)
# ==== Round 2 (GPT DISP_gpt_round2.md) ====
from fractions import Fraction as Fr
# (A) one-group cap can bind below SD(T|x): x=.25, T in {.2,.8} equally likely
tA, pA = np.array([.2, .8]), np.array([.5, .5])
chk("A: DD intervals [0,.8],[.2,1]; mean bounds [.1,.9]; SD(T)=.30",
    np.allclose(Lf(tA, .25), [0, .2]) and np.allclose(Uf(tA, .25), [.8, 1]) and abs(np.sqrt(pA @ (tA - .5) ** 2) - .3) < 1e-12)
rowsA = []
for s in [0, .025, .05, .10]:
    lo = brentq(lambda m: np.sqrt(clipF(tA, pA, .25, m)[0]) - s - 1e-15, .1, .5) if s < .1 else .1
    rowsA.append((s, round(lo, 6), round(1 - lo, 6), round(1 - (1 - 2 * lo) / .8, 4)))
chk("A table: lo=.2-s, width reduction 25/18.75/12.5/0%",
    [r_[1] for r_ in rowsA] == [.2, .175, .15, .1] and [r_[3] for r_ in rowsA] == [.25, .1875, .125, 0], rowsA)
# common cap: at least SD(T)/1 = .30 > s_all=.10, so a common cap never binds here (sec 5)
chk("A: common cap min = .30 >= s_all, so common cap gives no gain",
    abs(np.sqrt(max(J(tA, pA, .25, .5, p)[0] for p in ps)) - .3) < 1e-6)
# (B) common intersection: F=0 iff m in [max L, min U]
okB = True
for it in range(200):
    n = 4; tt = rng.uniform(0, 1, n); pp = rng.dirichlet(np.ones(n)); xx = rng.uniform(.05, .95)
    L, U = Lf(tt, xx), Uf(tt, xx); m = rng.uniform(pp @ L, pp @ U)
    okB &= (clipF(tt, pp, xx, m)[0] < 1e-14) == (L.max() - 1e-12 <= m <= U.min() + 1e-12)
tB = np.linspace(.2, .8, 7)
chk("B: F_v(m)=0 iff m in common intersection (200 laws); x=.15,T in[.2,.8] gives [0,1]",
    okB and Lf(tB, .15).max() == 0 and Uf(tB, .15).min() == 1)
# (C) sizes 4m, 4(m+1), x=T=.5: W0=1-W1 so Cov=-Var; sign forces constant W1 per cell;
# common mean must lie in both grids
res = {}
for mm_ in range(1, 9):
    g1 = {Fr(j, 2 * mm_) for j in range(2 * mm_ + 1)}; g2 = {Fr(k, 2 * mm_ + 2) for k in range(2 * mm_ + 3)}
    res[mm_] = sorted(g1 & g2)
chk("C: grid intersection = {0,1/2,1} for m=1..8", all(v == [0, Fr(1, 2), 1] for v in res.values()))
W1 = np.array([0, .25, .5]); chk("C: Cov(W1,1-W1) = -Var(W1)", abs(np.cov(W1, 1 - W1, bias=True)[0, 1] + W1.var()) < 1e-15)
# (C') regularity: with tolerance 1/N1 on each cell mean, monotone floor-rounding of the continuous
# witness keeps Cov>=0 and integer bounds -> gap O(1/N1). Check on random integer cells.
okC = True
for it in range(300):
    N1, N0 = rng.integers(1, 30, 2); n = 6; Tc = rng.integers(0, N1 + N0 + 1, n); pp = rng.dirichlet(np.ones(n))
    Lc, Uc = np.maximum(0, Tc - N0), np.minimum(N1, Tc); q = rng.uniform()
    f = (1 - q) * Lc + q * Uc; th = rng.uniform(); c1 = np.floor(f + th)
    o = np.argsort(Tc); c1s, Ts = c1[o], Tc[o]
    okC &= np.all(c1 >= Lc) and np.all(c1 <= Uc) and abs(pp @ (c1 - f)) <= 1 + 1e-12
    okC &= np.all(np.diff(c1s) >= 0) and np.all(np.diff(Ts - c1s) >= 0)
chk("C': monotone rounding: integer, both counts nondecreasing in T, mean error < 1/N1", okC)
print(f"{sum(ok)}/{len(ok)} checks passed")

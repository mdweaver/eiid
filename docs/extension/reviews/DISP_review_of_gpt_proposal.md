# Review of the GPT dispersion proposal (M-DISP)

**Reviewer:** Claude | **Date:** 3 Dec 2026 | **Package:** eiPartialID 0.5.0
**Input:** `reviews/incoming/DISP_gpt_proposal.md`. **Checks:** `reviews/disp_gpt_checks.py` (`python3 -I`, 28/28 pass after round 2).
**Context read:** PHASE2a §§0, 4–5 (Thm 1, Remark 4.2); NEW_AVENUES §§12.3(g), 13.5, 14.6; PACKAGE_DESIGN rows M-SHARP / M-DISP; NEXT_BUILD item 8 and "Research only".

## Verdict

| Item | Proof status | Recommendation |
|---|---|---|
| §2 zero-gain theorem (nonnegative covariance, implied SD ceilings) | Correct (continuous rates, mean-only model). Fails under integer counts (counterexample below) | **Drop** as a tightening rung. Record the theorem in NEW_AVENUES §12.3(g) |
| §3 clipping minimum variance $F_v$; convexity of $S_1$ | Correct | **1: prototype later** as a research diagnostic, paired with M-SHARP (step 8) |
| §4 example | All five rows verified; the 46.9% figure is correct | Use as a fixture in the research script |
| §5 joint weighted test | Correct. The "minimax strengthening" is unproved in the text but **true** (repair below) | **2a: research-only** (the oracle for §7.2 rows) |
| §6.1 translation invariance; §6.2 chord/Jensen test | Correct | **2c: research-only**, no public estimator |
| §6.3 bracket [.5333, .5516] | Correct. The exact half-width is **.5423** (an 18.7% reduction) | Keep as a theory example |
| §7 shifted-score rows (2) | Valid. The exactness claim is correct at population level, but only over the full $m$-dependent family | **§7: prototype later**, as an option of the M-SHARP finite-bank LP; inference untested |

The earlier downgrade ("large in theory, weak in practice") stands, now with sharper reasons. The sign-based ceilings of §12.3(g) add **exactly nothing** over $\Theta_I$. Every remaining gain needs an independent SD cap, which historical election data rarely supply.

## Proof findings

**(a) §2: correct.** For fixed $v$, $L(t)$ and $U(t)$ are nondecreasing in $t$. Their complements $(t-xL)/(1-x)=\min(1,t/(1-x))$ and $(t-xU)/(1-x)=\max(0,(t-x)/(1-x))$ are also nondecreasing (checked algebraically). With $p=p(v)$ fixed, both selected rates are nondecreasing functions of $T$, so Chebyshev's association inequality gives $\operatorname{Cov}\ge0$. The means hold by the choice of $p$ and the identity $\tau=xm_1+(1-x)m_0$. The SD ceilings follow from $\operatorname{Var}T\ge x^2\operatorname{Var}W_1$ when the covariance is nonnegative. Two further points:
* **Conditioning.** The witness must use the same conditioning set as the mean model. If $\Theta_I$ conditions on $X$ only, take $p=p(x)$. The witness is then monotone in $T$ given $X$ and also given $(X,N)$, so either covariance sign row is redundant. Mixed conventions (means given $(X,N)$, sign given $X$) are not covered, because the between-$N$ covariance of $(m_1(v),m_0(v))$ is $\le0$ at fixed $x$. State the convention.
* **What breaks the witness.** A restriction breaks it when it does one of the following.
  1. **Integer counts (Remark 4.2; M-COUNT).** Take two units with $N_1=N_0=1$ and one vote each ($x=T=.5$). The integer allocations are $(1,0)$ and $(0,1)$. The mean $m_1=.5$ forces one of each, so $\operatorname{Cov}=-.25$. The continuous model attains $m_1=.5$ with zero dispersion. So in the count layer the sign row cuts $m_1=.5$ from this cell, and the cell's feasible set becomes nonconvex: $\{0,1\}$ under the sign row. Within-$T$ splitting needed to hit a mean always gives negative within-$T$ covariance. **Rate (corrected in round 2).** The gain is *not* $O(1/N)$ in general. GPT's example: $x=T=.5$, cell sizes $4m$ and $4(m+1)$. Then $\operatorname{Cov}=-\operatorname{Var}(W_1)$, so $W_1$ is constant per cell and the common M0 mean must lie in $\{j/2m\}\cap\{k/(2m+2)\}=\{0,.5,1\}$ for every $m$. **What is true:** when each cell's M0 mean equality is relaxed by its grid step $1/N_1(v)$, monotone floor-rounding of the §2 witness ($\lfloor N_1W_1+\theta\rfloor$) stays within the integer bounds, keeps both counts nondecreasing in $T$ (so $\operatorname{Cov}\ge0$) and misses each mean by less than $1/N_1$. The *relaxed* gap is $O(1/\min N_1)$; with exact equalities across lattice cells the set can collapse (checks C, C′).
  2. **Latent propensities with binomial noise (A1/A2).** Then $T$ does not lie on the line $xW_1+(1-x)W_0$, so $L$ and $U$ are not the constraints. This is consistent with the A2 simulations.
  3. **Unit-level restrictions that couple units with the same $v$ but not through $T$.** Examples are published totals or known cells over a subset of units, the M1($\delta$) neighbour Lipschitz rows on *unit* rates (not means), and any rule forcing the same $T$ to give different rates.
  * Per-unit rows whose segment endpoints stay nondecreasing with nondecreasing complements keep the witness. One example is realised ordering $W_1\ge W_0$, which replaces $L$ by $\max(L,T)$.

**(b) §3: correct.** Write $E(W-a)^2=\operatorname{Var}W+(m-a)^2$. Pointwise projection then proves optimality, randomised selections included. $E[w_a]$ is continuous and runs from $E[L]$ to $E[U]$. $\sqrt{F_v}$ is convex because SD is a norm on centred selections and the segments are convex. Hence $S_1$ is a supremum of convex functions of an affine map of $\kappa$, so it is convex. The sharp set statement is correct: there is no cross-$v$ coupling, and the $W_0$ constraints are untouched. Minor: the slope of $F_v$ at $m_a$ is $2(a-m_a)$, which the §7 anchor expansion uses implicitly. It checks against the example: $F'(m)=2(m-.6)$ with $a=2m-.6$.

**(c) §5: correct.** The upward closure of attainable $(\operatorname{Var}_1,\operatorname{Var}_0)$ is convex: interpolate selections, and both variances are convex, since $W_0$ is affine in $W_1$ given $T$. It is closed by weak compactness and lower semicontinuity. Nonnegative separating normals then give the test. Conditional averaging given $T$ shows that deterministic selections suffice. The completed-square formula for $b_p$ and the clip are correct: the per-atom objective is strictly convex for $0<x<1$.
* **The minimax "strengthening" is flagged as unproved, but it holds.**
  * **Repair.** The modulus $p+(1-p)x^2/(1-x)^2$ is bounded away from 0 uniformly in $p$, so the minimiser $u_p$ is unique and $L^2$-continuous in $p$. By Danskin, $\phi(p)=J_p-ps_1^2-(1-p)s_0^2$ is differentiable, with $\phi'(p)=e_1(u_p)-e_0(u_p)$, where $e_g$ is the variance excess.
  * **Interior maximiser $p^*$.** Here $e_1=e_0=\phi(p^*)\le0$.
  * **Boundary maximiser.** At $p^*=0$, $\phi'(0^+)\le0$ gives $e_1\le e_0=\phi(0)\le0$. The case $p^*=1$ is symmetric.
  * **Conclusion.** $u_{p^*}$ satisfies both caps. It is a clip of a nondecreasing affine function with slope $b_p\in[0,1/x]$ between $L$ and $U$, both of which have slopes in $[0,1/x]$. So $W_1$ is nondecreasing and $1/x$-Lipschitz, $W_0$ is nondecreasing, and $\operatorname{Cov}\ge0$.
  * Hence nonnegative covariance stays redundant even with both SD caps imposed. The numeric check agrees: minimax selections have $\operatorname{Cov}>0$ in 6/6 random laws.

**(d) §6.1, §6.2: correct.**
* **§6.1.** The translation $(+(1-x)c,\,-xc)$ preserves $T$, all centred moments and $\Sigma$, and shifts $\kappa$ by $c$; this was checked against $m_1$ and $m_0$. The functions $x^2$, $x(1-x)$ and $(1-x)^2$ are independent, so three compositions identify $\Sigma$.
* **§6.2.** $E[W^2\mid T]\in[z^2,(L+U)z-LU]$ (Jensen and the chord) gives necessity. Sufficiency holds because the feasible joint laws form a convex set and $EW^2$ is linear in the law, so its image is an interval. Convexity of the minimum variance and concavity of the maximum variance in $m$ are correct.
* The remark that deterministic selection can lose the upper extremum is right and important. The test describes a *superpopulation* law with latent randomisation, not one fixed precinct per composition.

**(e) §7: valid; exactness correct with a caveat.**
* **Validity.** Row (1) follows from $(u-f)^2\ge0$ and $P_f\le fW_1$. Row (2) adds $E[b(V)u\mid V]=0$.
* **Exactness.** At $f=w_a-m$, $b=a-m$, the left side equals $F_v(m)$: expand to $F+2(m-a)E[w_a-m]$. For any $(f,b)$ the left side is $\le E[2f(w^*-m)-f^2]\le F_v(m)$. So $\sup_{f,b}$ equals $F_v$ exactly.
  * Two caveats. First, the optimal scores depend on $m$, which means on $\kappa$, and on the unknown conditional law through $a(v,m)$. Second, the anchor expansion $F(m_a)+2(a-m_a)(m_1-m_a)-(m_a-m_{\rm ref})^2$ is correct (verified algebraically).
  * Exactness is therefore an *oracle* property. A finite, prespecified bank averaged with design weights is outer. With averaged rows it effectively tests an RMS budget, not the uniform cap, unless the weights localise in $v$.
* **Hoeffding allowance.** The range $4H+F^2$ is right. The allowance is valid by test inversion at the true parameter, with fixed rows and independent precincts.
* **Measurability.** No real problems: atoms are finite and the minimisers are unique or clip-defined.

## Numeric checks (`disp_gpt_checks.py`)

* **§4, all five rows reproduced.**
  * $r=5/12$.
  * $\Theta_O$: $\kappa\in[-2/3,2/3]$, $B_1^*\in[.2222,.7778]$.
  * $\Theta_I$: $[-.4,.4]$, $B_1^*\in[.3333,.6667]$.
  * Nonnegative covariance: unchanged. The witness has $\operatorname{Cov}\ge0$ on a grid of 81 values of $\kappa$ at all three compositions.
  * $\mathrm{SD}_1\le.25$: $m=.393845$, $\kappa=\pm.21231$, $B_1^*\in[.4115,.5885]$, a **46.9%** reduction.
  * Both SDs $\le.25$: empty, since $\mathrm{SD}(T\mid.5)=.3162$. The §5 minimum common cap at $\kappa=0$ is also $.3162$.
* **$F$, $s_{\min}$, $s_{\rm all}$.** $F(m)=(m-.6)^2+.02$ on $[.3,.4]$ agrees with an independent SLSQP QP. $s_{\min}=\sqrt{.045}=.2121$ and $s_{\rm all}=\sqrt{.11}=.3317$.
* **§5.** $\max_pJ_p$ equals the brute-force $\min\max(\operatorname{Var}_1,\operatorname{Var}_0)$ to $10^{-8}$ on 6 random laws. The clipping $F$ never exceeds the QP.
* **§7.** Row (2) equals $F$ at the anchor, and the row is $\le F$ for 200 random laws with random $(f,b)$.
* **§6.3.** $\operatorname{Var}(T\mid x)=x^\top\Sigma x$ is confirmed. The exact §6.2 test was run at all three compositions: an LP for the chord bound and a QP for Jensen, followed by bisection.
  * $\kappa=8/15$ is feasible and $2/3$ is not.
  * The **exact half-width is .54229**, inside the bracket. The aggregate reduction is **18.7%**, inside the claimed 17–20%.
* **Integer counterexample to §2:** confirmed.

## Utility

**Where would a defensible SD cap come from?** Four sources are possible, and none is good in this package's use cases.
1. **Validation cross-tabs (E4/E6).** The owner expects these to be rare; E4 is already last in the plan.
2. **Composition-invariant $\Sigma$ (§13.5 / 6.1).** This failed in Wisconsin: 1857 was not PSD, and 1865 has correlation in $[-.49,.70]$.
3. **The observable ceiling $s_T/x$.** This is exactly the zero-gain ceiling of §2.
4. **Theory or substantive judgement.** In WI, the leftover SD of $T$ given $x$ is .10–.15. A cap on the minority group below $s_T/x$ is a new assumption with no anchor.

So M-DISP is credible mainly as a **breakdown-style diagnostic** ("this aggregate needs within-composition SD $\ge s$"). It is not credible as a rung.

**Fit with M-SHARP (step 8).** Both need the conditional law of $T$ given $(X,N)$, which is unidentified with few repeated compositions.
* §7 **does not solve the estimation problem; it moves it.** Validity is solved: averaged rows are unbiased under one draw per unit, with a Hoeffding allowance. Sharpness is not: the bank's power depends on anchors and references ($m_a(v)$) that must come from a pilot or sample split, which is exactly the M-SHARP problem.
* The baseline rows $E[w(V)(L-m_1)]\le0$ in §7 *are* the M-SHARP finite-bank rows. Any gain must be measured against those, not against $\Theta_O$, which the proposal itself says.
* **Conclusion:** if the M-SHARP estimator is ever built, the dispersion rows are a cheap add-on: same LP, same weights, same allowance. If item 8 finds no polarised precincts, M-DISP gains will also be small, because they are concentrated where similar units straddle DD kinks (§12.3(g) conjecture; the §4 example confirms the mechanism).

**Relation to M-COUNT.** In the count layer rates are realised, and each unit is usually its own $V$-cell, so within-cell dispersion is 0 and the caps are vacuous. They bind only if cells are pooled (by $X$ bins). There the sign row is *not* redundant (integer counterexample); the gain is $O(1/N)$ only after a grid-step tolerance on the mean equalities (§(a) above), and quadratic caps do not fit the LP/MILP machinery. No integration is recommended.

| Proposal | Recommendation | Reason |
|---|---|---|
| 1 Min-dispersion diagnostic ($S_1$, $s_{\min}$, $s_{\rm all}$) | **Prototype later** (research script with step 8) | Correct, cheap, assumption-free as a diagnostic. Needs the same conditional law as M-SHARP |
| 2a Joint SD ceilings | **Research-only** (oracle/benchmark) | Correct, but needs two independent caps; the observable bound $s_T\le xs_1+(1-x)s_0$ is the cheap screen |
| 2b Nonnegative covariance | **Drop** | Zero gain, proved, including jointly with SD caps |
| 2c Specified / common $\Sigma$ | **Research-only**; no estimator | Strict gain is possible (18.7% in a contrived design), but $\Sigma$ is fragile (WI 1857 not PSD) and the gain needs strong common shocks |
| §7 finite-bank rows + Hoeffding | **Prototype later**, as an M-SHARP option | Valid rows; moves rather than solves the estimation problem; inference allowance likely to erase gains at historical sample sizes (untested) |

## Placement in the plan

* Keep M-DISP under "Research only" in NEXT_BUILD.
* **Now (doc-only):** add the §2 zero-gain theorem, with the integer counterexample and the minimax repair, to NEW_AVENUES §12.3(g), and update the PACKAGE_DESIGN M-DISP row to "sign route: zero gain (proved); cap route: diagnostic only".
* **Step 8 (M-SHARP diagnostic):** add to the same research script that measures kink mass under $(X,N)$ conditioning, in this order: (i) the **common-intersection diagnostic** (GPT round 2): per composition cell, $I_{\rm common}(v)=[\operatorname{ess\,sup}L,\operatorname{ess\,inf}U]$; $F_v(m)=0$ iff $m\in I_{\rm common}(v)$ (check B), so report how often the $\Theta_I$ endpoint means fall inside it (no dispersion cap can then bind there); (ii) only if they mostly fall outside, the whole one-group curve $S_1$ mapped to aggregate width. No package code.
* **After step 8, and only if polarised precincts are found:** §7 rows as an option of the M-SHARP estimator.
* No interaction with steps 3–7, with uncertain totals, or with the M-COUNT open items.

**Smallest experiment that would change the recommendation.** On WI 1865, plus one more dataset, run step 8's common-intersection diagnostic, then compute the minority group's whole required-SD curve $S_1$ against the M-SHARP-approximated $\Theta_I$ (with (X,N) bins, or the §7 anchor bank with a 50/50 sample split), mapped to aggregate width in percentage points.
* **Stopping rule (corrected, round 2).** My first version compared $s_{\rm all}$ with the residual SD of $T$; that is wrong for a one-group cap. $\operatorname{SD}(T\mid v)\le xs_1+(1-x)s_0$ floors only a **common** cap (or a pair of caps), not one group's SD. GPT's counterexample ($x=.25$, $T\in\{.2,.8\}$, $\operatorname{SD}(T)=.30$): veteran caps $0,.025,.05,.10$ cut the mean interval $[.1,.9]$ by $25,18.75,12.5,0\%$ although $s_{\rm all}=.10<.30$ (check A). Corrected rule:
  * *Common cap:* drop if $s_{\rm all}^{\rm common}\le\operatorname{ess\,sup}_v\operatorname{SD}(T\mid v)$ (that floor is forced by the data, so no admissible common cap binds). In example A the common cap is $\ge.30$ and gives no gain.
  * *One-group cap:* there is no data floor. Drop only if, over the SD range a validation table or a substantive argument could defend, the curve gives an immaterial aggregate gain (threshold set before fitting), or $I_{\rm common}$ already contains the endpoint means.
* **Promote** 1 and §7 to a build item after step 8 if a defensible SD range yields a material aggregate gain that survives the Hoeffding allowance.

## Round 2 notes (GPT reply, `incoming/DISP_gpt_round2.md`)

* (A), (B), (C) verified analytically and numerically (checks A, B, C, C′; script 28/28). (B) is the trivial direction of $F_v=0$: a constant selection is feasible iff $m\in[\sup L,\inf U]$.
* **NC turnout validation (NCSBE voter history by race).** Good validation design: true group turnout per precinct gives the empirical within-composition SD to calibrate on one election and test coverage and tightening on the next. Caveats: turnout among registrants only; transport of the cap to historical data is unshown.
* **Group-weighted RMS budget** $E[NX_g\operatorname{Var}(W_g\mid V)]/E[NX_g]\le s_g^2$. Agreed: it matches the person-weighted target, its sharp minimum is the weighted $E[F_v]$ by the §3 witnesses, and design-averaged §7 rows test it naturally; a finite bank remains outer, and it is weaker than a uniform cap.

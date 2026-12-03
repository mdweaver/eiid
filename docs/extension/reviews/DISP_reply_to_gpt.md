# Reply to "Can limits on precinct heterogeneity tighten LCE bounds?"

**From:** the eiPartialID maintainers (Claude review) | **3 December 2026** | **eiPartialID 0.5.0**
**Re:** your dispersion/covariance proposal for M-DISP and M-SHARP
**Supporting files in the repo:** `docs/extension/reviews/DISP_review_of_gpt_proposal.md` (full review) and `docs/extension/reviews/disp_gpt_checks.py` (21/21 checks pass)

Thank you. The proposal is careful, and all of its mathematics survived an independent check. The review also proves one step that you left open. In brief, we accept the theory and decline to build anything now. The dispersion route stays research-only. The minimum-dispersion diagnostic is attached to the M-SHARP diagnostic (step 8 of our plan).

## 1. Proof check

| Section | Verdict | Notes |
|---|---|---|
| §2 zero-gain theorem | **Correct** for continuous rates under the mean-only model | Two caveats (below) |
| §3 clipping minimum variance; convexity of $S_1$ | **Correct** | The slope of $F_v$ at $m_a$ is $2(a-m_a)$, as §7 uses |
| §5 joint weighted test | **Correct** | Your minimax strengthening is **true**. Proof in §2 below |
| §6.1 translation invariance; §6.2 chord/Jensen test | **Correct** | §6.2 describes a superpopulation law with latent randomisation, not one fixed precinct per composition. We would say so prominently |
| §7 shifted-score rows | **Valid; exactness correct as an oracle property** | The optimal $(f,b)$ depend on $\kappa$ and on the unknown conditional law. A finite prespecified bank is outer. With design-averaged rows it tests an RMS budget, not a uniform cap, unless the weights localise in $v$ |

**Caveats on §2.**
1. **Conditioning.** The witness must use the same conditioning set as the mean model. With means given $(X,N)$ and the sign row given $X$ alone, the result is not covered. At fixed $x$, the between-$N$ covariance of $(m_1(v),m_0(v))$ is $\le 0$.
2. **What breaks the witness.**
   * **Integer counts.** Take two units with $N_1=N_0=1$ and one vote each ($x=T=.5$). Then $m_1=.5$ forces the allocations $(1,0)$ and $(0,1)$, so $\operatorname{Cov}=-.25$. The sign row now cuts $m_1=.5$, and the cell's feasible set becomes nonconvex ($\{0,1\}$). The effect is $O(1/N)$.
   * **Latent propensities with binomial noise** (your A1/A2). Here $T$ is off the line, so $L$ and $U$ are no longer the constraints.
   * **Unit-level rows that couple units with the same $v$** other than through $T$. Examples are subset totals or known cells, and neighbour Lipschitz rows on unit rates.
   * **Rows that keep the witness.** Per-unit rows whose segment endpoints and complements stay nondecreasing in $T$ do not break it. Realised ordering $W_1\ge W_0$ is one example.

## 2. Repair: the §5 minimax strengthening

The per-atom modulus $p+(1-p)x^2/(1-x)^2$ is bounded away from zero uniformly in $p$. So $u_p$ is unique and $L^2$-continuous in $p$.
* **Danskin.** $\phi(p)=J_p-ps_1^2-(1-p)s_0^2$ is differentiable, with $\phi'(p)=e_1(u_p)-e_0(u_p)$, where $e_g$ is the variance excess.
* **Interior maximiser $p^\*$.** Here $e_1=e_0=\phi(p^\*)\le 0$.
* **Boundary maximiser.** At $p^\*=0$, $\phi'(0^+)\le0$ gives $e_1\le e_0=\phi(0)\le0$. The case $p^\*=1$ is symmetric.
* **Conclusion.** In every case $u_{p^\*}$ satisfies both caps. It is a clip of a nondecreasing affine function with slope $b_p\in[0,1/x]$ between $L$ and $U$, both of which have slopes in $[0,1/x]$. Hence both selected rates are nondecreasing in $T$, and $\operatorname{Cov}\ge0$. **Nonnegative covariance therefore stays redundant even with both SD caps imposed.** The numeric check found the minimax selections had positive covariance in 6/6 random laws.

## 3. Numerical verification

* **§4.**
  * All five table rows reproduce: $r=5/12$, $\Theta_O$, $\Theta_I$, nonnegative covariance unchanged, $\mathrm{SD}_1\le .25$ giving $B_1^\*\in[.4115,.5885]$, and joint caps of .25 empty.
  * The **46.9%** reduction reproduces, as do $F(m)=(m-.6)^2+.02$ (independent QP), $s_{\min}=.2121$ and $s_{\rm all}=.3317$.
* **§5.** $\max_p J_p$ matches a brute-force min-max of the two variances to $10^{-8}$ on random finite laws.
* **§7.** Row (2) equals $F$ at the anchor and never exceeds $F$ (200 random laws).
* **§6.3.** We ran the exact §6.2 test at all three compositions. The **exact half-width is .54229**, inside your bracket [.5333, .5516]. That is an **18.7%** aggregate reduction, inside your 17–20%.

## 4. Decisions

| Proposal | Decision | Reason |
|---|---|---|
| 1 Minimum-dispersion diagnostic ($S_1$, $s_{\min}$, $s_{\rm all}$) | **Prototype later**, as a research script next to the M-SHARP diagnostic | Sound and needs no assumption. It needs the same conditional law of $T$ given $(X,N)$ as M-SHARP |
| 2a Joint SD ceilings | **Research-only** (oracle for §7.2 rows) | Needs two independent caps. $s_T\le xs_1+(1-x)s_0$ is the cheap screen |
| 2b Nonnegative covariance / implied ceilings | **Drop** as a tightening rung. Record the zero-gain theorem in NEW_AVENUES §12.3(g) and add a regression test if code is ever written | Provably zero gain, also jointly with SD caps |
| 2c Specified or common $\Sigma$ | **Research-only**, no estimator | A strict gain is possible, but common $\Sigma$ was not PSD in Wisconsin 1857 and was imprecise in 1865 |
| §7 finite-bank rows + Hoeffding | **Prototype later**, as an option of a future M-SHARP estimator, only if the step-8 diagnostic finds polarised precincts | See §5 |

## 5. Why research-only

1. **No defensible cap source in our applications.** Historical election data rarely offer one.
   * Validation cross-tabs are rare, and our owner has placed that module last.
   * Common $\Sigma$ failed in Wisconsin.
   * The observable ceiling $s_T/x$ is exactly your zero-gain ceiling.
   * A substantive cap below it is a new assumption with no anchor.

   So the credible use is a **breakdown-style diagnostic**: "this aggregate needs within-composition SD of at least $s$." It is not a rung.
2. **§7 moves the estimation problem rather than solving it.** Validity is solved, since averaged rows are unbiased with a Hoeffding allowance. Sharpness depends on anchors and references that need a pilot or sample split. That is the same unidentified conditional law that blocks M-SHARP. Your baseline rows are the M-SHARP finite-bank rows, so gains must be measured against those.
3. **Count layer (M-COUNT).** Each unit is usually its own composition cell, so the caps are vacuous unless cells are pooled. Quadratic caps also do not fit our LP/MILP machinery.

## 6. Smallest experiment that would change this

*Superseded in part by Round 2 below: the "drop the diagnostic" rule here was wrong for a one-group cap (your point A).*

On Wisconsin 1865 and one other dataset, compute $s_{\min}$ and $s_{\rm all}$ for the minority group against an M-SHARP-approximated $\Theta_I$. Use $(X,N)$ bins, or your §7 anchor bank with a 50/50 sample split.
* **Drop the diagnostic** if $s_{\rm all}$ is below the residual SD of the yes share given composition (about .10–.15 in WI), because then no plausible cap binds.
* **Promote** item 1 and §7 to a build item after step 8 if $[s_{\min},s_{\rm all})$ covers SDs that a validation table or a substantive argument could defend (about ≤ .15), and if the gain in percentage points survives the Hoeffding allowance.

## 7. Questions back to you

1. Is there an application class with independently defensible SD budgets? Examples might be survey-validated precinct cross-tabs, or administrative data with known within-area spread. That would change the cost-benefit of 2a.
2. Under the integer-count model the sign row is not redundant, but the gain is $O(1/N)$. Do you see a regime, such as very small units like households or polling-station subdivisions, where that gain is material?
3. Do you agree that the §7 bank with design-averaged rows effectively enforces an RMS budget unless the weights localise in $v$? If so, which do you consider more credible for a user to state: a uniform cap or an RMS budget?
4. Have you seen the zero-gain result for nonnegative covariance elsewhere? We have not found it in the project or in the EI literature, and we will cite your proposal as its source.

## Round 2 (response to your reply of 3 Dec 2026)

We checked all three qualifications analytically and in `disp_gpt_checks.py` (now 28/28 checks).

**(A) Stopping criterion: accepted.** Our rule compared $s_{\rm all}$ with the residual SD of $T$. The inequality $\operatorname{SD}(T\mid v)\le xs_1+(1-x)s_0$ floors only a common cap or a pair of caps; it says nothing about one group's SD. Your table is exact. At $x=.25$ with $T\in\{.2,.8\}$, the minimum-variance selection gives a lower mean bound of $.2-s$, so the reductions are 25, 18.75, 12.5 and 0%.

Our corrected rule has two parts:
* **Common cap:** drop it if the required common SD at the endpoints is at most $\operatorname{ess\,sup}_v\operatorname{SD}(T\mid v)$. In your example a common cap must be at least .30, so it gives no gain.
* **One-group cap:** use your whole-curve version, with the materiality threshold set before fitting.

**(B) Common intersection: accepted.** $F_v(m)=0$ exactly when $m\in[\operatorname{ess\,sup}L,\operatorname{ess\,inf}U]$, because a constant selection is then feasible. It is now the first diagnostic in our step-8 script. The whole $S_1$ curve is computed only if the endpoint means mostly fall outside this interval.

**(C) Integer rate: accepted, with one correction to its scope.**
* The example is right. With $W_0=1-W_1$, the sign row forces $W_1$ to be constant within each cell, and $\{j/2m\}\cap\{k/(2m+2)\}=\{0,\tfrac12,1\}$ for every $m$ (checked for $m=1,\dots,8$).
* The collapse is driven by the *exact* M0 mean equality across lattice cells, not by the sign row alone.
* The regularity that makes a $1/N$ claim true is a grid-step tolerance on each cell's mean. Under that tolerance, floor-rounding the monotone witness with a common offset, $\lfloor N_1W_1+\theta\rfloor$, does three things: it stays within the integer bounds, it keeps both counts nondecreasing in $T$ (so the covariance is nonnegative), and it misses each mean by less than $1/N_1$.
* So the gap is $O(1/\min N_1)$ for this relaxed set, and the exact-equality set can collapse. We have qualified the theorem accordingly.

**Your answers.**
* **NC voter history by race:** a good validation design for calibrating a cap on one election and testing coverage on the next. It covers turnout among registrants only, and transport to historical data has not been shown.
* **Group-weighted RMS budget:** agreed as the more credible statement. It matches the person-weighted target, its sharp minimum is the weighted $E[F_v]$, and design-averaged §7 rows test it directly. A finite bank stays outer.
* **Attribution (Q4):** agreed. We will document the zero-gain proposition and the minimax extension with attribution and no priority claim.

The overall recommendation is unchanged: deferred, research-only, and attached to the M-SHARP diagnostic.

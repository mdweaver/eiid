# Can limits on precinct heterogeneity tighten linear contextual-effects bounds?

**Review for Opus | 3 December 2026 | eiPartialID 0.5.0**  
**Scope** — Continuous 2×2 rates, pooled M0, one outcome. Population identification first, then a possible fixed-design inference strategy. The derivations and examples below are analytical. No package tests, simulations or empirical fits were run for this review.

## Decision requested

Please independently check the proofs and decide whether to prototype a dispersion sensitivity analysis in M-DISP alongside M-SHARP. The central empirical question is how much an independently defensible limit on heterogeneity reduces the **aggregate** interval beyond the same analysis with conditional tomography information alone.

| Proposal | Assessment | Recommendation |
|---|---|---|
| 1. Minimum feasible dispersion | A sharp lower bound on the SD required by each candidate mean is available in 2×2. Its value as a sensitivity diagnostic survives even when an analyst declines to choose a ceiling. | Prototype for one group. Show the required SD against the target aggregate, with the ordinary conditional-tomography baseline. |
| 2a. Joint upper bounds on both SDs | Two individually feasible SD ceilings can be jointly impossible. A one-dimensional family of weighted quadratic problems gives the sharp joint test. | Include as a benchmark for the one-group analysis. Build a user-facing option if substantive applications support both ceilings. |
| 2b. Nonnegative residual covariance or the implied SD ceilings | **Exactly zero incremental identification** over the sharp continuous 2×2 mean set under the assumptions below. | Drop as a stand-alone tightening strategy. Add a regression test for the zero-gain result. |
| 2c. A specified covariance matrix, possibly common across compositions | Can tighten the aggregate strictly. Its empirical content, estimation demands and falsifiability are substantially different from a sign restriction. | Keep as a theory and validation exercise. Defer a public estimator. |

The most consequential revision to the earlier discussion is 2b. One can prove redundancy for the sign-based ceilings in §12.3(g) of NEW_AVENUES.md under the baseline model. The broader conjecture that a sufficiently restrictive dispersion ceiling can tighten the sharp set is true. The source and size of the ceiling determine which result applies.

## 1. Model, target and comparison

Use [PHASE2a, §§0 and 4–5](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/PHASE2a_rxc.md) and [NEW_AVENUES, §§12.3(g), 13.5 and 14.6](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/NEW_AVENUES.md). Fix $V=(X,N)=v=(x,n)$ with $0<x<1$. Suppress conditioning on $v$ throughout the local derivations. The observable is $T=xW_1+(1-x)W_0$, with realized rates in $[0,1]$. Write

$$
m_1(x;\kappa)=Q_{11}x+(Q_{12}+\kappa)(1-x),\qquad
m_0(x;\kappa)=(Q_{12}-\kappa)x+Q_{22}(1-x).
$$

M0 requires $E[W_g\mid V]=m_g(X;\kappa)$. Assume $Q$ identified, $E[T\mid V]=\tau(x)=xm_1+(1-x)m_0$, and the repository's hull-validity restrictions. The gap mean is $d(x)=m_1-m_0=g(x)+\kappa$. The person-weighted model target obeys

$$
B_1^*(\kappa)=B_1^*(0)+r\kappa,\qquad
r=\frac{E[NX(1-X)]}{E[NX]}.
$$

Thus a reduction of 0.10 in the width of the $\kappa$ set buys $0.10r$ in group-1 rate units. Report that quantity, especially when the group is concentrated in nearly homogeneous precincts. The design analogue uses sums. A bound on $B_1^*$ or the design-conditional expected aggregate requires a separate residual allowance to cover the realized aggregate.

For group 1 let

$$
L(t)=\max(0,(t+x-1)/x),\qquad U(t)=\min(1,t/x).
$$

In 2×2, $E[L]\le m_1\le E[U]$ is necessary and sufficient for the joint conditional means once the aggregate mean identity holds. Select $W_1$ on the line and recover $W_0=(T-xW_1)/(1-x)$. Apply these conditions almost surely in $V$. Use essential suprema across $V$ throughout. Retain the hull constraints even when the analyst extrapolates beyond observed support.

**Benchmark three widths.** Start with the regression outer set $\Theta_O$. Add the available conditional line information to get $\Theta_I$, or a clearly labelled approximation. Then add dispersion. Only the last difference measures its incremental contribution. Conditioning on $X$ alone gives the repository's weaker $\Theta_X$ baseline for the means. An SD cap given $X$ alone is also generally weaker than one given $(X,N)$ when the conditional means agree. Keep conditioning and weighting consistent. At $x=0$ or $1$ the present group's rate is observed. Treat the absent row according to the package's latent-row convention, with no observed dispersion information for it. Avoid divisions by zero and arbitrary trimming.

## 2. A zero-gain theorem for the proposed data-derived ceilings

**Claim.** For realized continuous 2×2 rates, any feasible conditional mean pair admits an allocation with $\operatorname{Cov}(W_1,W_0\mid V)\ge0$. Hence this sign restriction leaves every feasible $\kappa$ and its aggregate image unchanged. This also covers a lower correlation bound of $-r_0$ for $0\le r_0<1$, expressed as a covariance inequality to include zero variances.

**Proof.** Choose the same interpolation weight for all returns at a fixed $v$,

$$
p=\frac{m_1-E[L]}{E[U-L]},\qquad W_1=(1-p)L(T)+pU(T).
$$

Use $p=0$ if the denominator vanishes. Both functions of $T$ in the interpolation are nondecreasing. The corresponding values for the other group are

$$
\frac{T-xL(T)}{1-x}=\min(1,T/(1-x)),\qquad
\frac{T-xU(T)}{1-x}=\max(0,(T-x)/(1-x)).
$$

Both are also nondecreasing. Consequently both selected rates are nondecreasing functions of the same return. Twice their covariance is the expected product of their differences across two independent draws of $T$ at $v$. That product is nonnegative pointwise. The construction is measurable and respects both conditional means. It applies simultaneously at every relevant $v$. $\square$

For this witness, with $s_T^2=\operatorname{Var}(T\mid V)$,

$$
\operatorname{SD}(W_1\mid V)\le s_T/x,\qquad
\operatorname{SD}(W_0\mid V)\le s_T/(1-x).
$$

The same witness satisfies both ceilings. The relaxed ceilings with factor $1/\sqrt{1-r_0^2}$ are even looser. Any apparent gain against $\Theta_O$ from these ceilings may reflect recovery of conditional tomography information, a different conditioning set, or sampling error. It cannot establish an incremental population gain over $\Theta_I$ under this model.

**Scope.** This proof concerns the freely selectable realized rates under M0 and restrictions on means only. Additional restrictions on unit allocations, integer cell counts, or a separate model for latent propensities may preclude the witness. In particular, Avenue A2 in the binomial size decomposition concerns latent propensities and extra identifying information. Its simulation results are consistent with this theorem. A positive lower bound on correlation, a fixed covariance, and covariance invariance are stronger restrictions. Zero covariance is also stronger than nonnegative covariance.

## 3. One-group dispersion sensitivity is sharp and inexpensive at population level

Fix a feasible $m=m_1(x;\kappa)$. Define

$$
F_v(m)=\min_{L(T)\le W\le U(T),\ E[W]=m} E[(W-m)^2].
$$

Set it to infinity outside the feasible mean interval. Let $w_a(T)=\min(U(T),\max(L(T),a))$. Solve $E[w_a]=m$ by bisection on $[0,1]$, including endpoints. Then

$$
F_v(m)=E[(w_a-m)^2].
$$

**Proof.** The mean of $w_a$ is continuous and nondecreasing, with endpoints $E[L]$ and $E[U]$. The projection $w_a$ minimizes $(w-a)^2$ on each line. For any feasible selection with mean $m$, its expected loss around $a$ equals its variance plus $(m-a)^2$. The latter is fixed. This proves optimality even among randomized selections. A flat stretch in $a$ produces the same allocation almost surely. The smallest admissible root is a measurable choice. $\square$

**Sharp global diagnostic.** For a common upper limit $s$ on the conditional group-1 SD, the exact set is

$$
\{\kappa\in\Theta_I:\ S_1(\kappa)\le s\},\qquad
S_1(\kappa)=\operatorname{ess\,sup}_{v}\sqrt{F_v(m_1(x;\kappa))}.
$$

The pointwise witnesses produce a single admissible law, since no further cross-precinct restriction couples the selections. The required SD is convex in $m$. Interpolate two feasible selections and apply the triangle inequality to their centered residuals. Hence $S_1$ is convex in $\kappa$ and its sublevel sets are intervals. Map it into $B_1^*$ units using §1. If $r=0$, the target is already fixed by the means.

**A fast zero-gain check.** At the two endpoints of $\Theta_I$, calculate the larger required SD, $s_{\rm all}$. Every $s\ge s_{\rm all}$ retains the whole interval. Below $s_{\min}=\min_{\kappa\in\Theta_I}S_1(\kappa)$ the model is infeasible. The only potentially informative region is $[s_{\min},s_{\rm all})$. A flat profile can make this region empty. An endpoint attaining $E[L]$ or $E[U]$ forces the corresponding DD endpoint allocation almost surely, so its required SD is especially easy to evaluate.

**Interpretation.** A candidate aggregate may require at least 20 percentage points of within-composition SD in some stratum. That finding gives a threshold for a substantive judgment. It supplies neither a preferred cap nor a limit on each individual precinct's deviation. An independently justified cap could come from comparable validated cross-tabs, with transportability and uncertainty stated. A cap conditional on only one group merits a substantive reason for the asymmetry.

**A useful alternative for sparse support.** An average budget $E[\omega(V)\operatorname{Var}(W_1\mid V)]\le s^2$ with fixed nonnegative weights normalized to mean one has sharp minimum $E[\omega(V)F_v(m_1)]$. This follows from the same simultaneous witnesses. Such an RMS budget tolerates high heterogeneity in a small subset of strata. It is a separate, weaker assumption than a uniform ceiling. Computing this functional from data still requires conditional information or a valid lower bound such as §7.

## 4. Corrected example with an aggregate target

Let $N$ be constant and $X$ take $1/4,1/2,3/4$ with equal probability. At the two outer compositions $T=0.5$ surely. At $x=1/2$ the four equally probable returns and group-1 intervals are

| $T$ | $L$ | $U$ |
|---:|---:|---:|
| .10 | 0 | .20 |
| .30 | 0 | .60 |
| .70 | .40 | 1 |
| .90 | .80 | 1 |

The three conditional mean returns identify the constant quadratic $\tau=0.5$. Thus $m_1=0.5+(1-x)\kappa$, $m_0=0.5-x\kappa$, and $B_1^*=0.5+(5/12)\kappa$. The outer compositions allow $|\kappa|\le2/3$ and permit zero conditional dispersion for each feasible mean. The center gives $m_1\in[.30,.70]$, hence $|\kappa|\le.40$.

The earlier chat example understated the gain slightly. For $.30\le m\le.40$ the minimizing vector is $(2m-.6,2m-.6,.4,.8)$ and

$$
F(m)=m^2-1.2m+.38=(m-.6)^2+.02.
$$

At $s=.25$, the lower endpoint is $.6-\sqrt{.0425}=.393845\ldots$. Symmetry gives $.606155\ldots$ at the top. The reduction from the conditional-tomography width is **46.9%**. At $m=.5$ the minimum SD is $\sqrt{.045}=.212132\ldots$. At the original endpoints it is $\sqrt{.11}=.331662\ldots$. These give $s_{\min}$ and $s_{\rm all}$ for this design.

| Assumptions | Feasible $\kappa$ | Group-1 aggregate $B_1^*$ |
|---|---:|---:|
| Regression outer set | $[-.6667,.6667]$ | $[.2222,.7778]$ |
| Full conditional tomography | $[-.4000,.4000]$ | $[.3333,.6667]$ |
| Add nonnegative conditional covariance | $[-.4000,.4000]$ | $[.3333,.6667]$ |
| Instead add group-1 SD at most .25 | $[-.2123,.2123]$ | $[.4115,.5885]$ |
| Both groups' SDs at most .25 | Empty | Empty |

The last row follows immediately from $\operatorname{SD}(T\mid x)\le xs_1+(1-x)s_0$. The center has SD $\sqrt{.10}=.31623\ldots$. At $\kappa=0$, both separate minimum-SD checks pass. Their minimizing allocations are incompatible. Thus implementing a joint restriction by intersecting the separate intervals can return a spurious feasible set.

## 5. Sharp joint SD ceilings without estimating a covariance matrix

At each $v$ require both conditional variances to be at most $s_1^2,s_0^2$. Define $R=T-\tau$, $u=W_1-m_1$, $\ell=L-m_1$, and $h=U-m_1$. The other group's residual equals $(R-xu)/(1-x)$. The shared choice of $u$ must satisfy $E[u]=0$ and $\ell\le u\le h$.

For every $p\in[0,1]$ compute

$$
J_p=\min_{u} E\left[p u^2+(1-p)\left(\frac{R-xu}{1-x}\right)^2\right]
$$

subject to those same constraints. **The sharp joint test** is

$$
\max_{0\le p\le1}\{J_p-p s_1^2-(1-p)s_0^2\}\le0.
$$

**Why sufficient.** The set of attainable upper budgets for the two variances is convex by interpolation of feasible residuals and convexity of squared loss. It is closed by weak compactness of the bounded feasible residuals in $L^2$ and lower semicontinuity. Its upward closure forces any separating weights to be nonnegative, so they can be normalized to $(p,1-p)$. Conditional averaging given $T,v$ decreases both quadratic losses, so deterministic selections suffice. For the global statement use measurable minimizers, or a measurable selection from the feasible conditional kernels. Check this step against the repository's Theorem 1 conventions when formalizing.

**Computation.** Completing the square gives

$$
u_p=\operatorname{clip}(b_pR+a,\ell,h),\qquad
b_p=\frac{(1-p)x}{p(1-x)^2+(1-p)x^2},
$$

where the scalar $a$ enforces $E[u_p]=0$. The objective being maximized over $p$ is concave as an infimum of affine functions. Its supergradient is the difference between the two variance excesses at the minimizing selection. Check both endpoints. For a common cap the minimum required squared cap is $\max_p J_p$. At fixed budgets, feasible $\kappa$ again form an interval by interpolating the shared selections.

**Further implication for review.** For each weight $0\le b_p\le1/x$. The clipped $W_1$ is a nondecreasing, $1/x$-Lipschitz function of $T$, as are its unclipped affine rule and the two clipping boundaries. Thus $W_0$ is nondecreasing too. A feasible point minimizing the larger normalized variance excess can be obtained by minimax with the same weights as above. Strict convexity at each weight gives a unique minimizing allocation almost surely for interior $x$. This suggests the sign restriction remains redundant even in the presence of both upper caps. Verify the minimax and measurability arguments independently before relying on this strengthening.

## 6. Specified covariance can matter, even for an aggregate

### 6.1 What composition variation identifies

Suppose $\operatorname{Cov}((W_1,W_0)^\top\mid V)=\Sigma$ is constant. The conditional variance of the realized return must equal $(x,1-x)\Sigma(x,1-x)^\top$. Three distinct compositions identify its three coefficients in the population, assuming the restriction. Interior compositions suffice algebraically. A short range of compositions can make the recovery very imprecise. Additional compositions create overidentifying restrictions. If conditioning on $N$, invariance across $N$ is a substantive assumption about realized shares. A covariance model for propensities requires a different accounting of individual sampling variation.

Holding $\Sigma$ fixed supplies no direct equation for $\kappa$. The translation $W_1\mapsto W_1+(1-x)c$, $W_0\mapsto W_0-xc$ preserves all centered conditional moments and the entire distribution of returns. It changes $\kappa$ by $c$ wherever the translated rates stay feasible. Any tightening from a specified covariance must operate through support or other cross-restrictions. If every cell has deterministic returns, for instance, all feasible means can be attained with $\Sigma=0$.

### 6.2 Exact pointwise feasibility test

For a given candidate $m=m_1$ and covariance write

$$
v_1=\Sigma_{11},\quad c_T=x\Sigma_{11}+(1-x)\Sigma_{10},\quad
q=m^2+v_1.
$$

Require $\Sigma$ positive semidefinite and the observable variance identity above. Introduce $z(t)=E[W_1\mid T=t,V=v]$. The constraints

$$
L\le z\le U,\qquad E[z]=m,\qquad E[(T-\tau)z]=c_T
$$

define a set $\mathcal Z_m$. Require this set to be nonempty. Then a **necessary and sufficient** test allowing latent conditional randomization is

$$
\min_{z\in\mathcal Z_m} E[z^2]\ \le q\ \le\
\max_{z\in\mathcal Z_m} E[(L+U)z-LU].
$$

**Proof.** Jensen gives the lower bound at each $t$. The chord of $w^2$ between $L$ and $U$ gives the upper bound. The lower extremum is attained by $W_1=z(T)$. The upper extremum is attained by splitting probability between the two endpoints at the optimizing conditional mean, taking the unique point when $L=U$. Mix the resulting two laws to attain every intervening second moment. Both preserve the required first and cross moments. The accounting identity then gives the other group's mean, variance and covariance. Compactness gives attainment for bounded rates. This argument deliberately permits two precincts with identical observed margins to have different latent rates. A deterministic selection at each observable atom can lose the upper extremum.

For a finite conditional law the lower problem is a convex quadratic program, the upper one an LP. With fixed $\Sigma$, subtract $m^2$ from both extrema. The minimum attainable variance is convex in $m$ by interpolating centered selections with fixed $c_T$. The maximum is concave by interpolating raw-moment maximizing laws and subtracting $m^2$. This yields a scalar interval search. Allowing $\Sigma$ itself to vary jointly needs separate justification. Inverting a point estimate as if known would ignore a major source of uncertainty.

### 6.3 A full-rank example with a strict gain

Take the same equally likely compositions and constant size as §4. At every composition the true means are both .5. With probability $3/4$, both residuals equal the same fair draw of $\pm.10$. With probability $1/4$, they are independent fair draws of $\pm.02$. The covariance matrix has diagonal .0076 and off-diagonal .0075. Its eigenvalues are .0151 and .0001. Thus the common covariance is positive definite, and the three conditional return variances identify it in the population.

The sharp mean-only set is $|\kappa|\le2/3$. At $x=.25$ the minority group's interval is always $[0,1]$ and the same applies to the other minority group at $.75$. At $.5$ all returns are between .4 and .6, symmetric about .5, so the conditional mean interval contains $[.1,.9]$. These statements and the constant quadratic establish the claimed set.

Now $D=W_1-W_0$ has mean $\kappa$ and variance .0002. At $x=.25$, the event $T=.60$ has probability $3/8$ and forces $D\le(1-.60)/.75=8/15$. For $\kappa>8/15$, the smallest possible variance given this event is at least $(3/5)(\kappa-8/15)^2$, by the between-event variance decomposition. The reflected low-return event bounds the other side. Therefore

$$
|\kappa|\le 8/15+\sqrt{.0002(5/3)}\approx .55159.
$$

Conversely all translations with $|\kappa|\le8/15$ keep the original rates feasible and preserve $\Sigma$. Thus the true half-width lies between .53333 and .55160. The guaranteed reduction in aggregate width relative to $\Theta_I$ is at least 17%, and at most 20%. This is a bracket, not a claim of exact endpoints. The example intentionally has strong common shocks and a small gap variance. A benchmark should vary both. It proves a possible global gain without claiming that typical election data deliver one.

**Practical assessment.** The repository's [Wisconsin check](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/new_avenues/check_review_items_output.md) gave an inadmissible implied correlation of 3.35 in 1857 and an imprecise estimate of −.16 in 1865. The old intervals predate the current inference conventions. Those results illustrate estimation difficulties. They do not measure the incremental gain from the exact feasibility test. Report violations of the variance model before any positive-semidefinite projection.

## 7. A way to investigate dispersion with few repeated compositions

**The principal obstacle is estimation.** Treating each unique $(X_i,N_i)$ as its own empirical conditional law forces its conditional variance to zero and its return to equal its predicted mean. Pooling neighboring units as if they shared the same composition changes the model. The following linear inequalities provide a route that retains each precinct's own predicted mean and bounds.

### 7.1 One-group supporting inequalities

Choose a bounded, prespecified observable score $f=f(V,T)$, allowed to have either sign. Define

$$
P_f=f_+ L-f_- U,\qquad f_+=\max(f,0),\quad f_-=\max(-f,0).
$$

Since $P_f=\min_{w\in[L,U]} fw$, the identity $2fu-f^2\le u^2$ implies, for $u=W_1-m_1$,

$$
E\!\left[2P_f-2f m_1(X;\kappa)-f^2\mid V\right]\le s_1(V)^2. \tag{1}
$$

Every row is affine in the mean coefficients, including $Q$ and $\kappa$. Multiply by any nonnegative design function and average. For an RMS cap use its specified weights and budget. A finite list gives an outer approximation. A constant-in-$T$ score on its own is weak. Use scores reacting to returns that force high or low group rates.

**Why these inequalities can recover the exact one-group test.** For feasible $m$, choose $f=w_a-m$ from §3. When $f>0$ the minimum of $fw$ need not be at $w_a$ if $a\ne m$. A constant shift of the score in the linear term is therefore needed. Use the strengthened family

$$
E\!\left[2P_{f-b}-2(f-b)m_1-f^2\mid V\right]\le s_1(V)^2,\tag{2}
$$

where $b=b(V)$ is any bounded design function. Its validity follows because $E[b(W_1-m_1)\mid V]=0$. Set $f=w_a-m$ and $b=a-m$. Now $f-b=w_a-a$ is positive only at a lower clipping boundary, negative only at an upper boundary, and zero otherwise. Hence $P_{f-b}=(f-b)w_a$, and the left side equals $F_v(m)$. Together with conditional mean feasibility, the full family (2) is exact. The simpler family (1) alone generally misses the fixed-mean constraint. For a finite prespecified bank, $f,b$ are fixed functions of observables and the rows remain linear.

**Suggested first bank.** Choose fixed anchors $a$ and reference rates $m_{\rm ref}$ and use $f=\operatorname{clip}(a,L,U)-m_{\rm ref}$, $b=a-m_{\rm ref}$. Include both tails and the center. At each anchor write $m_a=E[w_a\mid V]$. Expanding (2), its conditional left side is exactly

$$
F_v(m_a)+2(a-m_a)(m_1-m_a)-(m_a-m_{\rm ref})^2.
$$

The first two terms give a supporting line to the minimum variance function. The price of missing the anchor's conditional mean is the squared reference error. This supplies a direct way to check approximation quality. For example, a five-point miss in the reference subtracts .0025 in variance units. The observed score in (2) needs no estimate of $m_a$ when the reference is fixed. A pilot on independent training data can provide more efficient reference curves.

Use identical nonnegative design weights for baseline inequalities $E[L-m_1\mid V]\le0$ and $E[m_1-U\mid V]\le0$. Include the aggregate mean equalities, with sampling allowances in estimated versions. Compare to the same bank of baseline rows and report sensitivity to bank size. A gain from a finite bank may include previously missed line information. Check against the exact conditional baseline in population benchmarks.

**One LP per candidate target.** Normalize each row's averaging weights to sum to one. Add a nonnegative variable $z$ for the common variance ceiling, put $z$ on the right of all the averaged dispersion rows, fix the candidate aggregate with the existing affine target equation, and minimize $z$. Report $\sqrt{z_{\min}}$ as a lower bound on the required SD at population moments with the finite bank. A failed baseline is a distinct outcome. For an imposed cap, fix $z=s^2$ and optimize the target in both directions. In samples, distinguish the raw plug-in curve from a curve with simultaneous sampling allowances.

**Cheaper screens.** For any candidate $m$, $E[\operatorname{dist}(m,[L,U])^2\mid V]\le F_v(m)$. This is an easy necessary condition. It omits the cost of balancing the remaining deviations to give mean zero. Also reject joint caps violating the observable SD inequality in §4.

### 7.2 Joint rows and inference

For both groups, choose $p$, scores $f_g$ and shifts $b_g$. Minimize

$$
\sum_{g\in\{1,0\}} p_g\{2(f_g-b_g)(w_g-m_g)-f_g^2\}
$$

over the **same** observed line, with $p_1=p,\ p_0=1-p$. This is the lesser of two endpoint values. Its conditional expectation cannot exceed $p s_1^2+(1-p)s_0^2$. The terms containing the means are common to the endpoints, preserving linearity. These are valid outer rows. Use §5 as the population oracle for judging the finite approximation.

**First inference experiment.** Under the package's fixed-design independent-precinct assumptions, precommit a finite set of rows and design weights $w_i\ge0$ summing to one per row. If a row score evaluated at the true parameters has known range length at most $R_i$ over returns and feasible means, one simultaneous one-sided allowance for $J$ rows is

$$
\sqrt{\tfrac12\log(J/\alpha)\sum_i w_i^2R_i^2}.
$$

Use the bound on the observed score including its coefficient on the unknown mean. For (2), if $|f|\le F$ and $|f-b|\le H$, the score lies in $[-2H-F^2,2H]$, so $4H+F^2$ is a safe range length. Tighter design-specific ranges may matter. Jointly project over the mean coefficients with valid mean constraints, or allocate error to a separate confidence region for $Q$. The true parameter suffices for coverage by test inversion with fixed rows. Optimizing scores on the same returns, searching for favorable bins, or plugging in an estimated $Q$ without allowance needs additional justification.

This is a conservative proposal for the model-implied parameter. Compare inference-adjusted widths at identical overall coverage and also compare unadjusted population widths. Existing confidence intervals for deterministic model rows do not automatically cover these estimated rows. If the allowances erase the gains, preserve the negative result. For realized-rate targets retain the separate Phase 3 step.

## 8. Integration and falsification plan

1. **Check the theory independently.** Try to break the monotone witness, the single-group clipping proof, the joint weighted test, the exact covariance chord test, and the shifted-score equality. Verify measurability for continuously indexed conditional laws. Check all examples by an independent optimizer before treating them as fixtures.
2. **Start outside the public API.** Use finite population laws with exact conditional probabilities, including discrete atoms. Compare clipping and §5 to a direct joint convex program. For §6, include randomized endpoint mixtures in the reference. Test row relabeling, outcome complementation, extreme compositions, forced point intervals, mean endpoints, zero caps, absent groups and singular covariance. Enforce nestedness as caps increase. A ceiling of .5 for a rate can never bind.
3. **Measure incremental payoff.** Vary composition support, the fraction of deeply mixed precincts, tail mass in returns, distance of candidate means from the DD endpoints, sample size and heterogeneous sizes. Include constant-return strata, a realistic common-shock model, offsetting shocks and designs where an imposed cap is false. Hold the observable law fixed across alternative admissible allocation truths to check interpretation. Report $s_{\min}$, $s_{\rm all}$, interval widths in percentage points, emptiness, coverage, and how often a gain survives uncertainty in $Q$. Calibrate plausible ceilings from separate validation tables when available. Do not choose the ceiling that makes each known answer look best.
4. **Bridge to the package.** Use [rxc_core.R](https://github.com/mdweaver/eiid/blob/eff4a1a/package/eiPartialID/R/rxc_core.R) for the coefficient convention, especially `.rxc_rate()` and `.rxc_target()`. The finite-bank rows are linear for fixed scores and caps. Their coefficients depend on observed returns, so they require separate inference handling from ordinary deterministic rows in [rxc_modules.R](https://github.com/mdweaver/eiid/blob/eff4a1a/package/eiPartialID/R/rxc_modules.R). Review [rxc_api.R](https://github.com/mdweaver/eiid/blob/eff4a1a/package/eiPartialID/R/rxc_api.R) for existing sensitivity and breakdown conventions and [PHASE3](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/PHASE3_inference.md) for target labels. A finite-score implementation can reuse LP machinery. Keep the exact covariance optimizer separate. Record the conditional-law source, assumption, weighting, approximation status and coverage target in metadata.
5. **Decide whether to ship.** Recommend a public sensitivity diagnostic only if plausible caps produce material gains beyond an equally informed baseline across relevant validation designs. Set the application-specific threshold before fitting. If gains require nearly infeasible ceilings, or the ordinary uncertainty allowance dominates, document that limitation and defer. A full covariance estimator needs its own evidence of stability.

### Questions for the reviewer

- Does the sign-redundancy result already appear elsewhere in the project or literature? Which existing unit-level restrictions would invalidate its witness?
- Can a small, prespecified set of linear rows retain most of the exact one-group gain in sparse designs? How much comes from recovering the conditional DD inequalities themselves?
- Which applications supply a defensible independent SD budget, and is a uniform conditional ceiling or a weighted RMS budget more credible?
- Is there enough gain from exact joint covariance, relative to the two SD ceilings, to justify estimating additional nuisance parameters?

Please return a recommendation for each proposal, any counterexamples or proof repairs, and the smallest experiment that would change the recommendation. The immediate decision concerns partial identification. A Bayesian distribution for latent allocations can be evaluated later against these benchmarks.

### Background

The project-specific starting point is [PACKAGE_DESIGN.md, M-SHARP and M-DISP](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/PACKAGE_DESIGN.md). The [earlier second-moment simulations](https://github.com/mdweaver/eiid/blob/eff4a1a/docs/extension/new_avenues/sim_second_moments_output.md) concern a distinct size-dependent propensity model. They provide no direct estimates of the payoff in §§3–7. For the original LCE setup see [Jiang, King, Schmaltz and Tanner](https://gking.harvard.edu/publication/ecological-regression-with-partial-identification/). For related interval-data variance optimization see [Ferson et al., Exact Bounds on Sample Variance of Interval Data](https://www.reliable-computing.org/interval.02/fers.pdf). The derivations here are proposals for independent review. No priority claim is intended.

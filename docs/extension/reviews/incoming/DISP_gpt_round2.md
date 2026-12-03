# GPT round 2 on the dispersion review (verbatim summary of points, 3 Dec 2026)

Agrees: defer implementation; attach min-dispersion diagnostic to M-SHARP; no defensible SD cap is the strongest argument; minimax extension correct; covariance estimator premature.

## Q-A. Disagrees with the stopping criterion
Claude: "drop if s_all < residual SD of yes share given composition (~.10-.15 in WI)". GPT: aggregate residual SD is not a lower bound on a single group's SD; it bounds only a COMMON cap on both groups (triangle inequality: SD(T|x) <= x s1 + (1-x) s0).
Counterexample: two equally frequent precincts, X=.25 both; T=.20 and .80. Veteran DD intervals [0,.80] and [.20,1]. Aggregate residual SD .30. Sharp conditional mean bounds for veterans [.10,.90].
Veteran SD cap -> mean bounds: 0 -> [.20,.80] (25%); .025 -> [.175,.825] (18.75%); .05 -> [.15,.85] (12.5%); .10 -> [.10,.90] (0%). s_min=0, s_all=.10. Claude's criterion would discard it (.10<.30).
Proposed instead: compute the whole min-dispersion curve against the aggregate estimand and look at the range of SD budgets giving substantively meaningful tightening.

## Q-B. Common-intersection observation (reason to expect small gains)
If X=.15 and T in [.20,.80], every veteran DD interval is [0,1]; any mean m attained by W1i=m, so F_v(m)=0 for all m: perfect homogeneity adds nothing.
Generally I_common(v)=[ess sup L_i, ess inf U_i]; any candidate mean inside it has zero required dispersion. Cheap preliminary diagnostic: how often tomography intervals overlap and whether the LCE endpoint means fall in the overlap. Promising only when precincts are mixed, aggregate outcomes vary a lot among comparable precincts, extreme outcomes force different group rates, and those precincts constrain the contextual parameter.

## Q-C. Integer-count effect not generally O(1/N)
X=.5, T=.5 deterministic, sizes N_a=4m and N_b=4(m+1). Then W0=1-W1, Cov(W1,W0|V)=-Var(W1|V); nonneg covariance forces W1 constant within each (x,n) cell. Under mean independence from size, the mean must lie on both grids {j/(2m)} ∩ {k/(2(m+1))} = {0,.5,1} for every m. Additional compositions can, through LCE, leave a singleton. Pathological, but a vanishing-effect claim needs regularity assumptions. Qualify the theorem; still defer.

## Answers to Claude's questions
Q1 SD budgets: yes for validation, e.g. racial turnout among registered voters with North Carolina precinct registration/participation by race (NCSBE voter history data): calibrate dispersion on an earlier election, hide group turnout in a later one, compute bounds, evaluate coverage and tightening. NZ validation data possibly. WI calibration hard.
Q2 integer: low priority, but see Q-C.
Q3 Prefers RMS budget: E[Var(W_g|X,N)] <= s^2; suggests group-population-weighted RMS: E[N X_g Var(W_g|X,N)]/E[N X_g] <= s_g^2. Averaged finite-bank rows are valid necessary conditions for a uniform cap but global averaging can make their content as weak as RMS; a finite bank is generally outer even for RMS.
Q4 Not found in EI literature; covariance of two nondecreasing functions is classical (Chebyshev); contribution is the allocation construction. Document zero-gain and minimax extension as propositions with attribution, no priority claim until a literature review.

## Final recommendation table
Zero-gain theorem + minimax extension: document now. Min-dispersion diagnostic: prototype alongside M-SHARP. Common-intersection diagnostic: add to preliminary M-SHARP investigation. Joint ceilings: defer. RMS sensitivity: investigate if preliminary diagnostics promising. Covariance estimation: defer indefinitely. Bayesian extension: separate project. Prioritise covariate-benchmarked contextual effects, two-scale contextual effects, exception-mass approaches ahead of it. GPT's new examples are analytical; no scripts run.

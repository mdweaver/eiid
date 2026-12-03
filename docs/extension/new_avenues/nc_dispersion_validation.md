# NC turnout validation: dispersion route and M-SHARP Theta_I under pooled LCE (M0)

**Scripts:** `nc_dispersion_validation.py` (`python3 -I nc_dispersion_validation.py RAW_DIR OUT_DIR`) and
`nc_dispersion_validation.R` (Theta_O cross-check with `eiBounds`). No data is committed.
**Context:** `reviews/incoming/DISP_gpt_proposal.md` §§3–6, the DISP review (step 8) and the GPT round 2 reply.
All results are **population plug-in**. The 819 precincts are treated as the population. Q comes from an
N-weighted LS fit of the quadratic E[T|X]. "E[.|bin]" is a weighted average within the bin (weights N X for
group-1 rows, N(1-X) for group-0 rows). There is no sampling uncertainty and no CI, so the finer bins overstate
what an estimator could use.

## Data and population
- NCSBE snapshot of 2026-11-29 (ncvoter/ncvhis), counties Cumberland 26, Durham 32, Forsyth 34, Guilford 41,
  Mecklenburg 60 and Wake 92. There are 2.45M registrants in the 2024 population.
- Population: current-snapshot registrants with status A or I (no S occurred; R and D are excluded) and
  `registr_dt` on or before the registration deadline (2020-10-09 and 2024-10-11). Each person is placed in
  their **current** precinct in both elections. Turnout means a vote record in ncvhis with election_lbl
  11/03/2020 or 11/05/2024.
- **Survivorship bias.** The data omit people who were removed, who died or who left the county. They also omit
  same-day registrants and movers whose county `registr_dt` was reset after the deadline. As a result, 2020
  turnout and 2020 composition describe the 2026 survivors, not the 2020 electorate. The units and truths are
  internally consistent, which is all this validation needs.
- Groups: Black (race_code B) vs everyone else (undesignated race counts as "else"). There are 819 precincts in
  each election, all with N ≥ 200 and 0 < X < 1, so none were dropped. The X hull is [.004, .850] and r = .579.
- 2024 truth: B1 = .7196 and gap (Black − other) = −.0625.

## Rungs on 2024 (B1 = Black turnout; gap = model gap B1* − B0*). Coverage of the 2024 truth
| Rung | kappa set | B1 interval | B1 width | gap width | covers B1 / gap |
|---|---|---|---|---|---|
| Duncan–Davis (package) | – | [.285, .981] | .696 | – | Y |
| 1 Theta_O (Python = `eiBounds` M0, weights n, target model: [.386, .850]) | [−.411, .390] | [.386, .850] | .464 | .635 | Y / Y |
| 2 Theta_I, X 5 bins | same | same | .464 (0%) | .635 | Y / Y |
| 2 Theta_I, X 10 bins | [−.375, .390] | [.406, .850] | .443 (−4.5%) | .607 | Y / Y |
| 2 Theta_I, X 20 bins | [−.365, .390] | [.412, .850] | .437 (−5.8%) | .599 | Y / Y |
| 2 Theta_I, X10×N2 | [−.314, .390] | [.442, .850] | .408 (−12%) | .558 | Y / Y |
| 2 Theta_I, X10×N2, + group-0 rows | [−.314, .323] | [.442, .810] | .369 (−20%) | .505 | Y / Y |
| 3a uniform SD cap .071 (2020 max over 10 bins) | [−.316, .390] | [.441, .850] | .409 (−7.7% vs X10) | .560 | Y / Y |
| 3b RMS budget .056 (2020, NX-weighted) | [−.362, .390] | [.414, .850] | .436 (−1.8%) | .596 | Y / Y |
| 3c oracle uniform cap .102 (2024 truth) | [−.371, .390] | [.409, .850] | .441 (−0.5%) | .604 | Y / Y |
| 4 Sigma by bin from 2020, §6.2 test (base X5) | [−.291, .390] | [.455, .850] | .395 (−15%) | .540 | Y / Y |
| 4' Sigma by bin from 2024 (oracle) | [−.261, .390] | [.473, .850] | .377 (−19%) | .516 | Y / Y |
| 4'' common Sigma from 2020 | [−.301, .390] | [.449, .850] | .400 (−14%) | .548 | Y / Y |

Every dispersion rung, and every group-1 Theta_I, cuts only the **lower** kappa end. The upper end (.390)
is the hull limit from Theta_O, and only group-0 rows move it.

**Reverse direction** (group 1 = non-Black; quantile bins on non-Black population). Theta_O B1 is
[.734, .905] and matches `eiBounds` "notX -> T". Theta_I with X5 gives width .153 (−10%) and X10 gives .130
(−24%), both covering. **X20, X5×N2 and X10×N2 exclude the truth** (X10×N2: width .034, true k is not in the
set). The cause is LCE failure, not dispersion. At the true kappa, the linear mean of the non-Black rate in
the near-all-non-Black bins (x > .94) is .852–.864, while the true rate is .871–.874. In those bins the DD
intervals are tight enough to reject that gap. Fine conditioning turns Theta_I into a specification test, and
LCE fails it at the homogeneous end.

## Diagnostics (main direction, 2024, Theta_I with 10 X bins unless stated)
- **Common intersection** (round-2 check). At the lower endpoint 1/10 bins have the endpoint mean inside
  [max L, min U], and the NX-weighted share of precincts with m1(X_i; k) in [L_i, U_i] is .71. At the upper
  endpoint the figures are 7/10 bins and .99. No dispersion cap can bind at the upper end, so all of the gain
  is at the lower end.
- **Minimum dispersion curve.** S1 = max over bins of sqrt(F_b), centred on m1(X; k). Then s_min = .0067
  (at k = .18), and s_all = .107 at the lower endpoint versus .011 at the upper. The informative cap range is
  [.007, .107). The 2024 true within-bin residual SD reaches .102, almost at s_all, so a correct uniform cap
  gains almost nothing (3c).
- **Per-precinct RMS lower bound** (mean of dist(m1(X_i; k), [L_i, U_i])²). It is valid: it is ≤ the binned
  RMS curve at every k, and at the true k it is .003 ≤ .080, the realized RMS about m1(X; k_true). It keeps the
  level of the curve at the binding end (.048 vs .061) but **none of the cut** at the 2020 budget: the set
  stays at Theta_I's −.375, against −.362 for the binned curve.
- **Objective B** (5 bins; outer box bounds, with the bin treated as one cell at its mean x). At the true k,
  all 15 (bin × {Var W1, Var W0, Cov}) intervals contain the truth. At the lower Theta_I endpoint the Var(W1)
  lower bound exceeds the truth in bins 2–4 (e.g. .0074 > .0064), which correctly flags that endpoint. The
  intervals are wide (Var W1 up to .17 against truths near .006), so second moments are weakly identified.
- **Assumption checks on the true rates** (residual SD of W1 given X within the bin):
  - Not constant across composition. The range is .036–.071 in 2020 and .055–.102 in 2024. Scaling by
    sqrt(m(1−m)) (.11–.20 and .12–.23) does not make it flatter.
  - Does not transfer. The SD rose in all 10 bins, the RMS went from .056 to .078 (+39%), the 2020 uniform
    cap was exceeded in 7 of 10 bins in 2024, and Sigma_11 roughly doubled in the low-X bins. The 2020 caps
    and 2020 Sigma were therefore **false** for 2024, yet they still covered. The truth (k = .165) lies far
    inside the end the caps cut, so coverage here is not evidence that the assumptions hold.
- **LCE checks (kept separate).**
  - The true k (from linear fits of the true rates) is .165 in 2024, inside Theta_O, and .081 in 2020, inside
    [−.179, .175]. Aggregate-matching k is .166.
  - Q from the fit of T is (.641, .611, .874), against (.657, .600, .877) implied by the truth.
  - Nonlinearity: 10-bin true means deviate from linear in x by at most .026 (W1) and .035 (W0).
  - LCE holds well enough for Theta_O but fails under fine conditioning at the homogeneous end (reverse run).

## Verdict
1. M-SHARP (Theta_I) gains are modest for the minority aggregate: −4% to −6% with X bins and −12% to −20%
   with (X, N) cells and both groups' rows. The reverse direction shows that finer cells can **exclude the
   truth** through small (1–2 pt) LCE nonlinearity at the homogeneous end.
2. One-group SD caps that are true (the 2024 oracle) gain under 1%. The 2020-calibrated caps gain 2–8% only
   because they are wrong (too tight), and they covered because the truth sat at the other end.
3. Specified Sigma gives the largest dispersion gain (14–19% over its base), but 2020 Sigma differs greatly
   from 2024 Sigma. This is the fragility the review predicted, so no estimator is warranted.
4. The per-precinct lower bound is valid and cheap but loses the cut. The common-intersection check correctly
   predicts zero gain at one end.
5. Recommendation: keep the dispersion route as a research-only diagnostic, as reviewed. Prioritize LCE
   misspecification (fine-cell exclusions) in step 8 ahead of any dispersion rung.

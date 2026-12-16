# Outside review of the eiPartialID plan: unexplored ways to narrow EI bounds

**Reviewer:** Claude (Fable) | **Date:** 16 Dec 2026 | **Package:** eiPartialID 0.5.0
**Read (skimmed, no proofs checked):** `NEXT_BUILD.md`, `PLAIN_PACKAGE_DESIGN.md`, the module tables of `PACKAGE_DESIGN.md`, Parts 1, 3A and 5 of `NEXT_STEPS_RECOMMENDATION.md`, the summary and §§3, 7, 12.3, 13.2–13.6 of `NEW_AVENUES.md`, `ASSUMPTION_MENU.md` by keyword, `nc_dispersion_validation.md`, the DISP verdict table and `PHASE2e` §9.
**Status of everything below:** ideas only. No derivation was done and nothing was simulated. The toy numbers are hand arithmetic. Citations marked *verify* are from memory.

## 1. Assessment

**The logic is sound.** The plan separates what the counts alone imply (count layer, exact) from what a model of expected rates implies (model layer), never mixes the two in one optimisation, and gives every assumption a label, a dial and a refutability status. The build order follows a sensible rule: proved and cheap first, new data or new theory later. The negative results are a strength: joint contest margins add nothing without an assumption, one aggregate table pins few directions, independent shocks never reveal $K$, non-negative covariance gains nothing. They have already stopped several attractive but empty directions, and the NC check stopped another (dispersion) at low cost.

**Five blind spots.**
1. **Almost every model-layer step still stands on LCE.** B1(M), CAR(Z), M-CONTRAST's hull form, C2 and E4 all inherit straight lines. The NC check found LCE rejected exactly where the data are most informative (nearly homogeneous precincts, a 1–2 point curvature). The plan's answer to non-linearity (M-BERN) is at step 9, after the steps that depend on it.
2. **Rows and units are taken as given.** The plan asks what else is known *about the precinct* (a second-scale composition, covariates, neighbours). It does not ask what else is known *about each person* in the administrative record (party registration, age, vote history, vote method), which can refine the rows or split the units with the composition known exactly.
3. **Dials are benchmarked by covariates, second scales and pre-periods, never by a companion outcome whose truth is known in the same units.** The NC check did this informally for turnout. It is not a module.
4. **The estimand is fixed.** Every target is a rate for the whole group. No output tells the user for which part of the group the data are already nearly conclusive.
5. **Unit covariates enter only through CAR(Z)** ("composition is as good as random given Z"). The weaker and more classical Manski–Pepper use, a covariate in which group rates are *monotone*, is absent from the levels layer (the DiD layer already has MTR, ND and PS).

## 2. Unexplored directions

Ordered roughly by my estimate of value per unit of effort. "Position" refers to the steps in `NEXT_BUILD.md`.

### U1. Companion outcomes with known truth: benchmark and bridge
- **Uses:** a second outcome, in the same units and for the same groups, whose group-by-outcome table is known. Examples: turnout by race or party registration by race where the voter file records race; any outcome with a published cross-tabulation at unit level.
- **Assumption:** the target outcome violates a given rung by no more than $m$ times the companion's violation (curvature, $\kappa$, $\delta$, sign reversals, exception mass). A stronger "bridge" form restricts the target directly: the group gap in the target has the sign of, or is at least a fraction of, the companion gap.
- **Why plausible, how checked:** the same people, places and sorting process generate both outcomes. The violation sizes are *measured*, not assumed, for the companion. The transfer factor $m$ can be checked wherever two companions exist (calibrate on one, test on the other), and across elections.
- **Effect on bounds:** it gives every existing dial a data-based default and a "how many times worse than the companion" reading. Toy: NC turnout truth shows the group means leave a straight line by at most .035 and $\kappa=.165$; a choice analysis in the same precincts then runs LCE with a curvature allowance of $m\times.035$ and reports the breakdown $m$.
- **Literature:** negative-control outcomes (Lipsitch, Tchetgen Tchetgen & Cohen 2010); benchmarking in Cinelli & Hazlett 2020 (already used in the plan for covariates); relative magnitudes (Rambachan & Roth 2023). I know of no EI use.
- **Cost and position:** S–M. No new LP: it is a calibration layer plus one report. Best placed with step 6 (benchmarked dials), and it turns the NC script into a general feature.
- **Overlap:** E4 transfers a table *across areas*; this transfers violation sizes *across outcomes within the same units*. Not in the plan.

### U2. Row refinement by individually observed attributes
- **Uses:** the unit-level joint composition of the target group with a second attribute observed for every person (party registration, age band, sex, past turnout). The outcome is still observed only as unit totals.
- **Assumption:** orderings, floors or similarity on the *auxiliary* dimension, which are far better documented than those on the target dimension. For example: registered Democrats vote Democratic at a rate of at least $a$; or, within a party-registration cell, the groups differ by at most $\delta$.
- **Why plausible, how checked:** party loyalty and age gradients are among the most stable survey findings, and the survey need only support a floor or an ordering, not a level. Where the companion outcome of U1 is known, the same restrictions can be tested exactly.
- **Effect on bounds:** the fine rows carry the restriction; collapsing to the target rows uses the known joint composition. Toy: a precinct has 40 Black voters (36 registered D, 4 R) and 60 others (20 D, 40 R), with 58 Democratic votes. Duncan–Davis for the Black Democratic rate is $[0,1]$. With "registered D ≥ .8, registered R ≤ .2" it is $[.72,.92]$.
- **Literature:** conditioning on covariates in Cross & Manski 2002; the plan's own P-R result (more rows, connected comparisons). Unsure of a direct precedent.
- **Cost and position:** S in the count layer (rows already exist; this is a worked pattern plus a collapse helper), M in the model layer because $\dim K$ grows with the number of rows. With step 3 or step 6.
- **Overlap:** differs from E5(a), which needs the outcome by stratum, and from CAR(Z), which uses unit-level covariates.

### U3. Within-unit splits with known composition (vote method, batches)
- **Uses:** results reported separately within a unit (early, mail, election day; counting batches), with each part's group composition known from the vote-history file.
- **Assumption-free part:** Duncan–Davis on each part, then sum. This is E5(a) with the split as the stratum, so it is covered in name, but the plan does not list it as a standard case.
- **New assumption:** "parallel methods": within a unit, the difference between methods is the same for all groups, up to a tolerance $\gamma$. This is the within-precinct parallel-trends assumption with methods in place of elections, so `eiChange()` machinery should apply nearly unchanged.
- **Why plausible, how checked:** it is doubtful at $\gamma=0$ (method choice differs by group and by partisanship), which is why it must be a dial. It is checkable with the turnout-type companion of U1, with surveys that record vote method, and by an overidentification test when there are three or more methods.
- **Effect on bounds:** toy, one precinct: early 100 voters (80 Black), 75% Democratic; election day 100 voters (20 Black), 45% Democratic. Pooled Duncan–Davis for the Black rate is $[.20,1]$; split, it is $[.55,.95]$ with no assumption. With equal rates across methods the gap is exactly .50; with a common method shift $\lvert\gamma\rvert\le.06$ the gap is in $[.40,.60]$.
- **Literature:** unsure. Mechanically it is the plan's own DiD layer.
- **Cost and position:** S (documentation and an example for the exact part); S–M for the dial, right after the DiD release since it reuses that code.

### U4. Monotone instrumental variables on unit covariates
- **Uses:** a unit covariate $Z$ (income, education, density, lagged overall turnout).
- **Assumption:** each group's mean rate is weakly monotone in $Z$. Nothing is assumed about composition being random given $Z$.
- **Why plausible, how checked:** turnout rising with neighbourhood income within every group is a standard finding. The assumption is refutable when the stratum bounds cross, and it can be tested directly on a companion outcome (U1).
- **Effect on bounds:** compute any existing bound within $Z$-strata, then take running maxima of lower ends and running minima of upper ends. Toy: stratum bounds low $[.30,.70]$, middle $[.50,.90]$, high $[.40,.80]$ become $[.30,.70]$, $[.50,.80]$, $[.50,.80]$.
- **Literature:** Manski & Pepper 2000 (monotone instrumental variables); Manski & Pepper 2018 (bounded variation), already cited in the DiD documents.
- **Cost and position:** S–M. It post-processes stratum bounds; inference is the intersection-bounds problem that the CLR code already addresses. Beside CAR(Z) at step 6, as its weaker alternative.
- **Overlap:** M-N2 is monotonicity in *composition*; this is monotonicity in an outside covariate. Not in the plan for levels.

### U5. A curvature dial on levels, anchored at the homogeneous end
- **Uses:** the fact that near-homogeneous units almost identify one group's rate there (Duncan–Davis is tight), and that the majority group's curve is nearly identified over a wide range.
- **Assumption:** group means have second differences in composition bounded by $c$ (LCE is $c=0$), or a slope bound $L$ away from the anchor.
- **Why plausible, how checked:** it weakens LCE continuously, in the direction NC showed is needed. $c$ can be benchmarked on the nearly identified group, on a companion outcome (NC turnout suggests a few points), and the fine-cell M-SHARP test reports the smallest $c$ the data do not reject.
- **Effect on bounds:** toy with a slope bound: precincts at $x\ge.95$ give the group rate in $[.70,.74]$; with $L=.3$ the mean at $x=.5$ lies in $[.565,.875]$ against a Duncan–Davis range near $[.2,1]$. As $c\to0$ the LCE interval returns; the output is a curve of width against $c$ with a breakdown value.
- **Literature:** bounded-second-derivative classes in Armstrong & Kolesár 2018 and Kolesár & Rothe 2018; homogeneous-precinct analysis in voting-rights practice.
- **Cost and position:** M. Grid LP like M-N2 and M-BERN. I would place it before steps 4 and 6.
- **Overlap:** partly covered. The DiD layer has a baseline-curvature setting (E30), `NEW_AVENUES` §12.3(f) has a slope allowance, and M-BERN relaxes by polynomial degree. What is missing is a single continuous dial on levels with a data-based benchmark.

### U6. The width-against-coverage frontier (choosing the estimand)
- **Uses:** only the margins.
- **Assumption:** none for the frontier. Optionally, "the rest of the group differs from the well-identified part by at most $\delta$".
- **Why useful:** many applied claims (polarised voting, turnout gaps) are already settled for a large part of the group. Reporting only the whole-group range hides this.
- **Effect on bounds:** sort units by their Duncan–Davis width and report the bound for the best-identified share $s$ of the group, for all $s$. Toy: the 35% of the group living in units that are at least 80% that group: $[.70,.76]$; 60%: $[.55,.85]$; everyone: $[.29,.98]$. The $\delta$ version extends the first interval to the whole group as $[.70-.65\delta,\ .76+.65\delta]$.
- **Literature:** overlap trimming (Crump, Hotz, Imbens & Mitnik 2009); homogeneous-precinct analysis is the $s$-small corner.
- **Cost and position:** S. A report on `eiCounts()` output; could ship with step 3. A selection step chosen from the data needs a note for the model-layer version, not for the exact one.
- **Overlap:** M-COUNT gives sub-area totals for areas the user names. The frontier and the $\delta$ extension are not in the plan.

### U7. Shape across ordered outcome columns
- **Uses:** an ordering of the outcome categories (left to right parties; abstain, split, straight ticket).
- **Assumption:** each group's distribution over the ordered columns is unimodal (single-peaked at group level). For transition tables (party at $t$ by party at $t+1$, or party vote by candidate vote): loyalty is the largest cell in its row, and transition rates decline with distance.
- **Why plausible, how checked:** checkable in election studies as an ordering, without trusting survey levels; published electorate tables (NZ) test it exactly.
- **Effect on bounds:** given the mode, the rows are linear; the set is a union over modes, as CR already is. Toy: with three ordered parties a group split (.5, 0, .5) is excluded, so a known small centre share caps the group's combined support for both extremes.
- **Literature:** unsure of an EI precedent; ordered alternatives and stochastic-dominance rows are R6 in the plan's "later" list.
- **Cost and position:** S–M, with R6 if that is ever built. Useful mainly for R×C with $C\ge3$.
- **Overlap:** first-order dominance between groups is R6. Unimodality within a group and distance decay are new.

### U8. Transport the association from a survey, not the rates
- **Uses:** a survey estimate of the group-by-outcome odds ratio with its confidence interval.
- **Assumption:** the survey's odds ratio is right for the population up to a factor, even if its levels are not.
- **Why plausible, how checked:** over-reporting of turnout and non-response distort margins much more than odds ratios, which are unchanged by reweighting rows or columns. Checkable where validated surveys and administrative truth coexist.
- **Effect on bounds:** in a 2×2 aggregate table with known margins the odds ratio fixes the single free cell. Toy: 30% group share, 55% yes, Duncan–Davis $[0,1]$ for the group's rate; an odds ratio in $[5,12]$ gives $[.80,.89]$.
- **Literature:** Wakefield 2004 and Jackson, Best & Richardson 2006 on combining surveys with ecological data; Greiner & Quinn 2010 on exit polls (*verify* venues). Iterative proportional fitting is the same invariance.
- **Cost and position:** S for the pooled 2×2 (a monotone one-parameter problem), M beyond. An option of the odds-ratio dial already in step 1.
- **Overlap:** the plan has survey moments on levels (`ASSUMPTION_MENU` item 4, E6) and an odds-ratio dial without a calibration source. The combination is new. Caution: a pooled odds ratio is not the within-unit one.

### U9. The unit as its own district over time
- **Uses:** a panel in which unit composition changes between elections (migration, cohort replacement).
- **Assumption:** each unit's group rates drift by at most $\delta$ per election, after a common swing.
- **Why plausible, how checked:** swing is more uniform than level. Testable with three or more elections, and directly on a companion outcome.
- **Effect on bounds:** it mirrors M1($\delta$) with time in place of neighbours. Toy: a unit moves from 30% to 50% group share and from .50 to .56 yes. Stable rates give a gap of exactly .30; a drift of .02 per group gives roughly $[.20,.40]$.
- **Literature:** unsure. Related to the plan's FD layer and to excluded composition shifters (§13.6).
- **Cost and position:** M; after step 5, sharing its code. It informs *levels*, which the DiD layer does not.
- **Caveat and overlap:** when composition changes, context changes too (the §13.6 caution applies), and where composition is stable it gives nothing. `PACKAGE_DESIGN` mentions "M1-periods"; if that pools within units over time, this is already covered.

### Ideas I checked and found already covered
- Boundary discontinuities reduce to M1($\delta$) with named neighbours (step 5) when only unit totals exist.
- Instruments and shift-share designs are §13.6, with the correct caution that context moves with composition.
- Cross-contest consistency is C2, C3's ordering form and M-CVR; outcome nesting is §12.3(d).
- Data combination in the Fan–Sherman–Shum sense is E5(c). Unknown turnout by group as a set-valued composition belongs to "uncertain totals".

## 3. Demote or promote

- **Promote M-SHARP's fine-cell check, renamed as an LCE specification test** (step 8 → before step 4). NC showed that this is its real use, and steps 4 and 6 depend on the answer.
- **Promote a curvature relaxation** (U5 or M-BERN, step 9 → before step 4), for the same reason.
- **Promote "validate on a known-truth outcome" to a standing gate** for every new rung, beside the proof and code reviews. The NC run was cheap and decisive.
- **Promote the exact stratified rows (E5(a))** from a feature inside step 1 to a documented standard case (vote method, U3).
- **Demote CAR(Z)-δ relative to its weaker neighbours** (U4, U2): "composition as good as random given Z" is hard to defend with sorted populations, and its test sees little (§14.3).
- **Demote C2** until its overidentification test has been run on one real multi-contest data set; "context acts the same up to level and scale" is strong.
- **Demote the M-SHARP estimator, the dispersion and covariance routes, and integer theory outside the TU classes**: agree with their current low status; I would stop spending review effort on them.
- **Keep** M-CONTRAST, M-EXCEPT and M1($\delta$) neighbours where they are: cheap, exact or nearly so, and independent of LCE in their count-layer forms.

## 4. Shortlist

1. **U1, companion outcomes with known truth.** It gives every existing and planned dial a measured default, tests every other idea here, and needs no new optimisation.
2. **U2 with U3, refine rows and split units using what the administrative record knows about each person.** The exact parts are free of assumptions and the assumptions that add to them (party loyalty floors, parallel methods with a tolerance) are better documented than anything about the target groups.
3. **U5, a curvature dial on levels, with the LCE specification test moved ahead of steps 4 and 6.** It answers the one failure the real-data check actually found.

Next in line: U6 (the frontier, almost free) and U4 (monotone instrumental variables).

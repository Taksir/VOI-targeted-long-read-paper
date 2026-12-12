# Theory status

Update 2026-12-11: S2.8 refuted also for B = I, S2.6 not proved in either direction (the S2.4 'lower half' remark was wrong), S2.4 does not cover the estimator prior alpha = 1.05, S3.8b proof replaced, S4.5b proved. Check script: `tests/theory/exact_examples.py`.

Updated 2026-12-10 (stopping rule added). PDF: `theory/main.pdf`. Own numerical checks: `theory/checks/run_checks.py`
(34 of 34 pass, output in `results/theory_checks/`) and `theory/checks/stopping_checks.py` (stopping rule, 32 checks,
`results/theory_checks/stopping_*.tsv`). Independent check: the numerical checks (S1 to S4) and numerical-check round 2 (S5; its findings are fixed, see item 9 below). Printable counterexamples for refuted claims: `theory/checks/counterexamples.py`.

| Statement | Status | File | Open points |
| --- | --- | --- | --- |
| S1.1 column sums | PROVED | 01_model.tex | |
| S1.2 identifiability, ker A in 1-perp | PROVED | 01_model.tex | converse of (c) for the joint nonlinear model not claimed |
| S1.3 Fisher information per read (known, IQSeq) | PROVED | 01_model.tex | setup only |
| S1.4 theta/phi change of coordinates | PROVED | 01_model.tex | |
| S1.5 K depends on class granularity, information does not | PROVED | 01_model.tex | |
| S2.1 exact one-read decrement (Gaussian working model) | PROVED | 02_voi.tex | exact only inside the working model |
| S2.2 Fisher-form risk nonincreasing and convex in n | PROVED | 02_voi.tex | |
| S2.3 Fisher form <= expected observed-update risk | PROVED | 02_voi.tex | |
| S2.4 van Trees lower bound on the Bayes risk | PROVED | 02_voi.tex | needs a prior that vanishes on the boundary |
| S2.5 Bayes risk nonincreasing; Dirichlet closed form | PROVED | 02_voi.tex | |
| S2.6 Bayes risk ~ Fisher form as reads grow | NOT PROVED | 02_voi.tex | BvM gives TV convergence; variance convergence (uniform integrability) not proved |
| S2.7 no pathwise diminishing returns | PROVED (refutes stronger claim) | 02_voi.tex | |
| S2.8 discrete convexity under observed updates | REFUTED, also for B = I (2026-12-11 exact instance, second difference -4.669383) | 02_voi.tex | fails at n = 0 even with W = I (8 of 20000 random class matrices; worst second difference about -9.00, relative -0.080, stable to 4 significant digits since cond(J0) = 132); reproduced by numerical-check round 2; no violation for B = I or the toy genes |
| S3.1 Loewner sandwich with p_min, p_max | PROVED | 03_kvalue_link.tex | |
| S3.2 tangent singular value vs sigma_T(A) | PROVED | 03_kvalue_link.tex | needs sigma_T^2 S < T |
| S3.3 worst-direction variance vs K, depth, abundance | PROVED | 03_kvalue_link.tex | conjectured formula: upper side right, lower side needs 1/c_A^2 |
| S3.4 rank-deficient A: K finite, value of information does not decay | PROVED | 03_kvalue_link.tex | |
| S3.5 K^4 / depth^2 scaling with slack Q | PROVED | 03_kvalue_link.tex | Q can be large; lower bound void if long reads miss a direction |
| S3.6 pairwise agreement and disagreement conditions | PROVED | 03_kvalue_link.tex | |
| S3.7 three divergence families (depth, truncation, rank) | PROVED | 03_kvalue_link.tex | (b) shown by exact computation on toy genes |
| S3.8a scalar rule n1/n2 vs (K1/K2)^2 | PROVED (scalar model) | 03_kvalue_link.tex | |
| S3.8b same rule for matrices | REFUTED | 03_kvalue_link.tex | proof replaced 2026-12-11: genes A/B with equal n_S and I_L (the alt5/alt3 pair did not meet the premise) |
| S4.1 water-filling (KKT) | PROVED | 04_allocation.tex | |
| S4.2 integer reads: greedy optimal for unit costs; rounding bound | PROVED | 04_allocation.tex | |
| S4.3 panel = max over capacities of knapsacks | PROVED | 04_allocation.tex | |
| S4.4 panel gain not monotone, not sub- or supermodular | PROVED (counterexamples) | 04_allocation.tex | |
| S4.5a NP-hard for two-piece linear convex risks | PROVED | 04_allocation.tex | Subset Sum reference to verify at writing |
| S4.5b complexity for the Fisher family | PROVED (weakly NP-hard, scalar Fisher form; 2026-12-11) | 04_allocation.tex | Subset Sum reduction, exact check on 6,469 instances |
| S4.6 (1-eps)/(1+delta) scheme, 1/(2(1+delta)) ratio rule, pseudo-poly DP | PROVED | 04_allocation.tex | knapsack FPTAS reference to verify at writing |
| S4.7a threshold rule for the relaxation | PROVED | 04_allocation.tex | |
| S4.7b threshold structure of the exact panel | REFUTED | 04_allocation.tex | |
| S4.8 forward greedy has no constant factor | PROVED | 04_allocation.tex | |
| S5.1 1/R concave (R R'' >= 2 R'^2), hyperbolic envelope | PROVED | 05_stopping.tex | text corrected after numerical-check round 2: in the scalar family (b) is strict, only the differential forms and (a) are equalities; no later result used the wrong form |
| S5.1c run-level shape lemma (R_S R_S'' >= 2 R_S'^2 for a fixed-share sum) | PROVED | 05_stopping.tex | proof from the stopping replay, checked and recorded; makes S5.2, S5.4, S5.5 valid at run level |
| S5.2 oracle stopping point (continuous, batch grid, scalar closed form, free allocation = S4.1 with priced budget) | PROVED | 05_stopping.tex | |
| S5.3a-e capture: share-weighted run stop; run vs gene stop agree iff n_g*/w_g constant; price of capture; nested panels; myopic redesign = knapsack family | PROVED | 05_stopping.tex | (c) closed form only for a_g = 0; (d) assumes free redesigns |
| redesigns with a fixed cost (remark after S5.3) | open question, no statement | 05_stopping.tex | not testable as phrased, so moved from S5.3(f) to a remark |
| S5.4 first-order plug-in regret (any decision set; sequential rule; Chernoff depth bound) | PROVED | 05_stopping.tex | bound is of order one at the regime boundary sd/theta = 0.2; (e) now states its scope: read types linear in the loss coordinates (short reads only with equal effective lengths); unequal lengths are a remark |
| S5.5 second-order regret at the planned point, eta^2 R / 2 | PROVED | 05_stopping.tex | explicit eta only in the scalar family; general genes rely on simulation |
| S5.6 Delta_1 rule stops earlier by a second-order amount, q^2 R / 2 | PROVED | 05_stopping.tex | |
| S5.7a-c Bayes one-step rule: Dirichlet closed form; monotone-case lemma; stop set not closed | PROVED | 05_stopping.tex | |
| S5.7d one-step Bayes rule is optimal | REFUTED | 05_stopping.tex | exact DP; loss small (worst 2.6e-4 relative) |
| S5.7e bound on the loss of the one-step Bayes rule | OPEN | 05_stopping.tex | |
| S5.8 adaptive sampling accept rule (v_g/t_g >= r*) and run stop (r* < lambda') | PROVED | 05_stopping.tex | value of a rejected prefix taken as 0; (c) now a precise statement about the integral, the fluid-limit reading is a remark |

## Points for the paper

1. Does the theory predict a real gap between the K ranking and the value ranking? Yes, in three regimes:
   depth differences larger than K^2 differences (S3.7a, S3.8a), 5'-end differences under strong truncation
   (S3.7b), and genes not identifiable from short reads, where K stays finite or even equals 1 (S3.4). It also
   predicts agreement for pairs whose K differ by more than Q^(1/4) at similar depth (S3.6c). How often each
   regime occurs is answered by the rankings, the simulation and the SG-NEx experiment.
2. For capture panels, the right per-gene index is not the first-read value but `h_g(mu)/w_g`, which divides by
   expression times capture efficiency (S4.3, S4.7). Simulation baselines must use the capacity grid of S4.6, not
   plain forward greedy (S4.8).
3. K depends on how regions are defined (S1.5). The rankings must compute K with miniQuant's region definition to
   compare with miniQuant's values.
4. Result 4 (stopping rule) is done in the stopping-rule theory. See the section below.

## Stopping rule (result 4)

File `theory/05_stopping.tex`; statements S5.1 to S5.8 in `theory/statements.md`; checks
`theory/checks/stopping_checks.py` (32 checks; outputs `results/theory_checks/stopping_checks.tsv`,
`stopping_examples.tsv`, `stopping_sim.tsv`). Prior work: `theory/00_prior_results.md`, section 6.

1. Oracle (S5.2): with known usage, stop where the marginal value per read falls to `lambda c`. Convexity (S2.2)
   makes this optimal, and the batch rule is optimal on the batch grid. For several genes with steerable reads it is
   water-filling (S4.1) with `lambda` as the budget's multiplier.
2. New shape lemma (S5.1): `1/R` is concave for every Fisher-form risk. It gives the decay rate of the marginal value
   that the regret bounds need.
3. Regret of the plug-in rule: first order (S5.4), `2 eps/(1 - eps)` relative, with `eps` the class-probability error,
   `O(sqrt(log(CK/delta)/(depth p_min)))`; second order at the planned point (S5.5), `eta^2/2` of the risk, with
   `eta` the relative error of the marginal value at that point. At the boundary of the regime of the numerical checks (sd/theta = 0.2)
   the first-order bound is of order one, so only the second-order form and the simulation give useful numbers there.
4. Low-depth regime: the exact one-read value `Delta_1` stops earlier than `Delta`, and inside the regime the two
   differ by less than 0.0008 R (S5.6). Outside it, use the Bayes one-step value. Its stop set is not closed (S5.7c),
   so the classical optimality argument fails; exact DP shows it is not optimal (S5.7d) but loses little (worst
   2.6e-4 relative in the cases computed), and both sequential rules beat the best fixed depth (by up to 5.5%).
5. Capture (S5.3): stopping per gene and stopping the run differ. A fixed-panel run stops when the share-weighted mean
   of the marginal values reaches `lambda c`; the two agree only if `n_g*/w_g` is constant on the panel. Price of a
   fixed panel (scalar, `a_g = 0`): `sqrt(W sum u_g/w_g) / sum sqrt(u_g)`. With free redesigns, nested panels dropped
   in order of `n_g*/w_g` reach the gene-level optimum exactly; "stop gene g" becomes "drop g from the next panel".
6. Adaptive sampling (S5.8): accept a read from gene g iff `v_g/t_g >= r*` (BOSS-RUNS rate objective, with
   gene-specific lengths); stop the run when `r* < lambda'`.
7. S2.8 is refuted in general (also with W = I). It is not used by any S5 statement. S2.6 blocks no S5 statement;
   it blocks only reading the Fisher-form oracle as the Bayes oracle at high depth.
8. Simulation on five toy genes (1200 runs): the first-order bound held in every run; mean relative regret at most
   7.5e-3 in every setting (`results/theory_checks/stopping_sim.tsv`).
9. Numerical-check round 2 (independent check of S5) found one text error (equality in S5.1(b) for the scalar family; it
   is strict) and three items it could not test (S5.3f, S5.8(c), short-read part of S5.4(e)). All four are fixed:
   S5.1 text corrected; S5.3f is now a remark (open question); S5.8(c) is a precise statement with a remark for its
   fluid-limit use; S5.4(e) states that it covers short reads only with equal effective lengths. The S2.8 values are
   now given to the stable 4 significant digits, with full-precision inputs in `stopping_examples.tsv`.
10. Stopping replay (`results/stopping/summary.md`): the run-level use of S5.5 needed S5.1 for a share-weighted sum.
   The replay's Cauchy-Schwarz proof is correct and is now S5.1c (own check added). Three remarks added to
   05_stopping.tex, with no statement changed: S5.4(c) held but is too loose to use (median regret/bound <= 0.0025);
   the S5.6 exact one-read rule stops earlier but did not lower the realised loss, so S5.6 is not advice to use
   Delta_1 at low depth; below the pilot every rule stops at the pilot, which is the lambda c m term of S5.4(e).
11. Review of the theory files. All findings were agreed and fixed (no statement weakened without
   saying so):
   - 2: S5.4(e) now names both conditions in the statement (empirical-class-frequency plug-in; short reads only with
     equal effective lengths) and the grid oracle. New remark "MAP plug-in": (b)-(d) hold for it with measured a, b,
     and long-read class ratios are bounded by isoform ratios; no depth rate is proved for the MAP rule.
   - 8: the number of short-read classes is now C_S (was S, which also named the panel) in 01, 03 and statements.md.
   - 9: S3.3 and S3.5 state that they are in phi-tangent coordinates; S3.3 gives the conversion to theta coordinates
     via the Jacobian of S1.4 (factor ||M||^2, ||M^-1||^2; M = I for equal effective lengths).
   - 10: S5.3(b) special case corrected (agreement holds when all panel genes have n_g* = 0).
   - 11: S2.4 now assumes finite prior-averaged information (Dirichlet: all alpha > 1).
   - 12: printed, rounding-safe counterexamples for S2.7, S4.4(b), S4.4(c), S4.7(b) from
     `theory/checks/counterexamples.py` (`results/theory_checks/counterexamples.tsv`). The old S4.7(b) text quoted
     an instance that did not match the stored check output; replaced.
   - 13: S3.4 example "combo" now gives all exon coordinates, isoform and effective lengths, and the region matrix
     used (K = 8.1928; class matrix K = 5.594).
   - 14: S3.7(a) sentence rewritten.
   - 15: S5.4(c) and (e) say that n* is the oracle on the decision grid; (c) holds for any increasing grid.

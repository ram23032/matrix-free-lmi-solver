# R1 - Skeptical reviewer (round 1)

Scope covered so far: short window `T30_t00`, N = 10, 12, 16, 20, 24 (baseline_full + lowrank_dump).
**PENDING** (data not produced yet when this was written, 2026-11-17 ~10:20): short window N = 32, 48
(lowrank_dump + baseline_aonly), every `lowrank_orig_*` file, the baseline_aonly vs baseline_full
identity at N = 16, 20, 24, the whole paper window `T200_t020` (incl. N = 24 default rho vs rho = 1e8),
`T30_t0m1`. All scripts process whatever exists and can just be re-run (see section 3).

All numbers below come from `verification/results/*_skeptic.csv`, written by the scripts in
`verification/scripts/skeptic/`. None of my code calls or copies `lowrank_lmi.m` helpers. Every
check uses the BASELINE's stored `A` (from `baseline_full_*.mat`) unless the row says otherwise.

Checker definitions: `sk_check.m` = double precision, no allowance. `sk_exact.m` = same constraints
recomputed with 50-digit `vpa` arithmetic, taking the stored doubles of P, A, gamma as exact
numbers (so the SIGN of a margin of 1e-16 is decided; high-precision floating point, not interval
arithmetic). `sk_repair.m` / the repair block in `test_b_exact.m` = rigorous repaired gamma.

## 1. Findings

| # | Severity | Where | Finding | Status |
|---|---|---|---|---|
| F1 | minor | `lowrank_lmi.m:108-110,122-123` | **Every low-rank P fails Eq. (24) STRICTLY**: some lambda_min(P_j) is below 1. Exact (50-digit) values of min_j(lambda_min(P_j) - 1): N=10 -1.01e-16 (1 step), N=12 -2.83e-16 (1 step), N=16 -2.78e-15 (16 of 30 steps), N=20 -2.04e-15 (30/30), N=24 -2.37e-15 (30/30). Double precision gives -6.66e-16, -3.33e-16, -8.22e-15, -4.88e-15, -6.22e-15. It is in the stored matrix, not only in the eigen-solver: `I + U*S*U'` followed by `(Pv+Pv')/2` loses the exact identity floor. The code's `valid` flag passes it through `tolP = 1e-12` (line 122). Rigorous repair (scale all P_j by 1/min lambda_min, which multiplies every M_j by a positive number) moves gamma by < 1e-13 relative: repaired gamma = 178.001433362782, 85.6624364203375, 36.0291057771261, 32.167814200096, 31.2313878883808 (same as reported to 13+ digits). Consequence: the reported gamma is correct as an upper bound after a negligible repair; the claim "lambda(P_j) in [1, gamma]" (report Table 1 caption) is literally false at the 1e-15 level. | confirmed (test b, `test_b_exact_skeptic.csv`) |
| F2 | note | `lowrank_lmi.m:114,411-442` (S1) | The code's `build_A` is NOT bit-identical to the baseline's A_j, but agrees to max |dA| = 9.8e-15 .. 3.7e-14 (relative 7.9e-15 .. 2.9e-14), always in the velocity block. Using the baseline's A instead of the code's changes max eig M_j by at most 6.4e-14 (N=12); the thinnest margin found is -2.53e-10 (N=12, j=29), i.e. 36x .. 918x larger than the a-priori bound 2*norm(dA_j)*norm(P_j). The final check therefore gives the same verdict with either A. The report's "-4e-12" margin is not reproduced in any case checked so far (thinnest: -2.53e-10); it must come from N >= 32 or from another run (PENDING). | S1 refuted for N <= 24 (test a) |
| F3 | note | S3, `lowrank_lmi.m:121` | gamma = max eig of the velocity block only. On the full-size P (vorticity block = I, eig 1 < gamma) my checker finds max_j lambda_max(P_j) - gamma = 0 in double and -1.3e-14 .. -2.8e-16 in exact arithmetic for every case. gamma is a valid box bound. | S3 refuted (test b) |
| F4 | note | S4, `lowrank_lmi.m:40-44` | The baseline's A_j have exactly zero off-diagonal (v/omega coupling) blocks: nnz = 0 in all 30 matrices for N = 10..24 (kz = 0 makes `Lc = b*diag(...)` exactly zero, and V is block diagonal). The 1e-13 tolerance never has to decide anything for kz = 0. It WOULD matter for kz != 0 (not tested; outside the report's runs). | S4 refuted for kz=0 (test a) |
| F5 | note | time indexing | A_j corresponds to t_j = t0 + j*dt, j = 1..K, K = 30 in both codes. Recovered from the vorticity diagonal with my own base-flow series (`sk_Useries.m`, independent of both codes): max |t_fit - t_j| = 2.7e-5 (N=10) .. 1.7e-7 (N=20,24); consecutive spacing 1 +- 3e-5; real part of the diagonal matches -(2/dx^2 + kx^2)/Re to 5.6e-17. No off-by-one between code and baseline. Both omit t = t0 (the paper's Eq. 24b index starts at i = 0): that is a baseline-vs-paper question, identical in both codes. | confirmed same indexing (test a, `test_a_times_skeptic.csv`) |
| F6 | major (against the requirement, not the code's validity) | S8, report Table 2 | At N = 24 the baseline's OWN P is strictly feasible in 50-digit arithmetic (min eig P - 1 = +5.36e-9, max eig P - tt = -1.11e-7, max eig M = -3.60e-9), so 31.239272257789 is a rigorous upper bound. The low-rank P gives 31.2313878883808 after the F1 repair. **Both are valid upper bounds; neither is "wrong" as a bound.** They differ by 2.5e-4 relative (31.24 vs 31.23 at 4 significant figures), so the requirement "gamma matches the direct solve to 4 significant figures" FAILS at N = 24 as stated. Which is closer to the optimum depends on the low-rank lower bound 31.231347768 (LB), which I did NOT verify (the dual certificate is someone else's test); if LB is valid, the direct solve is 7.9e-3 above the optimum. The same pattern at N = 16 (36.0301370 vs 36.0291058, 2.9e-5 rel, agree at 4 figures) and N = 20 (32.1688031 vs 32.1678142, 3.1e-5 rel, agree). N = 32 PENDING (no baseline_full at N = 32 is planned). | confirmed (test b) |
| F7 | minor | `lowrank_lmi.m` STEP 1 at small N | At N = 10 the bracket is wide: LB 177.800026, gamma 178.001433, gap 1.13e-3, so the code does not certify 4 figures there (all three start steps hit the 10000-iteration cap, log `lowrank_dump_N10_T30_t00.log`). gamma itself agrees with the baseline 178.003012 to 8.9e-6. N = 10 is outside the report's tables. | confirmed (data) |
| F8 | note | S2, `lowrank_lmi.m:122-123` | For the short window the allowance actually used is <= 8.2e-15 against tolP = 1e-12; harmless here. In the paper window tolP = 100*eps*gamma ~ 2.7e-9 at gamma ~ 1.2e5, which would accept lambda_min(P_j) = 1 - 2.7e-9; the repair cost of that is 2.7e-9 relative, still harmless for 4 figures, but the flag is then a tolerance verdict, not a strict one. | short window: tolerance-only, harmless; paper window PENDING |
| F9 | suspected | S5, rho / safety margin | Not observable in the short window: SDP slack never mattered (my margins are all negative, thinnest -2.53e-10). Default-rho vs rho = 1e8 in the paper window PENDING. | suspected, untested |
| F10 | note | report Table 1 / `Test/lowrank_results.csv` | The data reproduce the author's LB and gamma bit-for-bit to the printed digits for N = 16, 20, 24: LB 36.0290522127208 / 32.1677490680235 / 31.231347768052, gamma 36.029105777126 / 32.1678142000959 / 31.2313878883807 (identical to the 15 digits in `lowrank_results.csv`). Start steps 15, 16, 16 as the report says. Table 2 direct gammas 36.030137, 32.168803, 31.239272 reproduced (36.0301372874, 32.1688034655, 31.2392723686). | confirmed |
| F11 | note | baseline itself | `transcient_growth_new.m:138-145` scales the LMI by Re (E = Re*I, A_new = Re*A), i.e. multiplies M_j by Re^2 = 2.5e5: equivalent constraint, but MOSEK's absolute tolerances then act on a scaled problem. Line 156 computes `eig_min(j1)` from `P{1}` for every j1 (bug, output unused). Neither affects my checks (I use unscaled A and every P_j). | confirmed by reading |

Overall verdict so far (short window, N <= 24): the code solves Eq. (24) with the baseline's A_j; its
gamma is a valid upper bound **after** a repair that changes it by < 1e-13 relative (strict FAIL,
tolerance-only PASS at <= 8.2e-15). No hidden reformulation, wrong A_j, dropped constraint,
off-by-one or wrong K was found. The 4-figure match with the direct solve fails at N = 24 because
the direct solve's own feasible P gives a larger (worse) bound.

## 2. Tests I own

### Test a - A_j comparison (`test_a_Acompare.m` -> `test_a_skeptic.csv`, `test_a_baseline_skeptic.csv`, `test_a_times_skeptic.csv`)

| case | K base/code | max abs dA | rel dA | where (j, block) | max change of max eig M (code A vs base A) | offdiag nnz base/code | rel<=1e-10 | + test b strict | + test b tolerance |
|---|---|---|---|---|---|---|---|---|---|
| N=10 | 30/30 | 9.77e-15 | 1.04e-14 | j=4, vv | 4.06e-14 | 0/0 | PASS | FAIL | PASS |
| N=12 | 30/30 | 1.70e-14 | 1.71e-14 | j=5, vv | 6.39e-14 | 0/0 | PASS | FAIL | PASS |
| N=16 | 30/30 | 8.44e-15 | 7.88e-15 | j=4, vv | 2.04e-14 | 0/0 | PASS | FAIL | PASS |
| N=20 | 30/30 | 1.31e-14 | 1.13e-14 | j=4, vv | 1.34e-14 | 0/0 | PASS | FAIL | PASS |
| N=24 | 30/30 | 3.73e-14 | 2.86e-14 | j=1, vv | 1.40e-14 | 0/0 | PASS | FAIL | PASS |
| N=32, 48 short; paper window | - | PENDING | | | | | | | |
| aonly == full bitwise (N=16,20,24) | - | PENDING (aonly files not yet produced for those N when run) | | | | | | | |

Pre-registered criterion = "rel <= 1e-10 AND test b passes with the baseline's A_j": FAIL on the
strict reading (because of F1), PASS on the tolerance-only reading. K = 30 and t_j = j (j = 1..30):
PASS for all five N.

### Test b - independent checker (`sk_check.m`, `test_b_checker.m`, `test_b_exact.m` -> `test_b_skeptic.csv`, `test_b_perj_skeptic.csv`, `test_b_exact_skeptic.csv`, `test_b_exact_perj_skeptic.csv`)

Low-rank P (dump files), baseline A. "dbl" = double precision, "exact" = 50 digits.

| N | gamma reported | min(eigP-1) dbl / exact | max(eigP-gamma) dbl / exact | max eig M (j) dbl = exact | code's maxeigM | STRICT | TOL-ONLY (size) | repaired gamma (exact) |
|---|---|---|---|---|---|---|---|---|
| 10 | 178.001433362782 | -6.66e-16 / -1.01e-16 | 0 / -1.3e-14 | -4.79e-09 (29) | -4.79e-09 | FAIL | PASS (6.7e-16) | 178.001433362782 |
| 12 | 85.6624364203374 | -3.33e-16 / -2.83e-16 | 0 / -2.8e-16 | -2.53e-10 (29) | -2.53e-10 | FAIL | PASS (3.3e-16) | 85.6624364203375 |
| 16 | 36.029105777126 | -8.22e-15 / -2.78e-15 | 0 / -5.2e-15 | -2.10e-09 (29) | -2.10e-09 | FAIL | PASS (8.2e-15) | 36.0291057771261 |
| 20 | 32.1678142000959 | -4.88e-15 / -2.04e-15 | 0 / -1.9e-14 | -1.63e-09 (29) | -1.63e-09 | FAIL | PASS (4.9e-15) | 32.167814200096 |
| 24 | 31.2313878883807 | -6.22e-15 / -2.37e-15 | 0 / -1.8e-14 | -3.12e-09 (29) | -3.12e-09 | FAIL | PASS (6.2e-15) | 31.2313878883808 |
| 32, 48, paper window, orig files | PENDING | | | | | | | |

Asymmetry of every stored P_j: 0 (exactly Hermitian). count(P) = K = 30 in all cases. The code's
`out.valid = 1` and `out.maxeigM` agree with my max eig M to < 1e-13. No dynamics LMI is violated in
any case, in double or in exact arithmetic; only P_j >= I is, by <= 2.8e-15 (exact). Repair = scaling
only; the identity-shift branch was never needed (derivation in `sk_repair.m` header: with h_j =
lambda_max(A_j + A_j'), P_j + c_j I keeps M_j <= 0 iff c_j (1 - dt h_j) >= c_{j+1} + dt eps_j, valid only
if dt h_j < 1; a Lyapunov-shift fallback is implemented for the other case).

Baseline's own P (vv_P, vv_tt), baseline A:

| N | vv_tt | min(eigP-1) exact | max(eigP-tt) exact | max eig M exact (j) | STRICT (exact and dbl) | rigorous gamma = max lambda_max(P_j), rounded up |
|---|---|---|---|---|---|---|
| 10 | 178.003011906 | +7.0e-09 | -1.41e-06 | -4.87e-09 (29) | PASS | 178.003010500492 |
| 12 | 85.6635279185 | +2.18e-08 | -1.16e-06 | -1.74e-08 (29) | PASS | 85.6635267539436 |
| 16 | 36.0301372874 | +1.05e-08 | -2.88e-07 | -9.80e-09 (29) | PASS | 36.0301369991584 |
| 20 | 32.1688034655 | +1.34e-08 | -3.82e-07 | -1.33e-08 (29) | PASS | 32.168803083059 |
| 24 | 31.2392723686 | +5.36e-09 | -1.11e-07 | -3.60e-09 (29) | PASS | 31.239272257789 |

(Despite MOSEK reporting "Viol. con: 8e-05 / 4e-04" in the baseline logs, the stored P is strictly
feasible. Suspected, not tested: MOSEK's figure refers to its internal Re^2-scaled conic form, not to
Eq. (24) in the original scaling. So the report's explanation "MOSEK stops short" holds only in the
sense of optimality: the direct solve's P is feasible, and its objective is not optimal.)

S8 answer: **both 31.2393 and 31.2314 are backed by a feasible P** (baseline: strictly; low-rank: after
a 2.4e-15 scaling). 31.2314 is the smaller valid upper bound; 31.2393 is not wrong as a bound but is
not the optimum to 4 figures.

### Test e - the checker must be able to fail (`test_e_mutation.m` -> `test_e_skeptic.csv`, `test_e_sharpness_skeptic.csv`)

Base = repaired low-rank answer (passes strictly), so each detection is caused by the mutation.
Run for N = 10, 12, 16, 20, 24 (required: 16, 24).

| mutation | N=16 violation found | N=24 violation found | PASS |
|---|---|---|---|
| (1) P_j * 0.999 | min eig P - 1 = -1e-3 (j=1) | -1e-3 (j=2) | PASS |
| (2) gamma * 0.999 | max eig P - gamma = 0.036 (j=15) | 0.0312 (j=16) | PASS |
| (3a) A_{j+1} for A_j | max eig M = 0.163 (j=2) | 0.0796 (j=18) | PASS |
| (3b) A_{j-1} for A_j | max eig M = 0.108 (j=2) | 0.100 (j=20) | PASS |
| (4) P_{j+1} + 1e-6 I, j=1 | none (margin of M_1 = -0.0169; mutated P is FEASIBLE) | none (margin -0.0165, feasible) | FAIL by the letter, correct behaviour |
| (4) j=15 | max eig M = 9.4e-7 (j=15) | max eig P - gamma = 1e-6 (j=16) | PASS |
| (4) j=29 | max eig M = 9.98e-7 (j=29) | 9.97e-7 (j=29) | PASS |
| (5) dt = 0.5 | max eig M = 2.37 (j=18) | 2.34 (j=15) | PASS |
| (5) dt = 2 | max eig M = 3.31 (j=1) | 2.63 (j=1) | PASS |
| (6) P reversed | max eig M = 21.4 (j=1) | 12.7 (j=29) | PASS |
| (7) thinnest margin: P_30 + 2*abs(margin_29)*I | max eig M = 2.1e-9 (j=29) | 3.12e-9 (j=29) | PASS |
| (7b) drop P_K | count 29 vs 30 | count 29 vs 30 | PASS |

Same result at N = 10, 12, 20. The pre-registered criterion "checker fails on every mutation" is
ill-posed for mutation (4) at early j: adding 1e-6*I to P_2 raises lambda_max(M_1) by at most 1e-6
while M_1's margin is -0.017, so the mutated P still solves Eq. (24) and a correct checker must pass
it. I did not change the criterion; that row reads FAIL in the CSV with `should_fail = 0`.

Sharpness: the smallest gamma shrink detected is delta = 1.0e-15 .. 1.33e-15 (largest undetected
7.5e-16 .. 1.0e-15; grid factor 1.33): the low-rank max eig P equals gamma to the last bit. Smallest
mutation-(4) eps detected, by j (grid factor 1.33): at j = 29 it is 2.37e-9 (N=16, margin 2.10e-9),
3.16e-9 (N=24, margin 3.12e-9), 3.16e-10 (N=12, margin 2.53e-10); at j = 1 ~0.0178 (margin 0.017). I.e.
the checker detects a perturbation as soon as it exceeds the true margin, to within the grid.

## 3. Not run / pending, and why

- Not available yet (queue): short window lowrank_dump N = 32, 48; all lowrank_orig files (so
  orig-vs-dump `isequal` of LB/gamma/P/U is not done); baseline_aonly N = 16, 20, 24 (identity with
  baseline_full not done; N = 32, 48 aonly arrived after my last run); all paper-window files (Table 3,
  rho default vs 1e8, tolP behaviour at gamma ~ 1e5); `T30_t0m1`.
- To complete: `cd verification/scripts/skeptic`, then `test_a_Acompare; test_b_checker; test_b_exact; test_e_mutation`.
  All are light in double precision. `test_b_exact` in vpa costs ~ K*n_block^3: ~2.5 min for a
  baseline N = 24 file; paper-window N = 48 low-rank (K = 180, block 46) is estimated at ~10 min and
  the baseline_full paper-window files (full 2(N-2), K = 180) longer; set `sk_maxcost` to skip if
  needed. Results are cached in `data/skeptic_exact_*.mat`.
- The low-rank LOWER bound (dual certificate) was not checked by me; F6's statement about which value
  is closer to the optimum depends on it.

## 4. Questions / challenges for the other reviewers

1. Whoever checks the dual certificate: is LB = 31.231347768 (N = 24) a rigorous lower bound when
   recomputed from `dual.Rs`, `dual.W` with the BASELINE's A_j (not `dual.Afull`)? If yes, the
   direct solve at N = 24 is provably 7.9e-3 above the optimum and the 4-figure requirement can never
   be met against it.
2. Do you confirm (or refute) that the stored low-rank P has lambda_min(P_j) < 1 in exact arithmetic
   (F1), and do you treat that as FAIL or as round-off? Under the brief's definition of "strict" it
   is a FAIL.
3. The report quotes a thinnest margin max eig M_j = -4e-12. I find no margin thinner than -2.53e-10
   for N <= 24. Which run produced -4e-12? If it is N = 32/48, check whether it survives the A_j
   mismatch (my bound for that is 2*norm(dA)*norm(P) ~ 1e-11 at N = 24, i.e. LARGER than 4e-12).
4. Anyone recomputing the base flow: I fit t_j from the vorticity diagonal with a plain sine series
   (50000 terms, residual ~3e-9). Do you get the same t_j = j and the same 1e-14 agreement between
   the two A_j constructions?

## Files written

Scripts (`verification/scripts/skeptic/`): `sk_paths.m`, `sk_cases.m`, `sk_baseA.m`, `sk_check.m`,
`sk_exact.m`, `sk_repair.m`, `sk_Useries.m`, `test_a_Acompare.m`, `test_b_checker.m`, `test_b_exact.m`,
`test_e_mutation.m`, `explore1.m` (exploration only).
Results (`verification/results/`): `test_a_skeptic.csv`, `test_a_baseline_skeptic.csv`,
`test_a_times_skeptic.csv`, `test_b_skeptic.csv`, `test_b_perj_skeptic.csv`, `test_b_exact_skeptic.csv`,
`test_b_exact_perj_skeptic.csv`, `test_e_skeptic.csv`, `test_e_sharpness_skeptic.csv`.
Data cache: `verification/data/skeptic_exact_*.mat`.

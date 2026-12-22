# R2 - Cross-examination of the analyst (R1_analyst.md) and of the test-g explanation (role `skeptic2`)

New script: `verification/scripts/skeptic2/s2_paperG.m`. New result: `verification/results/g_paperG_skeptic2.csv`.
Input for that script: `Plot/Figure3/*.csv` and `LMI/*` unzipped from the repository zip
(`cliu124-Upper_Bound_of_transient_growth-26a9342.zip`, read-only) into a scratch directory. No big solve was re-run.
Everything else below comes from reading the analyst's scripts, logs and CSVs.

## Verdict summary

| # | claim | verdict |
|---|---|---|
| c1 | vpa with doubles converted exactly | UPHELD |
| c2 | LDL proofs of M_j < 0 and P_j - I >= 0 after repair; repaired gamma 31.231387888380773 at N=24 | UPHELD (rigorous up to a backward-error argument that is not written down; see caveat) |
| d1 | certified direct interval at N=24 is [31.231349049603036, 31.231403560852154] | UPHELD |
| d2 | the certified LB is a dual-feasible point evaluated rigorously | UPHELD (feasible by construction; the solver's stationarity residual is absorbed, not ignored) |
| d3 | the interval uses the baseline's A_j and the same Eq. (24) | UPHELD |
| d4 | YALMIP dual() returned NaN; MOSEK stalled at 1e-12; N<=20 used default tolerances | UPHELD (log-confirmed); one oddity noted, not refuting |
| S8 | the baseline's 31.239272 at N=24 is 2.5e-4 above the optimum | UPHELD |
| f1 | weak-duality identity holds term by term | UPHELD |
| f2 | "FAIL as pre-registered (double), vpa agrees to 2.7e-10" at paper N=24/32/48 | UPHELD as reported; the test is weak in one respect (f3) |
| g1 | the paper's N=48 value is above gamma* because the baseline solve overshoots | UPHELD as the explanation that fits the evidence; the overshoot mechanism is shown only in the short window |
| g2 | alternative: the paper's production run used different A_j / grid / dt / t0 | REFUTED (paper G curves match ours to 6.4e-15) |
| g3 | alternative: different script, solver version or settings for the SDP | UNRESOLVED (the files on disk cannot settle it; it does not affect the conclusion) |

## c - vpa certification of the low-rank P_j (short window)

**c1 UPHELD.** `an_tovpa.m` converts doubles with `sym(x,'f')`, the exact binary rational, separately for the real
and imaginary parts. At digits >= 17 the conversion is exact. `an_certify.m:43` uses it for every P_j and `:56` for
every A_j. The A_j come from `an_baseA.m`, which loads `baseline_full_*` or `baseline_aonly_*`, i.e. the baseline's
array.

**c2 UPHELD, with a caveat.**
- The repair math is correct (`an_certify.m:88-101`). With c_j = a_j/mu and a_j = a_{j+1}/(1 - dt d_j/lmin_{j+1}):
  M_j(Q) = c_j M_j(P) - (c_j - c_{j+1}) P_{j+1}/dt <= c_j(lmax M_j - d_j) I <= -c_j etaM I.
  The gamma_cert rounding goes UP (`:101`).
- The proofs are an LDL' with threshold 1e-40 on the exact Q_j - I, gamma I - Q_j and -M_j(Q) (`an_certify.m:134-136`).
  `c_analyst.csv` at N=24 gives n_ldl = 89 = 3K-1 and min pivots 5.0e-22 (lo), 6.8e-13 (hi), 4.8e-8 (M). The
  repaired gamma is 31.231387888380773, rel. increase 1.8e-15. All of this checks against the CSV row.
- Caveat (not a refutation): the LDL runs in 64-digit floating vpa, not interval arithmetic. The "proof" therefore
  relies on an unstated backward-error bound: an error of about n * 1e-64 * ||Q|| (about 1e-61 at N=24) against
  pivots >= 5e-22. The gap is 39 orders of magnitude, so the conclusion is safe. Still, "proved" should read "proved
  up to 64-digit round-off, margin 1e39".
- Not a trivial pass: the strict test on the RAW P_j fails (STRICT_PASS = FAIL, min eig P - 1 = -2.4e-15), and the
  CSV records that. The PASS is for the repaired point only.

## d - certified direct interval, own dual SDP

**d1/d2 UPHELD.** The certified LB does NOT rely on the dual solver being accurate:
- `an_test_d.m:42-44`: Y_j and Omega_j from MOSEK are reduced to PSD FACTORS (`an_psdfactor.m`: negative eigenvalues
  dropped). So Y_j = R R' and Omega_j = F F' are PSD by construction.
- `an_dual_lb.m:23-24,31`: Lambda_j is RECOMPUTED from the stationarity equation, in 64-digit vpa with exactly
  converted A_j. The solver's Lambda is never used, so stationarity holds exactly. Any solver infeasibility appears
  as negative eigenvalues of the recomputed Lambda_j. Those go into the denominator through the psd split (bound (*)
  of R1 section 1a), which is valid for any PSD Y and Omega.
- `an_dual_lb.m:50`: the result is rounded DOWN to a double.
- The cost of this is visible and accounted for. The MOSEK dual value is 31.231379819 (`an_directdual_N24.log:72`;
  log :64 shows a primal constraint violation of 2e-8). The certified LB is 31.231349049603036, lower by 3.1e-5
  absolute (9.9e-7 relative). That loss is the price of the solver residual. It is not ignored.
- Same caveat as c2: the vpa eig is floating, not interval. Eigenvalues near 0 that are misclassified by sign change
  the value by about 1e-60.

**d3 UPHELD.**
- `an_direct_dual.m:12` uses `an_baseA` (baseline A).
- Stationarity is coded with A_j for j < K only (`:24`) and with the end cases Y_0 = Y_K = 0 (`:23-24`). This matches
  the baseline LMI, which uses A_new(:,:,1..K-1) (`Test/transcient_growth_new.m:142-145`).
- The baseline multiplies the dynamics LMI by Re^2 (`E = Re I`, `A_new = Re A`, lines 138-145). That is a positive
  scalar multiple, so the feasible set is the same as in the analyst's unscaled Eq. (24).
- The UB side is `an_certify` on the direct P with the same baseline A.

**d4 UPHELD.** The `attempt tol` lines in `an_direct_N*.log` show UNKNOWN status at 1e-12 for every N. At 1e-10 the
status is UNKNOWN for N<=20 and OPTIMAL at N=24 (1975 s). For N=10, 12, 16, 20 the default run reports OPTIMAL.
`d_analyst.csv` direct_tol = NaN for N<=20 and 1e-10 for N=24.
- Oddity (suspected harmless): at each N the gamma is bit-identical across all attempts (e.g. 178.001643503434 at
  tol 1e-12, 1e-10 and default; 31.231403560867 at 1e-12 and 1e-10 for N=24). One explanation is that the
  default-tolerance stop coincides with the iterate where the tight runs stall. The status changes between attempts,
  so the options were applied. This has no effect on rigour, because the reported interval comes from certification,
  not from solver status.
- Note: the certified direct UB is BELOW the solver's raw gamma at N=10, 20, 24 (e.g. 31.231403560852154 <
  31.2314035608673). This is legitimate: gamma_cert = max_j c_j lambda_max(P_j), and the solver's g carries slack.

**PASS criterion of test d is partly tautological.** "Intervals intersect" is automatic when both are valid brackets
of gamma*. Only the 5e-5 relative-difference criterion has teeth. At N=24 the relative difference is 5.0e-7, so the
PASS stands on the second criterion.

## S8 - baseline at N=24 short window

**UPHELD.** From d_analyst.csv: baseline 31.239272368583 against the certified UB 31.2313878884 gives +2.52e-4
relative. Against the certified LB 31.2313490496 it is +2.54e-4.

Additional evidence for the mechanism, from g2_baseline_fluid.csv row T30_t00 N=24:
- MOSEK reported OPTIMAL with pobj -31.239272419 and dobj -31.239272369, relgap 1.6e-9.
- Its dual objective claims a lower bound of 31.23927, which is false by 7.9e-3 absolute, because gamma* <=
  31.2313879 (certified).
- So MOSEK's dual is infeasible by more than its reported violations suggest (dual barvar viol 6e-9 in Re^2-scaled
  units).

The "OPTIMAL" stamp of the Re^2-scaled baseline is therefore not evidence of optimality. This also applies to the
paper's production run.

## f - low-rank LB rebuilt at full size

**f1 UPHELD.** The N=24 vpa identity residual is 1.3e-65. All three terms are > 0 against certified primal points
(R1 table at lines 294-297).

**f2 UPHELD.** The paper-window N=24/32/48 double recomputation misses 1e-9 (1.35e-9, 2.8e-9, 8.0e-9). The 64-digit
value agrees with the code's out.LB to 5.5e-11, 1.1e-10, 2.7e-10. The vpa number is the exact value of the same
certificate. The analyst's double is worse than the code's double for a plausible reason: full n x n Lambda with
entries around 1e5 and no QR compression. Keeping FAIL in the CSV per the pre-registered rule is correct practice.
Judged on the vpa value, the criterion is met.

A point the analyst states but underplays: the code's out.LB is ABOVE the exact value of its own certificate by
4.4e-5 absolute at N=48 (160480.888793496 vs 160480.888749871). The code's printed LB is therefore not itself a
rigorous lower bound. The rigorous one is the vpa value rounded down. This is harmless here, since the gap to the
certified UB is 1.7e-5 relative, but a report must quote the vpa LB, not out.LB.

**f3 (weakness, not a refutation).** The 3900-trial attack compares against the code's UNcertified gamma for
paper-window files (`UB_is_certified` = 0). It cannot fail meaningfully, because the identity already proves the
bound. It adds no evidence beyond f1.

## g - why the paper's N=48 value (160484.368332096) exceeds the certified UB 160483.65703810388

The excess is 0.7113 absolute, 4.43e-6 relative. LB (vpa) 160480.888749871, certified UB 160483.657038104 and the
paper's 160484.368 all round to 1.605e5.

**g2 REFUTED: "the paper used different A_j / grid / dt / t0".** The repository zip contains the paper's production
transient-growth curves `Plot/Figure3/G_storages_new_M_{1,2,3}.csv`. `Figure3.m` pairs them with M = [24,32,48],
t0 = 20, T = 200, dt = 1. In `transcient_growth_new.m:93-119`, G is computed from the same `L_value` and V that
define A_j (`:111-116`), independently of the SDP. `s2_paperG.m` compared them with G in our
`baseline_aonly_N{24,32,48}_T200_t020.mat` (g_paperG_skeptic2.csv):

| paper file | our N | max rel diff over 180 steps | max G |
|---|---|---|---|
| G_storages_new_M_1 | 24 | 6.55e-15 | 71623.42669 |
| G_storages_new_M_2 | 32 | 7.06e-15 | 80527.6843 |
| G_storages_new_M_3 | 48 | 6.37e-15 | 90300.60919 |
| cross pairs (wrong N) | - | 0.145 to 0.376 | - |

- A different base flow (series terms, Re), grid, t0, dt or N would change G at the 1e-2 level, as the cross pairs
  show. The paper's production A_j are therefore our A_j to round-off.
- The low-rank P certified at N=48 (c_analyst_paper.csv, LDL over all 179 steps, baseline_aonly A) is a strictly
  feasible point of the paper's own problem.
- So gamma* <= 160483.65703810388 < 160484.368332096 is proven. The paper's value is not the optimum. It is a
  feasible-but-suboptimal value (or a solver artefact) that is >= 0.711 above gamma*.
- Side consistency check: `all_t_optimal_dt_1_0_5_0_2.csv` has 140027.53972288 for dt = 1, bit-identical to the
  N=32 entry of `all_t_optimal_M_24_32_48.csv`. `G_storages_new_dt_1.csv` equals our N=32 G (7.06e-15). So the dt
  study and the M study share the dt = 1, N = 32 run, consistent with one production pipeline.

**g1 UPHELD, with a qualification.** The overshoot explanation fits every number on disk:
- Bracketing the paper's value with the certified intervals: at N=24 it is 4.7e-7 above the vpa LB and below the
  UB; at N=32 it is 9.4e-7 above the LB and below the UB. At N=48 it is 4.43e-6 above the UB and 2.17e-5 above the
  LB. The implied overshoot paper - gamma* is therefore <= 4.7e-7 (N=24), <= 9.4e-7 (N=32) and in
  [4.43e-6, 2.17e-5] (N=48).
- The jump of at least 4.7x between N=32 and N=48 is no stranger than the short window's certified jump from 3.1e-5
  (N=20) to 2.5e-4 (N=24).
- Qualification: the overshoot is CERTIFIED only in the short window (7.7e-6 to 2.5e-4, d_analyst.csv). In the
  paper window no certified UB below the baseline exists for N=10/12/16. The low-rank UB there is 2.3%, 1.4% and
  7.8e-5 above the LB, and the baseline lies inside [LB, UB] (g2_baseline_fluid.csv rows T200: +1.95e-5, +9.6e-7,
  +4.27e-5 above the LB). So "the baseline overshoots in the paper window" is an extrapolation from the short
  window, and from the scaled-dual-infeasibility mechanism shown under S8. It is not a measurement. The orchestrator
  should word it that way.
- The paper-window baseline at N=10 is also not strictly feasible (min eig P - 1 = -4.2e-14, tolerance only;
  g2_baseline_fluid.csv). That error is in the other direction but tiny, so it cannot explain a +0.71 excess.

**g3 UNRESOLVED: different script / solver / settings.**
- The slurm job (`LMI/transcient_growth_1.slurm`) runs `transcient_growth_new` under MATLAB R2023b on a cluster.
  Commented paths in the baseline (line 2) point to MOSEK 11.0, whereas local runs use MOSEK 11.2.
  `LMI/transient_growth.sh` runs a different script name (`transcient_growth`, R2022b) that is not in the zip.
- The zip's `transcient_growth_new.m` differs from `Test/` only in N/T/t0 and comment lines; the constraint and
  scaling lines are identical.
- The disk cannot show which solver version or options produced 160484.368. This does not matter: the conclusion
  (gamma* < paper value, proven; 4 s.f. agree) does not depend on how the paper's number was produced.

## Net effect on the verification

No analyst conclusion is refuted. Two wording corrections are recommended:
1. Call the vpa LDL/eig certificates "rigorous up to 64-digit round-off (margin >= 1e39)", not "exact".
2. In test g, state that the paper's N=48 value is PROVEN to exceed gamma* by >= 0.711 (4.43e-6), given that the
   production A_j are shown to be ours (G match 6.4e-15). Present the baseline-overshoot cause as the explanation
   consistent with the short-window certified overshoots, not as something measured in the paper window.

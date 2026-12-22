# R2 - analyst2 (round-2 cross-examination of R1_skeptic and R1_fluid)

I re-read `Test/lowrank_lmi.m`, `Test/transcient_growth_new.m` and `Test/finitediff.m` line by line, then
audited the skeptic's and the fluid dynamicist's scripts and CSVs. I wrote one light script
(`verification/scripts/analyst2/a2_crosscheck.m`; no SDP, no `lowrank_lmi` run, no lock needed). It
covers all 14 `lowrank_dump_*` files that now exist, including the short window N = 32, 48 and the whole
paper window, which both R1 reports had as PENDING. Its outputs are
`verification/results/a2_crosscheck_analyst2.csv` and `verification/results/a2_rayleigh_analyst2.csv`.

Summary: no claim is REFUTED. Most are UPHELD. Three parts are UNRESOLVED or need a caveat: the
fluid reviewer's grid-effect numbers are at solver-noise level, the Re^2-scaling explanation is
extrapolated to N = 24, and one sub-claim about kz != 0 is not proven. I add one finding of my own
(A1, the default-rho failure mechanism).

---------------------------------------------------------------------------------------------------

## 1. Skeptic (R1_skeptic.md)

### a. Code A_j vs baseline A_j; off-diagonal blocks; K = 30 at t = 1..30 - **UPHELD (now extended to all 14 files)**

- `test_a_skeptic.csv`: max |dA| = 9.77e-15 / 1.70e-14 / 8.44e-15 / 1.31e-14 / 3.73e-14 (N = 10..24), all
  in the vv block. Off-diagonal nnz is 0 in both codes. The skeptic's check is not trivial: `D = abs(Ac - A)`
  is elementwise over the full n x n x K array (`test_a_Acompare.m:86`), and `Ac` is the `dual.Afull` the
  code built itself (`gen/lowrank_lmi_dump.diff.txt`: the only inserted line stores `Afull` unchanged).
- **Can the comparison see an index shift?** My own test: rel max|Afull{j} - A(:,:,j+-1)| = 0.041-0.084
  (short window) and 0.0078-0.027 (paper window). The matched-index difference is 2.3e-15 .. 2.9e-14. So
  a one-step shift would show up 10^11-10^13 times larger than what is seen. No shift is present.
- **The files that were PENDING in R1** (`a2_crosscheck_analyst2.csv`): N = 32, 48 short window give
  rel dA 2.1e-14 and 9.9e-15. The paper window (N = 10, 12, 16, 24 (both rho), 32, 48, against
  baseline_full or baseline_aonly) gives rel dA 1.8e-15 .. 3.6e-15. Off-diagonal nnz is 0/0 in every
  file, and `dual.decoupled = 1` in every file. Using the code's A instead of the baseline's A changes
  max eig M_j only in the 3rd significant digit at the 1e-9 level (for example -3.29e-9 vs -3.28e-9).
- Time indexing: the skeptic fits t_j from the vorticity diagonal, independently of both codes. The fit
  error is max|t_fit - j| = 2.7e-5 (N = 10) down to 1.7e-7, with a pass threshold of 1e-3 and neighbouring
  candidates 1 apart, so the test discriminates. From reading the code: baseline `t_steps=(T-t0)/dt`, `t_value=t0+i*dt`, i = 1..t_steps
  (`transcient_growth_new.m:86,93-94`); code `K=round((T-t0)/dt)`, `t=o.t0+i*o.dt`
  (`lowrank_lmi.m:426-428`). This is the same floating-point expression, so t_j is bit-identical. The
  LMI pairing A_j, P_j, P_{j+1}, j = 1..K-1, is the same (`transcient_growth_new.m:142-145` vs
  `lowrank_lmi.m:113-114`).

### b. STRICT FAIL / tolerance-only PASS; repaired gammas; max eig M_j range - **UPHELD**

- `test_b_exact_skeptic.csv` reproduces every quoted number: min_j(lambda_min - 1) in exact arithmetic is
  -1.01e-16 / -2.83e-16 / -2.78e-15 / -2.04e-15 / -2.37e-15. `gamma_rigorous` is
  178.00143336278205, 85.662436420337528, 36.029105777126119, 32.167814200095961 and
  31.231387888380802; these are the quoted values to the printed digits. max eig M_j is -4.79e-9,
  -2.53e-10, -2.10e-9, -1.63e-9 and -3.12e-9, always at j = 29 (= K-1), with 0 steps > 0.
- **Independent rigorous confirmation of the strict FAIL** (`a2_rayleigh_analyst2.csv`). I took v = the
  double-precision eigenvector and evaluated the Rayleigh quotient v'(P_j - I)v / v'v exactly: the stored
  doubles were converted with `sym(.,'f')` and the arithmetic done in 50-digit vpa. The Rayleigh quotient
  is never smaller than lambda_min, so a negative value proves lambda_min(P_j) < 1 without relying on any
  eigensolver. Results: certified negative for N = 12 (-1.5e-16), 16 (-2.3e-16, j = 1), 20 (-1.1e-15),
  24 (-6.0e-16), 32 (-6.8e-17) and 48 (-1.1e-16) short window, and for every paper-window file (-1.3e-13
  to -8.1e-12). For N = 10 short window this simple certificate came out +2.9e-17, so it does not
  certify the case. That neither confirms nor refutes the skeptic's vpa value of -1.01e-16; it is the
  only case left on the skeptic's word.
- Caveat (minor). The skeptic's "-8.2e-15" is the worst case for the short window only. In the paper
  window the violation is about 1000x larger: min eig P - 1 = -4.0e-12, -1.5e-12, -4.9e-13, -8.6e-12,
  -8.7e-12, -1.5e-11 for N = 10..48. The code accepts these through `tolP = max(1e-12, 100*eps*maxP)`
  (`lowrank_lmi.m:122`), which is about 2-3.6e-9 there. N = 10 (-4.0e-12) is beyond the 1e-12 floor, so
  it passes only because of the gamma-scaled allowance. The repair cost is still below 2e-11 relative,
  so it is harmless for 4 figures, but it is a tolerance verdict (this agrees with skeptic F8 and fluid F7).
- The skeptic's F2/Q3 says the report's "-4e-12" margin was not reproduced. This now also holds for
  N = 32, 48 (short window: -4.36e-10, -2.99e-10) and for every valid paper-window run (-2.5e-9 .. -4.5e-9).
  UNRESOLVED where the report's -4e-12 comes from; it is not in any dump file.

### e. Mutation test; the mutation (4) j = 1 call - **UPHELD (the call is fair, not an excuse)**

- The checker really FAILS on 0.999*P (min eig P - 1 = -1e-3 at every N) and on gamma -0.1%
  (max eig P - gamma = 0.178 / 0.0857 / 0.036 / ... ) (`test_e_skeptic.csv`). Sharpness: a gamma shrink of
  1.0-1.33e-15 is already detected.
- Why the j = 1 row is fine. The base margin of M_1 is -0.0178214758 (N = 10), -0.0174260236 (12) and
  -0.0169484284 (16). These are, to every printed digit, the analytic largest eigenvalues of the Squire
  block H22 = 2(D2 - k^2 I)/Re in fluid F1(ii). So lambda_max(M_1) sits in the vorticity block, where
  P = I, and the velocity-block margin is even more negative. Adding 1e-6*I to P_2 shifts M_1 by +1e-6*I
  and M_2 by 1e-6*(H_2 - I), so the mutated P is genuinely feasible, and a checker that failed it would be
  wrong. The pre-registered criterion did not calibrate the perturbation to the margin. The skeptic left
  the row as FAIL with `should_fail = 0`, did not change the criterion, and added a calibrated version:
  mutation (7), P_{j*+1} + 2|margin|*I, is caught at every N. The eps-sweep detects at 1.0-1.3x the true
  margin for j = 1, 15 and 29. This is the correct way to handle it.
- Minor bookkeeping: the double-precision `sk_repair` base gammas in `test_e_skeptic.csv`
  (178.001433362783, 85.6624364203378, 36.0291057771263) differ from the exact repaired values in the last
  1-3 digits (about 2e-15 relative). This has no effect on any conclusion.

## 2. Fluid dynamicist (R1_fluid.md)

### F1 Exact decoupling at kz = 0; gamma_full = gamma_vel - **UPHELD; one kz != 0 sub-claim UNRESOLVED**

- The proof is correct. Velocity -> full needs A12 = A21 = 0 and H22 <= 0, because the off-diagonal block
  of M for blkdiag(Pv, I) is A21' + Pv*A12. Full -> velocity needs A21 = 0, because
  E'(A'P + PA)E = A11'P11 + A21'P21 + P11A11 + P12A21. Both blocks are exactly zero (see below), and H22
  is analytic and negative. So gamma_full = gamma_vel exactly.
- **The 1e-13 tolerance at `lowrank_lmi.m:40`**: it is never exercised. The coupling measured exactly as
  the code measures it (Frobenius norm, `coupling/scale`) is 0 in all 14 dump files, and baseline nnz is 0
  in every array (`a2_crosscheck_analyst2.csv`, `q1_decoupling_fluid.csv`, `test_a_baseline_skeptic.csv`).
  This is structural: `Lc = kz*diag(Uy)` with kz = 0 (`lowrank_lmi.m:439`; baseline line 110), and V is
  block diagonal, so `V*X/V` cannot fill those blocks. Hypothetically, with 0 < coupling <= 1e-13*scale,
  the upper bound would still be protected, because the full check uses `Afull` (line 114) and the
  dropped block would show up in max eig M. Only LB (computed on the velocity block, lines 52-71) would
  be off, by O(coupling). This is a latent weakness that no run reaches.
- (iv) kz != 0. The claim that "the velocity block only gives a lower bound" is **not proven**. With
  A21 != 0, compressing by E no longer yields the velocity LMI. A continuous-time argument through
  P^{-1} works, but not directly for the forward-Euler form. It is irrelevant to the code, which switches
  to full size when coupled. Status: suspected, untested.

### F2 Base flow vs independent PDE solve (U to ~1e-9) - **UPHELD**

U errors of 1.2-2.8e-9 match the 100-term series tail. Code and baseline are bit-for-bit the same
construction up to 3e-14 (section 1a), so the code inherits exactly the baseline's operator. (The
fluid check `code_grid_equals_baseline_grid` uses a loose 1e-9 tolerance, `q3_timegrid.m:33`. The skeptic
and I tighten it to <= 2.9e-14.)

### F3 finitediff dx = 2/N on N-1 spaced points - **UPHELD**

`finitediff.m:7` has `dx=L/N` and `:9` has `x=linspace(-L/2,L/2,N)` (spacing 2/(N-1)). The code copies
this (`lowrank_lmi.m:414-415`). It is a baseline property and correctly not held against the code.

### F4 Time grid t0 + i*dt, i = 1..K; paper-literal gamma change 1e-7..1e-6 - **grid identity UPHELD; size of the effect UNRESOLVED (noise level)**

- The grid identity is exact (section 1a). The relaxation argument holds: the baseline problem is the
  paper-literal one without P_0 and the LMI at A(t_0), so gamma_paper >= gamma_base.
- The measured differences (+1.9e-7, +2.6e-7, +1.0e-6) come from separate MOSEK solves. The fluid
  reviewer's own q1_fullvsblock shows MOSEK disagreeing by 1.6e-6 (N = 10) and 2.4e-7 (N = 12) on two
  problems with *provably equal* optima. So the numbers cannot tell the effect from zero. What stands is
  "|effect| <~ 1e-6 relative, far below 4 figures". Not shown for the paper window.

### F5 Baseline overshoot attributed to the Re^2 scaling - **UPHELD for N = 10, 12, 16; UNRESOLVED (extrapolated) for N = 20, 24 and the paper's N = 48**

The control experiment is sound: unscaled LMI with default tolerances lands within 3e-7, while the
scaled LMI is still +8e-6..+2.5e-5 off even with tight tolerances. But it was only run at N <= 16
(`g2_scaling_T30_t00`). The N = 24 overshoot (2.5e-4, the one that breaks 4 figures) and the paper's
+4.4e-6 at N = 48 are attributed by extrapolation, not by experiment. The baseline's P being strictly
feasible and suboptimal is confirmed independently by the skeptic's exact check (N = 24: min eig P - 1 =
+5.36e-9, max eig M = -3.60e-9).

### g1 Default rho, paper window N = 24: NOT VALID, max eig M = +0.82, code flags it - **UPHELD, with A1 below**

My own check with the baseline's A (`baseline_aonly_N24_T200_t020`) gives max eig M = 0.81923 and
`out.valid = 0`. The log `logs/lowrank_dump_N24_T200_t020.log` prints `*** NOT VALID: full check failed ***`.

## 3. New finding

**A1 (major for usability, not a validity hole; confirmed): the retry with a safety margin cannot work, and
`out.gamma` returns the invalid candidate.**

- `lowrank_lmi.m:356,359`: the restricted LMI is `(s(j)-margin)*I - ... >= 0` with `s >= 0` penalised by
  `rho*sum(s)`. The margin is therefore absorbed by the slack whenever rho*margin is cheaper than the
  gain in gamma. In the default-rho run (rho = 1e4, gamma ~ 1e5) the first pass gave max eig M = 9.8e-2.
  The retry with margin 0.98 ended at max slack 1.8, and 1.8 - 0.98 = 0.82, which equals the final
  max eig M = 0.819. The retry made the violation 8x worse.
- The returned struct still carries `gamma = 38866.46` with `valid = 0` and `gap = -2.14`, so LB > gamma
  (`g_fluid.csv`; log). `run_one_lowrank.m:18-19` writes `o.gamma` to the CSV next to `o.valid`, so a
  reader who ignores the flag would see an "upper bound" 3x below the rigorous lower bound.
- With rho = 1e8, max slack is <= 0 (-3e-11 .. -1.3e-9) in all 13 valid runs (logs), which is why those
  runs pass. A valid run needs rho to be large relative to gamma. That is a user-set parameter, not
  something the code ensures.

## 4. Verdict table

| claim | verdict |
|---|---|
| skeptic a: dA <= 3.7e-14, off-diag 0, K = 30 at t = 1..30 | UPHELD (extended: all 14 files, rel dA <= 2.9e-14; a shift would give >= 7.8e-3) |
| skeptic b: strict FAIL / tol PASS, repaired gammas, M_j in [-4.79e-9, -2.53e-10] at j = 29 | UPHELD (strict FAIL independently certified by an exact Rayleigh quotient except N = 10; paper window violation ~1e-11) |
| skeptic e: checker fails 0.999P, gamma -0.1%; (4) j = 1 ill-posed | UPHELD (fair call: M_1 margin = Squire-block eigenvalue, mutated P is feasible) |
| fluid F1 decoupling proof + 1e-13 tolerance | UPHELD (coupling exactly 0 everywhere; tolerance never exercised); kz != 0 lower-bound remark UNRESOLVED |
| fluid F2 base flow | UPHELD |
| fluid F3 dx = 2/N | UPHELD |
| fluid F4 grid identity / paper-literal effect | UPHELD / UNRESOLVED (1e-7..1e-6 is within demonstrated MOSEK noise) |
| fluid F5 Re^2 scaling cause | UPHELD N <= 16; UNRESOLVED for N = 24 and 48 (extrapolated) |
| default rho N = 24 NOT VALID, flagged | UPHELD; plus A1 (retry ineffective by construction, invalid gamma still returned) |

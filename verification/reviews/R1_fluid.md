# R1 - Fluid dynamicist (role `fluid`)

Scope: physics and mathematics of the problem `Test/lowrank_lmi.m` solves, compared with the baseline
(`Test/transcient_growth_new.m` + `Test/finitediff.m`) and the paper (Wei, Zhao & Liu, ACC 2026).
All numbers come from my own scripts in `verification/scripts/fluid/` (helpers `fl_*.m`; no code from
`lowrank_lmi.m` or `colgen_lmi.m`). The code under test was only run as a black box, in q1_kz, through
the orchestrator's instrumented copy. Raw numbers: `verification/results/*_fluid.csv`. Console logs:
`verification/logs/fluid_run_all.log`, `fluid_run_extra.log`.

Re-run everything that is light: `run_all_fluid` (q1_decoupling, q2_baseflow, q3_timegrid, q4_physics,
g_fluid) and `run_extra_fluid` (q2_weight, q1_kz, g2_scaling short window). The paper-window part of
test g is `g_fluid.m` (it picks up whatever files exist) plus `g2_scaling('T200_t020',[10 12 16])`
(own SDPs, run it under the heavy lock).

**STATUS OF THIS DRAFT: the paper-window data (queue q2) did not exist when I finished, so every row
of test g1, and the paper-window rows of g2, are PENDING.** See section 3.

Notation: K = number of A_j / P_j, n = 2(N-2), H_j = A_j + A_j', M_j = (P_{j+1}-P_j)/dt + A_j'P_j + P_jA_j.
"Strict" = no allowance (brief). My tolerance-only verdict uses 10*eps*max lambda(P) for the box and
10*eps*(|P_{j+1}-P_j|/dt + 2|A_j||P_j|) for M_j (fl_check.m).

---------------------------------------------------------------------------------------------------

## 1. Findings

### F1 (note, refuted as a problem) - Dropping the Squire block at kz = 0 is exact. `lowrank_lmi.m:34-45, 109`

Evidence (q1_decoupling_fluid.csv, q1_fullvsblock_fluid.csv):

(i) **Coupling is exactly zero, in floating point.** In every baseline `A` array that exists
(baseline_full N = 10, 12, 16, 20, 24 short window; baseline_aonly N = 16 short window and N = 10, 12, 16
on the t = 0..30 grid) and in every `dual.Afull` the code built (N = 10..24), the number of non-zero
entries in the two off-diagonal blocks, over all j, is **0** (max |entry| = 0). Why it is exact and
not just small: the baseline sets `Lc = b*m_yi` with b = kz = 0 (line 110), so that block is a matrix
of exact zeros (no NaN/Inf in m_yi); the upper-right block of L is a literal zero block; the weight V
is block diagonal (line 32); and `V*(-1i*L)/V` keeps exact zeros (block-diagonal V, LU never mixes the
blocks). The energy-weight similarity therefore does not create coupling.

(ii) **The Squire block of H_j is negative definite and time independent.** In energy variables the
Squire block is A22 = -1i*kx*diag(U) + (D2 - k^2 I)/Re (the weight sqrt(dx) I cancels), so
H22 = 2(D2 - k^2 I)/Re exactly (the -1i*kx*diag(U) part is skew-Hermitian). Its largest eigenvalue is
analytically  -(2/Re) [ (4/dx^2) sin^2(pi/(2(N-1))) + k^2 ],  dx = 2/N. Measured max over all j (equal to
the analytic value to all printed digits; spread over j = 0):

| N | 10 | 12 | 16 | 20 | 24 | limit N -> inf |
|---|---|---|---|---|---|---|
| max eig H22 | -0.0178214758 | -0.0174260236 | -0.0169484284 | -0.0166709573 | -0.0164897902 | -(2/500)(pi^2/4 + 1.44) = -0.01563 |

The report's "-0.017" is the N ~ 12-16 value; the true value depends on N, but it is negative for
every N (it increases monotonically to -0.01563).

(iii) **The optimal gamma of the full problem equals that of the velocity-block problem (proof, both
directions).** Write A_j = blkdiag(Av_j, As_j) (exact by (i)), E = [I; 0].
- Velocity -> full: if (gamma, Pv_j) is feasible for the velocity block, take P_j = blkdiag(Pv_j, I).
  The box holds (I <= I <= gamma I, gamma >= 1), and M_j = blkdiag(Mv_j, (I-I)/dt + As_j' + As_j)
  = blkdiag(Mv_j, H22) <= 0 by (ii). Same gamma (lambda_max(P_j) = max(lambda_max(Pv_j), 1)).
- Full -> velocity: if (gamma, P_j) is feasible at full size, take Pv_j = E'P_jE. Compression keeps
  I <= Pv_j <= gamma I, and because A_jE = E Av_j and E'A_j' = Av_j'E',
  E'M_jE = (Pv_{j+1}-Pv_j)/dt + Av_j'Pv_j + Pv_jAv_j = Mv_j <= 0. Same gamma. (This direction needs no
  sign condition on As_j.)
Hence gamma*_full = gamma*_vel exactly; nothing is lost or gained, and the padding in line 109 is
legitimate. Numerical mirror (own solves, q1_fullvsblock_fluid.csv, unscaled LMI, MOSEK): compressing
the full-size P to the velocity block gives the same max eig M_j as the full P to 4 digits
(5.8546e-12 vs 5.8543e-12 at N = 10; 9.9089e-11 vs 9.9086e-11 at N = 12), as the identity says.
The two solver values differ by 1.6e-6 (N = 10) and 2.4e-7 (N = 12) relative; both MOSEK outputs are
infeasible at the 1e-10 level (min eig P - 1 down to -1.1e-9, max eig M up to +1.7e-10), so the
difference is solver noise, not a gap between the problems. Under my pre-registered criterion (relative
difference <= 1e-6 and padded P tolerance-feasible) this test is **FAIL at N = 10 and N = 12**: the
criterion was too tight for what MOSEK delivers on this problem (its outputs are not feasible beyond
1e-10). The proof above settles the question; the numbers neither confirm nor contradict it beyond
about 1e-6.

(iv) **kz != 0.** Then Lc = -1i*kz*U' != 0 (lift-up forcing of the wall-normal vorticity), A_j is
block lower-triangular and the code's test (relative coupling > 1e-13) switches to full size. The
"velocity -> full" direction of (iii) fails (the off-diagonal block of M_j for blkdiag(Pv, I) is the
weighted Lc, which is non-zero), so the velocity block only gives a lower bound. Black-box test of
the code at kz = 1.6: see F8 / q1_kz_fluid.csv.

### F2 (note, confirmed) - The baseline's A_j is the operator of the paper, at the times t0 + j*dt; the code's A_j equal the baseline's. `transcient_growth_new.m:93-116`, `lowrank_lmi.m:411-442`

How the base flow was recovered (fl_recover_flow.m): U_i = -Im(A22(i,i))/kx. The remainder
A22 + 1i*kx*diag(U) - (D2 - k^2 I)/Re is <= 6.5e-16 (Frobenius) for every j and N, i.e. the Squire
block has exactly the paper's form (Eq. 10c) with dx = 2/N. (With dx = 2/(N-1) the remainder is
0.064-0.27, so dx = 2/N is what was used.) U'' was recovered from the Orr-Sommerfeld block through
1i*kx*diag(U'') = c*(Wv\A11*Wv) - (D4 - 2k^2D2 + k^4)/Re + 1i*kx*diag(U)*c, Wv = D1 + kI; the
remainder that is not of the form 1i*kx*diag(.) is <= 8.7e-16 relative, so A11 is exactly
Wv * c^{-1}[B/Re - i kx U c + i kx U''] * Wv^{-1} with the clamped D4 (Eq. 10a).

Independent base flow (fl_baseflow_cheb.m): U_t = U_yy/Re, U(+-1,t) = +-exp(-0.1 t), U(y,0) = y,
solved by Chebyshev collocation (96 intervals) + ode15s (RelTol 1e-12), no series. Cross-check: my own
closed-form series (fl_baseflow_series.m, w = U - g y, 2e5 terms; U'' from Re*U_t) agrees with the PDE
solve to 5.5e-12 in U and 5.7e-10 in U''.

| file (short window) | slices identified at | max abs U_rec - U_pde | max abs U''_rec - U''_ind |
|---|---|---|---|
| baseline_full N = 10/12/16/20/24 | t = 1..30, every slice at t0 + j*dt | 1.2e-9 / 1.8e-9 / 1.4e-9 / 2.0e-9 / 2.8e-9 | 1.1e-4 / 1.8e-4 / 1.4e-4 / 2.0e-4 / 3.1e-4 |
| lowrank dual.Afull N = 10/12/16/20/24 | t = 1..30 | identical to the baseline row to the printed digits | identical |
| baseline_aonly t0 = -1, N = 10/12/16 | t = 0..30 | 2.5e-6 / 3.9e-6 / 3.1e-6 (all at t = 0) | 0.24 / 0.37 / 0.31 at t = 0; 1e-4 for t >= 1 |

The 1e-9 / 1e-4 differences are the truncation of the paper's series at n = 100 (paper p. 4 uses n = 100;
U'' converges like 1/n). The time-identification (the candidate time among t0 + (0..K+1)*dt whose
independent profile is closest) returns t0 + j*dt for every slice of every file; the next-best candidate
(one step earlier) is off by 5e-6 to 6e-3, far above the 1e-9 match, so the identification is unambiguous.
At t = 0 the baseline's 100-term series is visibly inaccurate (U'' error 0.24-0.37, about 0.5-0.7 % of
max |U''| = kappa*Re = 50): this slice is used only on the paper-literal grid of Q3, never by the
baseline or the code. Pre-registered criterion (all slices at t0+j*dt and max abs U error < 1e-6): PASS for
every baseline and code file; FAIL for the three t0 = -1 files, caused only by their t = 0 slice.

Additionally, q3 checks that the code's `dual.Afull` equals the baseline's `A` to 1e-9 relative
(flag `code_grid_equals_baseline_grid` = 1 for N = 10, 12, 16), and the operator is the baseline's
form with kz = 0, kx = 1.2, Re = 500, kappa = 0.1, decelerating wall.

### F3 (minor, confirmed; baseline's choice, not a defect of the code under test) - Grid spacing dx = 2/N on points of spacing 2/(N-1). `finitediff.m:7-13`

`finitediff.m` uses dx = L/N for the stencils and the quadrature weight, but the points are
`linspace(-1,1,N)` with spacing 2/(N-1); the base flow is sampled at those points (`transcient_growth_new.m:69`).
Equivalently, the derivative matrices describe a channel of half-width (N-1)/N while U is that of the
unit channel. Consequences, measured (q2_weight_fluid.csv, q2_gridconv_fluid.csv):
- Quadrature of the energy norm (Eq. 12) for v = (1-y^2)^2: relative error +2.7e-3 (N = 96) and +1.6e-3
  (N = 192) with dx = 2/N, i.e. first order; with dx = 2/(N-1): -1.05e-3 and -2.6e-4, second order.
- max_t G(t), short window, own operator: dx = 2/N gives 11.2511, 9.4540, 9.1055, 8.9374, 8.9089, 8.9128
  for N = 16, 24, 32, 48, 64, 96 (matches the baseline's own G to 1.5e-6); dx = 2/(N-1) gives 13.2475,
  10.2313, 9.5912, 9.2507, 9.1412, 9.0663. The two differ by 15 % at N = 16 and 1.7 % at N = 96.
This is the likely source of the slow, roughly 1/N, grid convergence the report notes (its section 5,
"gamma ~ 33.9 - 140/N"): suspected, not tested on gamma. The requirement is to copy the baseline, and
the code does so exactly (F2), so this is not held against the code under test.

The energy weight itself is right: V'V = blkdiag(dx(D1'D1 + k^2 I), dx I) to <= 7e-14, because D1 is
skew-symmetric (|D1 + D1'| = 0), so the cross term k(D1 + D1') vanishes and |Vq|^2 = dx*sum(|D1 v|^2 +
k^2|v|^2 + |eta|^2), the rectangle-rule, central-difference form of Eq. (12). Note: `finitediff.m:20-21`
builds D1 with the opposite sign of its own comment (it is -d/dy). Harmless: D1 enters only through
D1'D1 (the base-flow derivatives come from symbolic differentiation), so the sign only changes A_j by
a unitary similarity, which leaves gamma unchanged.

### F4 (note, confirmed) - The time grid of the code is the baseline's grid exactly; the baseline's grid is the paper's Eq. (17) grid but drops the first point of Eq. (24). `lowrank_lmi.m:426-428, 113-114`; `transcient_growth_new.m:86-116, 131-147`

From the code and confirmed by F2's data:
- Baseline: t_steps = (T - t0)/dt; A(:,:,i) is built at t0 + i*dt, i = 1..t_steps (line 94); P{1..t_steps};
  the dynamics LMI j (lines 142-146) pairs A(:,:,j) with P{j}, P{j+1}, j = 1..t_steps-1.
- Short window t0 = 0, T = 30: K = 30 matrices at t = 1..30, 30 P_j, 29 LMIs, LMI j uses A(t = j).
- Paper window t0 = 20, T = 200: K = 180 matrices at t = 21..200, 180 P_j, 179 LMIs, LMI j uses A(t = 20 + j).
- Code: K = round((T-t0)/dt), t = t0 + i*dt (lines 426-428), P{1..K}, LMI j uses Afull{j}, P{j}, P{j+1}
  (lines 113-114) and, internally, A{j} with U{j}, U{j+1} (line 350). Identical to the baseline; the
  A_j are numerically identical (F2). So the code solves exactly "the SAME A_j as transcient_growth_new.m",
  as the requirement asks. **The user's claim (grid t_j = t0 + j*dt, j = 1..K, matches the baseline) is
  confirmed. That it matches "the paper" is only half true:**
- Paper: Eq. (17) uses A(t0 + j dt), j = 1..n - this is what the baseline's G does (`AA = expm(-1i*L*dt)*AA`
  with L at t0 + i*dt), so G is the paper's G. Eq. (24b) however says P(t_i) for i = 0, 1, ..., n and (24c)
  pairs A(t_i) with P(t_i), P(t_{i+1}); read literally that is P at t_0..t_n (n+1 matrices) and n LMIs
  using A(t_0)..A(t_{n-1}). The baseline (and therefore the code) has no P(t_0), no A(t_0), and one LMI
  fewer: its problem is the paper-literal problem with the first step removed.
- Effect on gamma (own solves, q3_timegrid_fluid.csv, A from the baseline itself at t = 0..30). The
  baseline-grid problem is a relaxation of the paper-literal one (drop P_0 and one LMI), so
  gamma_paper >= gamma_base exactly. Measured (unscaled LMI, MOSEK defaults):

| N | gamma paper-literal (P_0..P_30) | gamma baseline grid (P_1..P_30) | relative difference | low-rank [LB, gamma] |
|---|---|---|---|---|
| 10 | 178.001647 | 178.001615 | +1.9e-7 | [177.800026, 178.001433] |
| 12 | 85.662481 | 85.662459 | +2.6e-7 | [85.662370, 85.662436] |
| 16 | 36.029141 | 36.029105 | +1.0e-6 | [36.029052, 36.029106] |

  With the baseline's Re^2 scaling and tight tolerances the differences are +5.3e-8, +6.9e-7, +5.1e-6.
  The effect is at the 1e-7-1e-6 level, at or below the accuracy of the solves, and far below the 4-figure
  requirement. It cannot move any 4- or 5-figure comparison. The paper-literal A(t_0) also carries the
  t = 0 series error of F2. Note also the physics: G(t) from t0 includes the step t0 -> t1, which no P_j
  of the baseline grid covers (see F6).

### F5 (major for the baseline; note for the code) - The baseline's own direct solve stops ABOVE the optimum; the deviation grows with N. `transcient_growth_new.m:138-152`

Short window, baseline run unchanged (default MOSEK tolerances, LMI multiplied by Re^2 = 2.5e5),
compared with the low-rank bracket and checked by me at full size (g2_baseline_fluid.csv):

| N | baseline gamma | low-rank [LB, gamma] | baseline above low-rank gamma | baseline P: min eig P - 1 / max eig M | MOSEK primal Viol. con / dual Viol. barvar | MOSEK pobj vs dobj |
|---|---|---|---|---|---|---|
| 10 | 178.0030119 | [177.8000264, 178.0014334] | +8.87e-6 | +7.0e-9 / -4.9e-9 (strictly feasible) | 7e-5 / 2e-8 | agree to 2e-9 rel |
| 12 | 85.6635279 | [85.6623701, 85.6624364] | +1.27e-5 | +2.2e-8 / -1.7e-8 (strict) | 2e-4 / 7e-9 | 8e-9 |
| 16 | 36.0301373 | [36.0290522, 36.0291058] | +2.86e-5 | +1.0e-8 / -9.8e-9 (strict) | 8e-5 / 5e-9 | 4e-9 |
| 20 | 32.1688035 | [32.1677491, 32.1678142] | +3.08e-5 | +1.3e-8 / -1.3e-8 (strict) | 1e-4 / 5e-9 | 6e-9 |
| 24 | 31.2392724 | [31.2313478, 31.2313879] | +2.52e-4 | +5.4e-9 / -3.6e-9 (strict) | 4e-4 / 6e-9 | 2e-9 |

So the baseline's P is genuinely feasible (strictly, with margins ~1e-8) but not optimal: it is a valid
upper bound that lies 9e-6 to 2.5e-4 above a feasible point of lower value. MOSEK still reports OPTIMAL
with matching objectives because the side MOSEK calls "primal" (YALMIP's dual form; it holds the LMI
multipliers) violates its equality constraints by 7e-5 to 4e-4, so its objective is not a valid lower
bound. The matching objectives are not a certificate.

Own experiment on the role of the scaling and of the tolerances (q3/t1 logs and g2_scaling_T30_t00_fluid.csv):
at N = 10, 12, 16 the unscaled LMI with MOSEK defaults lands within 3e-7 of the low-rank gamma
(178.001615 vs 178.001433; 85.662459 vs 85.662436; 36.0291046 vs 36.0291058), with tiny infeasibility
(min eig P - 1 ~ -1e-10, max eig M ~ +1e-10). With the Re^2 scaling even TIGHT tolerances
(pfeas = dfeas = relgap = 1e-11) stop above the bracket: 178.002883 (+8.1e-6), 85.663071 (+7.4e-6),
36.030000 (+2.5e-5), with strictly feasible P, and the multipliers MOSEK returns then give a much weaker
lower bound with my own weak-duality evaluation (fl_dual_lb.m: 177.87 vs 177.995 unscaled at N = 10;
85.53 vs 85.661 at N = 12). Conclusion supported by the evidence: **the Re^2 scaling of the LMI, not
the tolerance setting, makes MOSEK stop at a feasible but suboptimal P, 1e-5 to 3e-4 above the optimum,
and the excess grows with N**. This is also the direction and size of the paper's N = 48 value relative
to the low-rank bracket (report: +4.4e-6), see g2.

For the requirement "gamma must match the direct solve to 4 significant figures": against the baseline
as it is run, 4 figures agree for N = 10-20 (178.0, 85.66, 36.03, 32.17) and FAIL at N = 24
(31.24 vs 31.23). The failure is on the baseline's side (its gamma is not the optimum: a feasible P with
lower gamma exists, F5 table), not a defect of the code.

### F6 (minor, confirmed) - The forward-Euler certificate is not a rigorous bound for the exact propagator; in all cases the bound still holds by a wide margin. (physics of Eq. 24 vs Eq. 17-18)

q4_physics_fluid.csv (short window): max_t G(t) is 76.23, 38.85, 11.25, 9.90, 9.45 for N = 10, 12, 16,
20, 24, against low-rank gamma 178.00, 85.66, 36.03, 32.17, 31.23: gamma exceeds max G by a factor
2.2-3.3; PASS in every case. But for the exact one-step propagator Phi_j = expm(A_{j+1} dt) (the pairing
of Eq. 17), the ratio rho_j = lambda_max(P_j^{-1/2} Phi_j' P_{j+1} Phi_j P_j^{-1/2}) reaches 1.026, 1.083,
1.019, 1.019, 1.020 (product over j: 1.35, 1.74, 1.24, 1.23, 1.23): the Lyapunov function of the
forward-Euler LMI does increase along exact trajectories. The LMI is a first-order (in dt = 1)
approximation of P_dot + A'P + PA <= 0, so Eq. (24) gives an upper bound of G(t) only up to O(dt)
effects; it is not a certificate for the sampled system of Eq. (17) and not for the continuous one.
The rigorous bound using the measured rho_j (lambda_max(P_1) * prod max(rho_j,1) / lambda_min(P_n)) is
still 21-98 times the true growth from t1. A second, smaller mismatch: the baseline's G(t) starts at t0
while P_1 sits at t1, so the step t0 -> t1 is not covered; here growth from t1 (78.53, 42.01, 11.87, 10.47,
9.93) is actually larger than growth from t0, and also below gamma. These are properties of the paper's
method, not of the code under test.

### F7 (minor, confirmed) - The code's `valid` flag is a tolerance verdict, not a strict one. `lowrank_lmi.m:122-123`

`valid = (worst <= 0) && (minP >= 1 - tolP)`, tolP = max(1e-12, 100*eps*maxP). My own check of the
short-window low-rank P (baseline A): max eig M_j <= -2.5e-10 (strict) but min eig P_j - 1 = -6.7e-16
(N = 10), -3.3e-16 (12), -8.2e-15 (16), -4.9e-15 (20), -6.2e-15 (24) (from the code's logs; my N = 10
check: -6.66e-16). Strict verdict: FAIL by 1-8 ulp; tolerance-only: PASS; the repaired gamma
(all P_j divided by min lambda_min) changes gamma by < 1e-14 relative. Not a practical issue at gamma ~
30-180; at gamma ~ 1.6e5 the allowance 100*eps*gamma = 3.6e-9 is still small but see g2.

### F8 kz != 0 (see section 2, q1_kz). [filled in below if the run finished]

---------------------------------------------------------------------------------------------------

## 2. Table of the tests I own

| test | case | numbers | PASS/FAIL |
|---|---|---|---|
| q1_decoupling | all baseline A (N=10-24, 3 windows/files) and code A (N=10-24) | off-diagonal nnz = 0; max eig H22 from -0.01782 (N=10) to -0.01649 (N=24) | PASS (all 14 rows) |
| q1_fullvsblock | N = 10, short | full 178.0016435 vs vel 178.0013529 (1.6e-6); both MOSEK outputs infeasible at 1e-10 | FAIL (criterion 1e-6 too tight for MOSEK; proof in F1 settles it) |
| q1_fullvsblock | N = 12, short | 85.6624572 vs 85.6624369 (2.4e-7); padded P max eig M = +1.7e-10 | FAIL (same reason: padded P not tolerance-feasible because the solver P is not) |
| q1_kz | kz = 1.6, N = 10, 12 | see section F8 | see F8 |
| q2_baseflow | baseline + code A, short window N = 10-24 | U error 1.2e-9-2.8e-9; slices at t0+j*dt | PASS |
| q2_baseflow | baseline t0 = -1 (t = 0..30) N = 10, 12, 16 | U error 2.5e-6-3.9e-6, only at t = 0 | FAIL (t = 0 slice: series truncation; not used by baseline or code) |
| q2_weight | N = 10-192 | V'V identity error <= 7e-14, D1 skew exactly | PASS |
| q3_timegrid | N = 10, 12, 16 | identity A_t00(j) = A_t0m1(j+1) exact (max diff 0); code grid = baseline grid; paper-literal minus baseline gamma +1.9e-7, +2.6e-7, +1.0e-6 | PASS |
| q4_physics | short window N = 10-24 | max G 76.23 / 38.85 / 11.25 / 9.90 / 9.45 vs gamma 178.00 / 85.66 / 36.03 / 32.17 / 31.23 | PASS (5/5) |
| g2_baseline | short window N = 10-24 | baseline above low-rank gamma by 8.9e-6, 1.3e-5, 2.9e-5, 3.1e-5, 2.5e-4; baseline P strictly feasible | (explanatory; no PASS column) |
| g2_scaling | short window N = 10, 12, 16 | see F5 | (explanatory) |
| g1 | paper window N = 10, 12, 16, 24, 32, 48 (rho = 1e8), N = 24 default rho | - | **PENDING** (no paper-window file existed) |
| g2 | paper window N = 10, 12, 16 baseline_full vs low-rank | - | **PENDING** |
| g2_scaling | paper window N = 10, 12, 16 | - | **PENDING** (needs baseline_aonly_*_T200_t020 and the heavy lock) |

## 3. What I could not run, and why

- **Test g1 (all rows) and the paper-window part of g2**: `lowrank_dump_N*_T200_t020*.mat`,
  `baseline_aonly_N*_T200_t020.mat` and `baseline_full_N*_T200_t020.mat` did not exist when I finished
  (queue q2 had not started). `g_fluid.m` writes PENDING rows for them now and fills them when re-run.
  It computes, per N: LB, gamma, relative differences to the paper values, inside-bracket and 4-figure
  verdicts, own full-size check (min eig P - 1, max eig P - gamma, max eig M_j, |M_j|, tolerance), strict
  and tolerance-only verdicts, repaired gamma, the 5 tightest steps (g_tight_fluid.csv), the orig-vs-dump
  gamma difference, and for g2 the baseline's gamma against the bracket, own check of its P, and MOSEK's
  log summary. The report's Table 3 claims (LB 121847.131 / 140027.408 / 160480.889, gamma 121847.689 /
  140029.509 / 160483.657, max eig M <= -2.5e-9, min eig P - 1 >= -1.5e-11) are therefore NOT yet
  checked by me.
- **g2 statement for N = 48, prepared but not proven**: if the low-rank P at N = 48 passes the full-size
  check with the baseline's A_j, the true optimum is <= 160483.657 and the paper's 160484.368 is above
  the optimum by about 4.4e-6, the same direction as every short-window baseline solve in F5 (and smaller
  than at N = 24 short window, 2.5e-4). The margin question at gamma ~ 1.6e5: |M_j| ~ |A_j| |P_j| is of
  order 1e5-1e8, so eps*|M_j| is 1e-11 to 1e-8; a reported max eig M of -2.5e-9 may be within
  double-precision round-off, which is why the numerical analyst's vpa check of the tightest steps is
  needed (round 2). The paper's own run (MOSEK 10.2, cluster) cannot be reproduced here.
- Own SDP solves in the paper window (g2_scaling T200_t020) need the lock and the A files; not run.
- I did not run the code under test at kz != 0 at large N (only N = 10, 12; see F8).

## 4. Questions / challenges for the other two reviewers

1. To the numerical analyst: please run the vpa check on the 5 tightest steps from g_tight_fluid.csv for
   the paper-window N = 24, 32, 48 once they exist, and on the low-rank P at N = 48 in particular: is
   max eig M_j < 0 in exact arithmetic with the baseline's A_j (in double), and is min eig P_j >= 1?
2. To both: the low-rank LB at N = 10 short window is 177.800 against gamma 178.0014 (gap 1.1e-3, logs);
   my own weak-duality bound from MOSEK multipliers is tighter there (177.99952 at full size, 178.00018 on
   the velocity block, fl_dual_lb.m). Does anyone see the code's LB closing to the 1e-6 gaps of the
   report at N <= 12? (It does at N = 16-24: gaps 1.5e-6, 2.0e-6, 1.3e-6.)
3. To both: the brief's acceptance test "gamma matches the direct solve to 4 significant figures" fails
   at N = 24 short window (31.24 vs 31.23) because the baseline's direct solve is suboptimal (F5). Do you
   agree the reference should be the certified bracket plus an unscaled direct solve, and not the
   baseline's value?
4. To the skeptic: can you find any j or N where `dual.Afull` differs from the baseline's `A` by more than
   round-off? I only compared at 1e-9 relative and through the recovered base flow.

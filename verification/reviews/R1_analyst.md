# R1 - Numerical analyst (role `analyst`)

Scripts: `verification/scripts/analyst/` (all `an_*.m`). Results: `verification/results/c_analyst.csv`,
`c_analyst_steps.csv`, `d_analyst.csv`, `f_analyst.csv`, `f_analyst_attack.csv`. Own data:
`verification/data/analyst_*.mat`. Every number below is copied from one of those CSVs or from the
MOSEK logs `verification/scripts/analyst/an_direct_N*.log` / `verification/logs/baseline_full_*.log`.

(Sections 2-4 are at the end; section 1 starts with the derivation, as required.)

Hand-over note: sections 1a-1d were written by the first analyst; the second analyst re-read them,
found no error in the derivation, and finished tests c, d, f (sections 1e, 2-4). Two corrections to
the first analyst's plan are recorded in 1e: YALMIP's `dual()` returned all-NaN multipliers for every
direct solve, so the certified lower bounds of test d come from an own dual SDP (`an_direct_dual.m`),
not from YALMIP's duals; and the "tight" direct solves at N <= 20 did NOT finish at tight tolerances
(MOSEK stalled at 1e-12 and 1e-10 and the script fell back to default tolerances).

---------------------------------------------------------------------------------------------------

## 1a. Derivation on paper: the dual of Eq. (24)

Notation. All P_j, Lambda_j, Omega_j, Y_j are n x n complex Hermitian (n = 2(N-2) at full size).
<X,Z> = Re tr(X Z) = tr(X Z) is the real inner product on Hermitian matrices; X >= 0 means PSD.
M_j(P) = (P_{j+1} - P_j)/dt + A_j' P_j + P_j A_j, j = 1..K-1 (A_j' = conjugate transpose).

Primal (Eq. 24):  min gamma  s.t.  P_j - I >= 0 [mult. Lambda_j], gamma I - P_j >= 0 [Omega_j]
(j = 1..K), -M_j >= 0 [Y_j] (j = 1..K-1).

Lagrangian (multipliers PSD):

    Lag = gamma - sum_j <Lambda_j, P_j - I> - sum_j <Omega_j, gamma I - P_j> - sum_{j<K} <Y_j, -M_j>
        = gamma (1 - sum_j tr Omega_j) + sum_j tr Lambda_j + sum_j <P_j, Omega_j - Lambda_j> + sum_{j<K} <Y_j, M_j>.

Adjoint of the dynamics map: tr(Y A' P) = tr(P Y A') and tr(Y P A) = tr(P A Y), so
<Y_j, M_j> = <P_{j+1}, Y_j>/dt - <P_j, Y_j>/dt + <P_j, A_j Y_j + Y_j A_j'>. Collecting the
coefficient of each P_j (with the conventions Y_0 = 0 and Y_K = 0):

    d/dgamma :  sum_{j=1..K} tr Omega_j = 1
    d/dP_j   :  Lambda_j = Omega_j + (Y_{j-1} - Y_j)/dt + A_j Y_j + Y_j A_j'      (1 <= j <= K-1)
    end case j = 1 : Lambda_1 = Omega_1 - Y_1/dt + A_1 Y_1 + Y_1 A_1'            (no Y_0)
    end case j = K : Lambda_K = Omega_K + Y_{K-1}/dt                               (no Y_K, no A_K term)

Dual:  max sum_j tr Lambda_j  s.t. the above, Lambda_j, Omega_j, Y_j >= 0. Note A_K never appears
(the baseline builds K matrices but uses only A_1..A_{K-1}; so does the code's full check).

Weak duality, as an identity. For ANY Hermitian P_j, real gamma, and ANY (Lambda, Omega, Y)
satisfying the stationarity equations (not necessarily normalised):

    gamma sum tr Omega_j - sum tr Lambda_j = sum <Lambda_j, P_j - I> + sum <Omega_j, gamma I - P_j> + sum <Y_j, -M_j>.

Proof: expand the right side; sum_j <Y_j, M_j> = sum_j <P_j, (Y_{j-1}-Y_j)/dt + A_jY_j + Y_jA_j'> =
sum_j <P_j, Lambda_j - Omega_j>, so the right side is sum<Lambda,P> - sum tr Lambda + gamma sum tr Omega -
sum<Omega,P> - sum<Lambda,P> + sum<Omega,P>. For primal-feasible (P, gamma) and PSD multipliers each
term on the right is >= 0 (trace of a product of two PSD matrices), hence
**gamma >= sum tr Lambda / sum tr Omega** for every feasible gamma, i.e. this ratio is <= gamma*.

Indefinite Lambda (the code's "move the negative part into Omega"). Given any Y_j >= 0 and Omega_j >= 0,
define Lambda_j by the stationarity equation and split Lambda_j = Lambda_j^+ - Lambda_j^- (spectral
positive/negative parts). Then (Lambda^+, Omega + Lambda^-, Y) again satisfies stationarity exactly
(add Lambda^- to both sides) and all three are PSD. Therefore

    gamma* >= sum_j tr Lambda_j^+ / ( sum_j tr Omega_j + sum_j tr Lambda_j^- )         (*)

for ANY Y_j >= 0 and Omega_j >= 0 with a positive denominator. It is not restricted to special
inputs: (*) can never exceed gamma* in exact arithmetic. This is the answer to "can an input make
the formula return something above gamma*": **no - ruled out by the identity above**, since the only
hypotheses used are Y_j = R_jR_j' >= 0 (true for any R_j) and Omega >= 0 (true for WW'/dt). The only
ways a computed (*) could exceed gamma* are (i) floating-point error in forming Lambda_j or its
eigenvalues, (ii) the A_j used differing from the A_j of the problem, (iii) a dual on a sub-block
embedded where the embedding is not dual-feasible (section 1c). All three are tested in test f.

## 1b. Index-by-index comparison with `rigorous_lb` (lowrank_lmi.m:297-319)

Inputs: Rs{l} (l = 1..L), W, s, with e = s+L-1 (line 60, L = e-s+1).

| quantity | dual of Eq. (24) | `rigorous_lb` |
|---|---|---|
| Y_j | Y_j = R_{j-s+1} R_{j-s+1}' for j = s..e, 0 otherwise | `q*q'` with q = coordinates of R (line 308-309) |
| Omega_j | only Omega_s = W W'/dt, others 0 | `p*p'/dt` at l = 0 (prev = W, line 302); `trOm = ||W||_F^2/dt` (317) |
| Lambda_j, j < s | Omega_j = Y_j = Y_{j-1} = 0 -> Lambda_j = 0 | not visited (contributes 0, correct) |
| Lambda_s | W W'/dt - Y_s/dt + A_sY_s + Y_sA_s' | l = 0: `p*p'/dt - q*q'/dt + a*q' + q*a'`, a = coords of A_s R_s: a q' = A_s Y_s, q a' = Y_s A_s'  (correct) |
| Lambda_j, s < j <= e | (Y_{j-1} - Y_j)/dt + A_jY_j + Y_jA_j' | l = j-s, prev = R_{j-1} (line 315): same formula  (correct; A_j multiplies Y_j, the same index) |
| Lambda_{e+1} | Y_e/dt (Y_{e+1} = 0, Omega = 0) | l = L: `p*p'/dt` with prev = R_e (line 311)  (correct) |
| Lambda_j, j > e+1 | 0 | not visited (correct) |
| e+1 <= K? | needed for Lambda_{e+1} to exist | e = e0 from `chain_lb`, whose loop is e = s..Kc = K-1 (line 152), so e <= K-1 and e+1 <= K always. If e+1 = K the end case Lambda_K = Omega_K + Y_{K-1}/dt is exactly what l = L computes. Shifts change only s, and `s > e` is skipped (line 59). |
| value | (*) | `pos/(trOm + neg)` with pos/neg = sums of positive/negative eigenvalues (313-318): exactly (*) |

QR compression (307-311). `[Bq,~] = qr(X,0)` returns Bq with orthonormal columns and X = Bq*Rq, so
range(X) is contained in range(Bq) whatever the rank of X (Householder QR returns orthonormal Q even
when X is rank deficient; when 3r > n, Bq is n x n). Lambda_j = Bq * S * Bq' with S the small matrix
`p*p'/dt - ...`, because p = Bq'*prev etc. and prev = Bq*p exactly in exact arithmetic. For Bq with
orthonormal columns, Bq S Bq' and S have the same nonzero eigenvalues, the rest are 0. So the
compression preserves exactly the eigenvalues (*) needs. In floating point p, q, a carry relative
errors O(eps), i.e. a perturbation of Lambda_j of size O(eps ||Lambda_j||); quantified in test f
(double vs. 64-digit vpa at full size, no compression).

Conclusion of 1a/1b: on paper `rigorous_lb` is a correct evaluation of a valid weak-duality bound,
for any R_j, W. (Status: derived; numerically confirmed by test f, see section 2.)

## 1c. Velocity block only (lines 34-45): is it valid for the FULL problem?

Write A_j = [A11 A12; A21 A22] (velocity / vorticity, Nd = N-2 each).

Lower bound. The code's dual point lives on the velocity block; embedded with zeros,
Y = blkdiag(Y_v, 0), Omega = blkdiag(Omega_v, 0). The full stationarity equation gives

    Lambda_full = [ Lambda_v        Y_v A21' ]
                  [ A21 Y_v           0      ]

A Hermitian matrix with a zero diagonal block is PSD only if the off-diagonal block vanishes. So the
velocity-block value equals (*) for the full problem **iff A21 Y_j = 0 for every j used**, guaranteed
by A21 = 0. A12 does not enter. (Equivalent primal argument: if A21 = 0, the (1,1) block of M_j(P)
for a full P is exactly the velocity-block M_j(P11), so P11 is feasible for the reduced problem and
gamma*_full >= gamma*_v.) If A21 != 0, the psd-split of Lambda_full would change the value, and the
velocity-block number is not a bound for the full problem. Line 40 tests BOTH off-diagonal blocks
against `1e-13*scale` in Frobenius norm: stricter than needed in that A12 is irrelevant, but not exact:
an A21 with ||A21||_F <= 1e-13 max||A_j||_F would be accepted and the bound would then be valid only
up to a perturbation of order ||A21|| ||Y||. For this problem kz = 0 makes Lc = kz*diag(Uy) the zero
matrix and V is block diagonal; in the baseline's A, max|A21| = max|A12| = 0 exactly (column
`max_abs_A21_baseline` of `f_analyst.csv`, all files). So the condition holds exactly here.

Upper bound P_j = blkdiag(P_v, I). Then (P_{j+1}-P_j)/dt = blkdiag(., 0) and

    M_j = [ M_v + 0           Pv A12 + A21' ]
          [ A12' Pv + A21     A22 + A22'    ]

so with A12 = A21 = 0 it is blkdiag(M_v, A22 + A22'); feasibility needs A22 + A22' <= 0 (the Squire
block is energy non-increasing). Measured: lambda_max(A22 + A22') = -0.0178 at N = 10 (an_explore.m);
in any case the code checks the full M_j with its own full A_j (lines 113-116), so the UB validity
does not rest on the decoupling assumption - only on that check being correct (section 1d and test c).

## 1d. Tolerance and round-off audit

Notation: eps = 2.2e-16. For a Hermitian X, a backward-stable eig returns eigenvalues of X + E with
||E|| <= c n eps ||X||, so each computed eigenvalue is within ~ n eps ||X|| of an exact one.

| location | what it does | can it make an invalid result look valid? | size |
|---|---|---|---|
| line 40, `coupling <= 1e-13*scale` | decides to work on the velocity block | yes in principle, if 0 < ||A21|| <= 1e-13 scale (LB not rigorous). Here A21 = 0 exactly. | 0 here (refuted for these data) |
| lines 94, 373, `> 1e-10` | which eigenvectors of H_j are "energy producing" | no: it shapes the subspace U_j and the Schur elimination of the restricted SDP; validity comes only from the full check. A wrong choice can only make the SDP fail (line 378 errors) or the UB worse. | n/a |
| line 117, `worst <= 0` in double | accepts the P_j | yes: worst is the double eig of M formed in double. The error in forming M is ~ eps ||A|| ||P|| plus eig error n eps ||M||. Whether a computed -4e-12 means exact <= 0 cannot be decided in double. | resolved in vpa by test c |
| lines 121-123, `tolP = max(1e-12, 100 eps maxP)` | accepts min eig P_j >= 1 - tolP | yes: valid = true with P_j not >= I. The repair (divide all P_j by min lambda_min) raises gamma by a relative <= tolP ~ 100 eps = 2.2e-14. | measured below 3e-15 (test c) |
| line 121, `UB = maxP` | gamma = largest double eig, no outward rounding | yes by ~ n eps gamma. | measured: exact max eig is below gamma by 1e-14 relative in all cases (test c column max_lmaxP_minus_gamma_vpa) |
| line 118, margin | `max(1e-7, 10*worst)` on attempt 2 | no: affects only the SDP; the attempt-2 result is still put through the same check, and `valid` is recomputed. But `attempt == 2` breaks regardless, so a failing attempt 2 is returned with valid = false (honestly flagged). | n/a |
| `psdpart` (405-408) | projects S_j onto PSD before forming P_j | no for P >= I (it guarantees it in exact arithmetic); it changes the SDP solution, so M_j(P) differs from the SDP's - covered by the full check. | covered by test c |
| slack s, penalty rho (359) | dynamics LMI may be violated by s_j in the SDP | no: a positive s shows up in the full check as worst > 0. rho only influences optimality (UB quality). | covered by test c |
| lines 313-318 | LB in double after QR | in principle yes by O(eps) relative; it cannot turn an invalid bound into a valid one beyond round-off. | measured by test f: double vs 64-digit vpa |
| `orthc` 1e-8 (324) | drops directions | no (subspace choice only) | n/a |

Note on the time grid / A_j: the code's check uses its own `build_A` (closed-form base flow), not the
baseline's A. The two differ by 1.2e-14 relative at N = 10 (an_explore.m). All my checks use the
baseline's A.

Correction to the 1d table (second analyst): the row "line 121, `UB = maxP`" says the exact max eig
is below gamma in all cases. That is true for the short window (test c: -2.8e-16 to -1.9e-14), but
NOT for the paper window: exact lambda_max(P_1) - gamma = +4.1e-12 (N=24), +6.6e-12 (N=32),
+9.4e-11 (N=48) (c_analyst_paper.csv). The double eig underestimates the largest eigenvalue by up
to 5.8e-16 relative, so the reported gamma is below the exact max eig of the returned P_j
(tolerance-only violation; repaired gamma in section 2).

## 1e. Method notes for tests c, d, f (second analyst)

- `an_certify.m` (64 digits): every double is converted exactly (`sym(x,'f')`), and every M_j is
  formed in vpa from the baseline's A_j.
  - The repair is a backward scaling recursion Q_j = c_j P_j. It gives Q_j >= (1+1e-24) I and
    M_j(Q) <= -eta I.
  - All 3K-1 resulting inequalities are PROVED by an own LDL' in vpa (pivots > 1e-40) and
    cross-checked by vpa eig.
  - The certified gamma is (1+1e-24) max lambda_max(Q_j), rounded UP to a double.
- `an_paper_cert.m` (50 digits), paper window:
  - Selected steps: exact vpa eig at full size.
  - Rigorous repair over all 179 steps, by LDL' only. It uses the fact that the off-diagonal blocks
    of A_j and P_j are exactly 0 and P_j(2,2) = I exactly (checked). It proves -Mv_j > 0 and
    -(A22_j + A22_j') > 0, hence M_j < 0. It proves a_j < lambda(Pv_j) < b_j, with the double
    extremes widened by 1e-12 + Nd eps ||P_j||. Then gamma_rep = max b / min a, rounded up.
  - The widening dominates the 6e-10 to 1.7e-9 increase; the true violation is ~1e-11.
- Direct solve `an_direct_solve.m`: unscaled LMIs, baseline A_j, MOSEK tolerances 1e-12, then
  1e-10, then defaults.
  - **YALMIP's `dual()` returned all-NaN matrices for every constraint at every N** (an2_diag.m),
    so those multipliers are unusable.
  - The certified lower bound therefore comes from an own YALMIP+MOSEK solve of the DUAL SDP of 1a
    (`an_direct_dual.m`). Its PSD parts are passed as factors to `an_dual_lb.m`, which evaluates
    (*) in 64-digit vpa and rounds down. This is rigorous whatever the dual solver's accuracy.
- Test f (`an_test_f.m`):
  - dual.Rs and dual.W are embedded with zeros into the full space (dual.decoupled = 1 in every
    file), with the baseline's full A_j. Lambda_j comes from the stationarity equation, followed by
    the psd split.
  - The weak-duality identity is checked term by term against the CERTIFIED repaired points
    (Q_j, gamma_cert). At N=24 this is also done in 64-digit vpa, with the exact vpa repair scales.
  - Attack: 300 trials per file. They are random chains (random s, e, rank and scales), perturbed
    copies of the code's point, and scaled copies (which make Lambda indefinite).

---------------------------------------------------------------------------------------------------

## 2. Test tables

### Test c - low-rank P_j, short window, vpa 64 digits, baseline A_j (c_analyst.csv, c_analyst_steps.csv)

"orig" files (original lowrank_lmi.m) are bit-identical to the dump runs in out.P, out.gamma and
out.LB for N = 10..24, so they get the same numbers.

| N | code gamma | min eig P - 1 (exact) | max eig P - gamma (exact) | max eig M (exact) | STRICT | certified repaired gamma | rel. increase | 4 s.f. | REPAIRED CERT |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 178.00143336278182 | -1.01e-16 | -1.30e-14 | -4.79e-09 | FAIL (tolerance only) | 178.00143336278185 | 1.6e-16 | 178.0 = 178.0 | PASS |
| 12 | 85.6624364203374 | -2.83e-16 | -2.81e-16 | -2.53e-10 | FAIL (tolerance only) | 85.662436420337428 | 3.3e-16 | 85.66 = 85.66 | PASS |
| 16 | 36.02910577712597 | -2.71e-15 | -5.24e-15 | -2.10e-09 | FAIL (tolerance only) | 36.029105777126063 | 2.6e-15 | 36.03 = 36.03 | PASS |
| 20 | 32.167814200095869 | -2.04e-15 | -1.88e-14 | -1.63e-09 | FAIL (tolerance only) | 32.167814200095918 | 1.5e-15 | 32.17 = 32.17 | PASS |
| 24 | 31.231387888380716 | -2.37e-15 | -1.84e-14 | -3.12e-09 | FAIL (tolerance only) | 31.231387888380773 | 1.8e-15 | 31.23 = 31.23 | PASS |

The dynamics LMIs hold strictly at every step and every N, with exact margins of 2.5e-10 to 4.8e-9.
The only strict failure is P_j >= I, violated by at most 2.7e-15. It comes from forming
P_j = I + U psdpart(S) U' in double (lowrank_lmi.m:108) and is accepted through tolP (122-123).
After the repair gamma is unchanged to 15 digits.

### Test c add-on - paper window, rho = 1e8, vpa 50 digits, baseline A_j (c_analyst_paper.csv)

Steps checked: the 5 tightest steps from g_tight_fluid.csv. The box is checked at those steps
and the next ones, at argmin_j min eig P_j and at argmax_j max eig P_j. The repair covers all
179 steps (LDL').

| N | exact max eig M_j, 5 tightest j | min eig P - 1 (exact, worst j) | max eig P - gamma (exact) | all 179 M_j < 0 (LDL) | code gamma | certified repaired gamma | rel. increase |
|---|---|---|---|---|---|---|---|
| 24 | -3.9907e-09 (j=109), -5.5402e-09 (88), -5.5585e-09 (103), -5.7035e-09 (108), -5.7347e-09 (89) | -8.50e-12 (j=1) | +4.08e-12 (j=1) | yes (min pivot 2.5e-7) | 121847.688961 | 121847.68903429939 | 6.0e-10 |
| 32 | -2.5077e-09 (109), -2.5757e-09 (108), -2.6091e-09 (107), -2.6265e-09 (106), -2.6340e-09 (105) | -8.09e-12 (j=2) | +6.61e-12 (j=1) | yes (3.6e-7) | 140029.508501 | 140029.5086330979 | 9.4e-10 |
| 48 | -3.3998e-09 (110), -3.4138e-09 (109), -3.4281e-09 (105), -3.4306e-09 (107), -3.4455e-09 (106) | -8.62e-12 (j=1) | +9.37e-11 (j=1) | yes (1.5e-6) | 160483.656772 | 160483.65703810388 | 1.7e-9 |

g_fluid.csv found the -3e-9 margins comparable to a round-off ESTIMATE. They are real:
- The exact values agree with the double ones to <= 8e-15 absolute.
- Every dynamics LMI holds strictly.
- The box fails strictly by ~8.5e-12 (P >= I), and gamma is exceeded by up to 9.4e-11. Both are
  tolerance only.
- The certified repaired gamma differs from the code's by <= 1.7e-9 relative, and 4 s.f. are
  unchanged.
- The paper CSV value for N=24 (121847.188985181) lies inside the certified interval
  [121847.13120528 (vpa LB, test f), 121847.68903429939].

### Test d - own unscaled direct solve, baseline A_j (d_analyst.csv)

The direct interval is [certified LB from the own dual SDP (vpa, rounded down), certified UB of
the repaired direct P]. PASS = intervals intersect AND |gamma_direct - gamma_lowrank|/gamma < 5e-5.

| N | MOSEK tol used / status | direct P strict? (min eig P - 1, max eig M) | direct certified interval | low-rank [LB, gamma] | rel diff | 4 s.f. direct / low-rank / baseline | baseline vv_tt (strictly feasible; certified) | PASS |
|---|---|---|---|---|---|---|---|---|
| 10 | default (1e-12, 1e-10 stalled) / OPTIMAL | no (-8.6e-11, +5.9e-12) | [178.0011250974278, 178.00164349891367] | [177.800026398566, 178.001433362782] | 1.18e-6 | 178.0 / 178.0 / 178.0 | 178.003011905659 (yes; 178.00300925526935) | PASS |
| 12 | default / OPTIMAL | no (-7.4e-10, +9.9e-11) | [85.662373920454044, 85.662457277472399] | [85.6623701066273, 85.6624364203374] | 2.43e-7 | 85.66 / 85.66 / 85.66 | 85.6635279184672 (yes; 85.663524885855509) | PASS |
| 16 | default / OPTIMAL | no (-4.5e-11, +1.2e-12) | [36.029088829221443, 36.029109009827707] | [36.0290522127208, 36.029105777126] | 8.97e-8 | 36.03 / 36.03 / 36.03 | 36.0301372873552 (yes; 36.030136622564292) | PASS |
| 20 | default / OPTIMAL | no (-3.1e-12; M ok) | [32.167762236233955, 32.16781282908461] | [32.1677490680235, 32.1678142000959] | 4.26e-8 | 32.17 / 32.17 / 32.17 | 32.1688034655092 (yes; 32.168802650995637) | PASS |
| 24 | 1e-10 / OPTIMAL (1e-12 stalled) | no (-5.2e-12; M ok) | [31.231349049603036, 31.231403560852154] | [31.231347768052, 31.2313878883807] | 5.02e-7 | 31.23 / 31.23 / **31.24** | 31.239272368583 (yes; 31.239272090219792) | PASS |

rel diff = certified direct UB vs the low-rank gamma. The own dual SDP solver values were
178.001240885, 85.662378862, 36.029089299, 32.167788564 and 31.231379819. The certified bounds
(PSD-truncated, vpa) are lower by 1e-9 to 1e-6 relative.

Combined certified bracket for gamma* (best certified LB, best certified UB):

| N | best certified LB | best certified UB |
|---|---|---|
| 10 | 178.0011250974 | 178.0014333628 |
| 12 | 85.6623739205 | 85.6624364203 |
| 16 | 36.0290888292 | 36.0291057771 |
| 20 | 32.1677622362 | 32.1678128291 |
| 24 | 31.2313490496 | 31.2313878884 (relative width 1.2e-6) |

The low-rank gamma is within 1.7e-6 relative of a certified LB at every N.

**S8 (N = 24, short window): the optimum is 31.2314, not 31.2393.**
- gamma* is certified to lie in [31.2313490, 31.2313879].
- 31.2393 is the baseline's vv_tt, 31.239272368583. It is a strictly feasible point (certified
  31.239272090), but it is 2.52e-4 relative above the optimum and differs at 4 s.f. (31.24 vs 31.23).
- The baseline's excess grows with N: 7.7e-6, 1.25e-5, 2.85e-5, 3.08e-5, 2.52e-4 for
  N = 10, 12, 16, 20, 24. This is consistent with Re^2-scaled LMIs and default tolerances (S9).
- The baseline's P is strictly feasible (min eig P - 1 >= +5.4e-9, max eig M <= -3.6e-9). The
  solver simply stops early.

### Test f - low-rank LB rebuilt at full size (f_analyst.csv, f_analyst_attack.csv)

| file | s..e | max abs A21 / A12 (baseline) | offdiag Lambda_full | LB mine double | LB mine vpa (64) | code out.LB | rel (double / vpa) | identity residual | terms >= 0 | PASS (1e-9) |
|---|---|---|---|---|---|---|---|---|---|---|
| N10 T30 | 10..29 | 0 / 0 | 0 | 177.800026398554 | 177.800026398559 | 177.800026398566 | 6.9e-14 / 4.0e-14 | 1.2e-12 | yes (low-rank Q, direct Q) | PASS |
| N12 T30 | 12..29 | 0 / 0 | 0 | 85.6623701066233 | 85.6623701066255 | 85.6623701066273 | 4.6e-14 / 2.1e-14 | 9.1e-10 | yes / yes | PASS |
| N16 T30 | 15..29 | 0 / 0 | 0 | 36.0290522127194 | 36.0290522127204 | 36.0290522127208 | 3.7e-14 / 9.7e-15 | 1.3e-9 | yes / yes | PASS |
| N20 T30 | 16..29 | 0 / 0 | 0 | 32.167749068022 | 32.167749068023 | 32.1677490680235 | 4.5e-14 / 1.3e-14 | 1.0e-9 | yes / yes | PASS |
| N24 T30 | 16..29 | 0 / 0 | 0 | 31.2313477680501 | 31.2313477680514 | 31.231347768052 | 6.2e-14 / 2.0e-14 | 6.8e-10; **vpa 1.3e-65, 2.5e-66** | yes / yes (vpa too) | PASS |
| N32 T30 | 16..29 | 0 / 0 | 0 | 31.0367321748427 | 31.0367321748454 | 31.0367321748463 | 1.2e-13 / 2.9e-14 | 2.0e-10 | yes (raw P) | PASS |
| N48 T30 | 16..29 | 0 / 0 | 0 | 31.5522841115878 | 31.5522841115949 | 31.5522841115987 | 3.5e-13 / 1.2e-13 | 9.2e-10 | yes (raw P) | PASS |
| N10 T200 rho1e8 | 1..104 | 0 / 0 | 0 | 216175.420412926 | 216175.420491174 | 216175.42049282 | 3.7e-10 / 7.6e-12 | 9.1e-11 | yes (raw P) | PASS |
| N12 T200 | 1..106 | 0 / 0 | 0 | 161747.986598849 | 161747.986660159 | 161747.986660724 | 3.8e-10 / 3.5e-12 | 1.5e-10 | yes | PASS |
| N16 T200 | 1..107 | 0 / 0 | 0 | 102526.183403095 | 102526.183452555 | 102526.183453014 | 4.9e-10 / 4.5e-12 | 5.3e-10 | yes | PASS |
| N24 T200 | 1..109 | 0 / 0 | 0 | 121847.131047831 | 121847.13120528 | 121847.131211938 | **1.35e-9** / 5.5e-11 | 2.6e-9 | yes | FAIL (double only) |
| N32 T200 | 1..110 | 0 / 0 | 0 | 140027.407665613 | 140027.40804185 | 140027.40805785 | **2.80e-9** / 1.1e-10 | 1.1e-9 | yes | FAIL (double only) |
| N48 T200 | 1..111 | 0 / 0 | 0 | 160480.88750918 | 160480.888749871 | 160480.888793496 | **8.00e-9** / 2.7e-10 | 8.3e-10 | yes | FAIL (double only) |

N=24 short window, term by term in vpa with certified points; LHS = t1 + t2 + t3 to 1e-65:

| primal point | gamma | t1 = <Lambda+, Q - I> | t2 = <Omega', gamma I - Q> | t3 = <Y, -M(Q)> |
|---|---|---|---|---|
| low-rank Q | 31.231387888380773 | 2.464e-5 | 3.17e-9 | 2.101e-5 |
| direct Q | 31.231403560852154 | 4.964e-5 | 3.67e-9 | 1.384e-5 |

All terms are > 0.
- PSD: Y_j = R_j R_j' is PSD exactly (double eig >= -3.5e-11 is round-off).
- Stationarity after the psd split: residual <= 9.5e-16 relative (double), exact in vpa.
- Full-size Lambda_j has an exactly zero off-diagonal block in every file (A21 = 0 exactly).

Attack: 13 files x 300 = 3900 trials. **No bound exceeded the upper bound** (`exceeds` = 0
everywhere).
- For short-window N = 10..24 the UB is certified (the smaller of the low-rank and direct
  certified gammas).
- Elsewhere it is the code's gamma (`UB_is_certified` = 0). Paper-window N = 24, 32, 48 are
  certified by the add-on above.
- The largest attack values come from slightly perturbed copies of the code's point (e.g. N=24
  short: 31.2313477684 vs UB 31.2313878884).

Verdict on the 1e-9 criterion:
- PASS for all 7 short-window files and paper-window N = 10, 12, 16.
- Paper-window N = 24, 32, 48: my DOUBLE recomputation misses (1.35e-9, 2.8e-9, 8.0e-9), but vpa
  agrees (5.5e-11, 1.1e-10, 2.7e-10).
- The double miss is my own round-off: no QR compression, and Lambda entries of order 1e5. The vpa
  value is the exact value of the code's certificate.
- The CSV keeps FAIL per the pre-registered rule. I flag that the criterion should be judged on
  the vpa value.

## 3. Findings (analyst)

1. note, refuted: "the low-rank gamma is not a valid upper bound". With the baseline's A_j in
   exact arithmetic, all dynamics LMIs hold strictly:
   - short window, N = 10..24;
   - paper window, N = 24, 32, 48, all 179 steps.

   The box P >= I fails by <= 2.7e-15 (short) and <= 8.6e-12 (paper). The rigorous repair changes
   gamma by <= 2.6e-15 (short) and <= 1.7e-9 (paper).
2. minor, confirmed: lowrank_lmi.m:121-123. gamma is the double max eig with no outward rounding,
   and P >= I is accepted with the allowance tolP. Paper window: exact lambda_max(P_1) exceeds the
   reported gamma by up to 9.4e-11 (N=48), and min eig P - 1 = -8.6e-12. So `valid = true` means
   valid up to round-off; certified gammas are given above.
3. minor, confirmed: lowrank_lmi.m:313-318. The LB is evaluated in double with no outward rounding.
   The code's out.LB exceeds the exact value of its own certificate:
   - paper window: +6.7e-6 (N=24), +1.6e-5 (N=32), +4.4e-5 (N=48) absolute, i.e. up to 2.7e-10
     relative;
   - short window: <= 1.2e-13.

   It never crosses an upper bound (certified gaps >= 4.6e-6 relative). Cause: suspected double
   round-off; the 1.2e-14 code-A vs baseline-A difference is not excluded.
4. note, confirmed: rigorous_lb's formula and the velocity-block reduction (lines 34-45) are exact
   for these data, because A21 = A12 = 0 exactly. The low-rank LB is a valid weak-duality bound,
   and 3900 adversarial inputs never exceeded a certified UB.
5. note, confirmed (S8): the N=24 short-window optimum is 31.2314 (certified [31.2313490,
   31.2313879]). The baseline's 31.2393 is feasible but suboptimal by 2.5e-4 relative and differs
   at 4 s.f.
6. note, confirmed: low-rank vs own direct solve: rel diff <= 1.2e-6 (N = 10..24), the same at
   4 s.f., and test d PASSES at every N. The low-rank gamma is below the direct certified UB at
   N = 10, 12, 16, 24.
7. note (method): YALMIP `dual()` returns NaN for these complex Hermitian LMIs (an2_diag.m). The
   first analyst's an_yal2c path is unused; lower bounds come from an own dual SDP.
8. note (method): MOSEK at 1e-12 stalls (UNKNOWN) at every N, and 1e-10 succeeds only at N=24. For
   N <= 20 the direct solve is the default-tolerance one. This is irrelevant for rigour, since
   everything is certified afterwards.

## 4. Not run / pending; questions

- Test c, paper-window N = 10, 12, 16 and the default-rho N=24 file: not run (not requested).
  `an_test_c_paper(N, sfx, steps)` checks any paper-window file and any list of steps; `steps =
  1:179` gives the full repair. `an_paper_cert(Ns)` gives the LDL-based full repair.
- Paper-window direct solve: not run (BRIEF forbids it at N >= 24).
- Skeptic: does your exact check of the baseline vv_P at N=24 also give strict feasibility (mine:
  min eig P - 1 = +5.4e-9, max eig M = -3.6e-9)? Then S8 is a solver-accuracy issue, not a
  feasibility issue.
- Fluid: your round-off estimate 10 eps |terms| exceeded the margin at N=48. The exact values agree
  with the double ones to about 1e-15 relative, so that estimate is pessimistic by about 1e5.


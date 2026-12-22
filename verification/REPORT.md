# Adversarial verification of `Test/lowrank_lmi.m` — final report

Date: 2026-11-17. MATLAB R2026a, YALMIP, MOSEK 11.2.

**Requirement checked.** Eq. (24) of Wei, Zhao & Liu (ACC 2026), with the A_j, forward-Euler step and box of `Test/transcient_growth_new.m`:
- gamma must match the direct solve to 4 significant figures;
- every reported gamma must be a valid upper bound, backed by P_j checked at full size.

**How the evidence was produced.**
- Three independent round-1 reviewers wrote their own code:
  - a skeptic: tests a, b, e;
  - a numerical analyst: tests c, d, f;
  - a fluid dynamicist: test g plus the physics checks.
- One round-2 debate followed (`reviews/R2_skeptic2.md`, `reviews/R2_analyst2.md`).
- The orchestrator reran test g and re-read the headline CSVs.
- Every check uses the **baseline's** A_j (`data/baseline_*.mat`), not the code's own.
- "Strict" means no allowance at all. "Certified" means exact evaluation in 50–64-digit vpa, with the doubles taken as exact, followed by outward rounding.

Protected files: SHA-256 values were re-checked at the end and all are `OK` (`protected_files.sha256`). Nothing outside `verification/` was modified. `lowrank_lmi.m` was never edited, so there is no `CHANGES.md`.

---

## 1. Test table

Windows:
- **SW** (short window): t0 = 0, T = 30, K = 30.
- **PW** (paper window): t0 = 20, T = 200, K = 180, rho = 1e8 unless stated.

| Test | Case | Key numbers | Result | Source |
|---|---|---|---|---|
| a | Code A_j vs baseline A_j, all 14 dump files (SW N=10–48, PW N=10–48) | max abs diff 3.7e-14, max rel diff 2.9e-14. A ±1 index shift would give 7.8e-3 to 8.4e-2. Vel/vort coupling blocks exactly 0. K and the grid t0+i·dt (i=1..K) are identical in both codes. | **PASS** | `results/a_skeptic*.csv`, `a2_crosscheck_analyst2.csv` |
| a′ | A-only variant vs full baseline (N=16, 20, 24) | bit-identical `A` | **PASS** | skeptic R1 |
| b | Checker on out.P, SW N=10–24, double | max eig M_j between -4.79e-9 and -2.53e-10 (always j=29). min eig P_j − 1 as low as -8.2e-15, so P ≥ I fails strictly. | **STRICT FAIL / tolerance-only PASS** | `results/b_skeptic*.csv` |
| b | Repaired gamma (scale every P_j by 1/min λmin), SW N=10/12/16/20/24 | 178.001433362782 / 85.6624364203375 / 36.0291057771261 / 32.167814200096 / 31.2313878883808; relative increase ≤ 2.6e-15; 4 s.f. unchanged | PASS after repair | same |
| c | Test b in vpa (50–64 digits), SW N=10–24 | Every M_j < 0 proven by LDL (89 = 3K−1 checks at N=24). P ≥ I fails by ≤ 2.7e-15. Certified gamma at N=24: 31.231387888380716 → **31.231387888380773**. orig output bit-identical to dump output. | **STRICT FAIL / PASS after repair** | `results/c_analyst.csv`, `c_analyst_steps.csv` |
| c-PW | vpa on PW N=24/32/48, tightest steps | exact max eig M: -3.99e-9 (j=109) / -2.51e-9 (j=109) / -3.40e-9 (j=110); all 179 M_j < 0 by LDL. min eig P − 1 ≈ -8.5e-12. max eig P_1 − gamma = +4.1e-12 / +6.6e-12 / +9.4e-11. Certified gamma: **121847.68903429939 / 140029.5086330979 / 160483.65703810388** (+0.6 to 1.7e-9 relative over the code's value). | **STRICT FAIL / PASS after repair** | `results/c_analyst_paper.csv` |
| d | Own unscaled YALMIP+MOSEK solve with the baseline A_j and certified bounds from its own dual: SW N=10, 12, 16, 20, 24 | Certified direct intervals intersect [LB, gamma] at every N. Relative \|gamma_lowrank − gamma_direct\| is 1.2e-6 / 2.4e-7 / 9.0e-8 / 4.3e-8 / 5.0e-7 (< 5e-5). 4 s.f. agree everywhere. N=24: direct [31.231349049603036, 31.231403560852154], low-rank [31.231347768052, 31.2313878883807]. | **PASS** | `results/d_analyst.csv` |
| d / S8 | Unchanged baseline vs the certified optimum | Baseline gamma is too high by 7.7e-6 (N=10), 1.2e-5, 2.9e-5, 3.1e-5, and **2.52e-4 at N=24** (31.239272 vs gamma* ∈ [31.2313490, 31.2313879]: 31.24 vs 31.23 at 4 s.f.). The baseline's P is strictly feasible, so the value is a valid but suboptimal upper bound. MOSEK reported OPTIMAL anyway. | baseline suboptimal; low-rank correct | `d_analyst.csv`, R2_skeptic2 |
| e | Mutations through checker b | 0.999·P: min eig P − 1 = -1e-3, **caught**. gamma −0.1%: **caught** (caught from about 1e-15). A_j index shift, dt change, P_{j+1}+δI: caught. Mutation (4) at j=1 stays feasible because the margin there equals the vorticity eigenvalue -0.01782; a mutation sized to that margin is caught. | **PASS** (the pre-registered row at j=1 was ill-posed; agreed by round 2) | `results/e_skeptic*.csv` |
| f | Y_j, Omega, Lambda_j rebuilt at full size from the dumped duals, baseline A_j: SW N=10–48 and PW N=10, 12, 16 | Lambda, Omega PSD; full-size LB reproduces out.LB to ≤ 1.2e-13 relative | **PASS** | `results/f_analyst.csv` |
| f | PW N=24/32/48 | The double recomputation misses the 1e-9 criterion (1.35e-9 / 2.8e-9 / 8.0e-9); the vpa recomputation agrees to ≤ 2.7e-10. out.LB is 4.4e-5 (absolute) above the exact value of its own certificate at N=48. | **FAIL as pre-registered** (the gap is round-off in the checker and in the code's LB, not in the certificate; see problem P3) | same |
| f | Weak-duality identity at N=24, vpa | holds to 1e-65; all three terms ≥ 0 for both certified primal points | **PASS** | same |
| f | Random-dual attack, 3900 trials | none exceeded a certified UB | **PASS** | `results/f_analyst_attack.csv` |
| g | PW vs the paper CSV | see Section 2 | **PASS** (4 s.f.) | `results/g_fluid.csv`, `c_analyst_paper.csv` |
| g | Default rho (1e4), PW N=24 | max eig M = +0.819; `valid = 0`; prints NOT VALID; returns gamma = 38866, **below its own LB of 121847** | correctly flagged, but setting-dependent (P2) | `g_fluid.csv`, R2_analyst2 |
| g2 | Baseline direct solve in PW, N=10/12/16 | 216179.64 / 161748.14 / 102530.56; MOSEK "Viol. con" 2e-2 / 1e-2 / 6e-3 | see 4-figure caveat (P4) | `results/g2_baseline_fluid.csv` |
| phys | kz=0 decoupling, base flow, grid | Coupling exactly 0; vorticity block of A+A′ ≤ -0.0165; proof gamma_full = gamma_vel UPHELD; base flow matches an independent PDE solve to 1e-9; paper-literal grid (A(t0) included) changes gamma by 1e-7 to 1e-6, within solver noise | **PASS** | `reviews/R1_fluid.md`, R2_analyst2 |

## 2. Test g: paper window

Short-window ("SW") values in the tables below come from the low-rank code with `rho = 1e8`. The certified gammas are from test c-PW.

| N | code LB | code gamma | certified gamma | gap | paper CSV | paper − certified UB |
|---|---|---|---|---|---|---|
| 10 | 216175.42 | 221276.996 | — | 2.3% | — | — |
| 12 | 161747.99 | 164126.26 | — | 1.45% | — | — |
| 16 | 102526.18 | 102534.19 | — | 7.8e-5 | — | — |
| 24 | 121847.131 | 121847.689 | 121847.68903429939 | 4.6e-6 | 121847.188985 | inside bracket |
| 32 | 140027.408 | 140029.509 | 140029.5086330979 | 1.5e-5 | 140027.539723 | inside bracket |
| 48 | 160480.889 | 160483.657 | 160483.65703810388 | 1.7e-5 | 160484.368332 | **+0.711 (4.43e-6 rel)** |

At N = 24, 32 and 48 the code's bracket and the paper value agree to 4 s.f.: 1.218e5, 1.400e5 and 1.605e5.

**Why the paper's N=48 value is above the UB.**
- **The paper used the same A_j.** The paper's own growth curves (`Plot/Figure3/G_storages_new_M_1..3.csv`) match our baseline G at N=24/32/48 to 6.5e-15. A different A_j, grid, dt or t0 is therefore refuted (R2_skeptic2).
- **So the paper's value is above the true optimum.** The certified UB 160483.65703810388 comes from a P that is exactly feasible at full size with these A_j. That proves gamma* ≤ 160483.657, and the paper's 160484.368 cannot be the optimum: it overshoots by at least 0.711, or 4.43e-6 relative.
- **The overshoot matches the baseline's known behaviour.** The paper's value comes from the baseline-type direct solve (Re²-scaled LMI, default MOSEK tolerances). Test d **proved** that this solver overshoots in the short window, by 7.7e-6 to 2.5e-4 relative, while reporting OPTIMAL. A 4.4e-6 overshoot fits that pattern.
- **Caveat 1.** In the paper window the overshoot itself is an extrapolation: no direct solve at N ≥ 24 was possible here.
- **Caveat 2.** The paper ran under R2023b on a cluster, and a `.sh` file names a script that is not in the zip. A different solver version or settings are therefore UNRESOLVED, but neither changes the conclusion.
- **Caveat 3.** The Re²-scaling explanation of the overshoot is tested only for N ≤ 16.

## 3. Real problems found

| # | Severity | file:line | Problem | Evidence |
|---|---|---|---|---|
| P1 | minor | `Test/lowrank_lmi.m:121-123` | gamma is the double-precision max eig of P, with no outward rounding. `valid` accepts min eig P ≥ 1 − `100*eps*maxP`. The reported gamma is therefore not itself a rigorous bound: strict P ≥ I fails by up to 2.7e-15 (SW) or 8.6e-12 (PW), and max eig P_1 exceeds gamma by up to 9.4e-11 (PW N=48). | c, c-PW. The repaired, certified gamma is higher by ≤ 1.7e-9 relative; 4 s.f. never change. |
| P2 | major (usability) | `Test/lowrank_lmi.m:356,359`, retry at `:117-119` | Validity depends on `rho` being large relative to gamma, and the code does not enforce this. With default rho in the PW, the safety-margin retry is absorbed by the penalised slack s_j (slack 1.8 − margin 0.98 = the final +0.82), so the retry makes the violation 8× worse. The function still returns gamma = 38866 (below its own LB), and `Test/run_one_lowrank.m` writes it to the CSV next to `valid = 0`. | g, R2_analyst2 (A1). rho = 1e8 worked in all 13 valid runs. |
| P3 | minor | `Test/lowrank_lmi.m:297-319` (LB at `:313-318`) | The LB is evaluated in double with no outward rounding. out.LB is up to 2.7e-10 relative (4.4e-5 absolute at PW N=48) above the exact value of its own certificate. It never crosses a certified UB. | f. Quote the vpa LB instead. |
| P4 | major (scope) | method / `out.gap` | At small N in the PW the restricted-rank UB is far from the optimum: the gap is 2.3% (N=10) and 1.45% (N=12). There the low-rank gamma does **not** match the direct solve to 4 s.f. (221277 vs 216180; 164126 vs 161748). The code reports the gap honestly, but the 4-figure requirement fails for those cases. At N=16 the difference is 3.5e-5, which passes. | g, g2 |
| P5 | note | `Test/lowrank_lmi.m:114` | The full-size check uses the code's own `build_A`, not the baseline's A_j. Harmless here (difference 2.9e-14 ≪ the smallest margin 2.5e-10), but the self-check is not independent. | a |
| P6 | note | `Test/lowrank_lmi.m:40` | The decoupling test uses a 1e-13 tolerance rather than exact zero. It is never exercised: the coupling is exactly 0 in every case, and at kz ≠ 0 the code works at full size. | a, R2_analyst2 |
| P7 | note (paper method, not the code) | Eq. (24) | The forward-Euler time sampling certifies the discretised LMI, not the exact propagator. max G < gamma in every case. | R1_fluid |
| — | finding against the **baseline**, not the code | `Test/transcient_growth_new.m` (Re² scaling, default tolerances) | The baseline direct solve overshoots the optimum by up to 2.5e-4 (SW N=24) and fails 4 s.f. there. The disagreement in the author's Table 2 is the baseline's error, not the low-rank code's. | d / S8 |

The following were looked for and **not** found (refuted):
- a different or shifted A_j;
- dropped constraints or a wrong K;
- a hidden reformulation;
- a checker that passes trivially (test e catches mutations down to about 1e-15);
- an invalid LB;
- a gamma below the true optimum;
- an orig vs instrumented-copy mismatch (bit-identical).

## 4. Not verified

- The author's Octave/SDPT3 and Python claims, and the timing and memory claims in `lowrank_report.pdf`.
- A direct solve in the PW at N ≥ 20 (memory). For N = 24, 32, 48 the low-rank bracket's own width, 1.7e-5 or less, settles 4 s.f. without one.
- Whether the paper's CSV was produced with different solver settings (script missing from the zip).
- The vpa "proofs" use 64-digit floating vpa, not interval arithmetic. The smallest LDL pivot is about 1e39 times the vpa round-off.
- The N=20 baseline timing is invalid because the laptop hibernated; its results are unaffected.

## 5. Verdict

**Yes, with caveats.** `lowrank_lmi.m` solves the original Eq. (24): the same A_j (≤ 2.9e-14), the same forward-Euler step, the same box and all K matrices.
- **Short window, N = 10–24.** Its gamma matches the certified direct optimum to 4 s.f. (relative ≤ 1.2e-6). It is closer to the optimum than the baseline's own solve, which is off by 2.5e-4 at N = 24.
- **Paper window, N = 24/32/48.** It agrees with the paper's values to 4 s.f. The paper's N = 48 value lies 4.4e-6 above a certified upper bound, so it is the paper's direct solve that is slightly suboptimal.
- **Validity of the bounds.** Every gamma returned with `valid = 1` is an upper bound once rounded outward by at most 1.7e-9 relative. In the strict sense the printed number misses by that round-off (P1).

**Caveats that a user of the code must respect:**
1. Quote the certified (outward-rounded) gamma and LB, not the printed doubles (P1, P3).
2. The result depends on settings: `rho` must be large, e.g. 1e8 in the paper window. A run with `valid = 0` returns a meaningless gamma, which must be discarded and never written as a result (P2).
3. The 4-figure requirement holds only where the reported gap is below about 5e-5. It **fails** for paper-window N = 10 and 12 (gap 2.3% and 1.45%). Check `out.gap` every time (P4).

# Matrix-free solver for the time-sampled Lyapunov LMI

Raby Meelar, Work-Study Research Assistant (WSRAP), University of Connecticut, Fall 2026. Advisor: Prof. Chang Liu.

This repository contains my MATLAB solver for the original time-sampled Lyapunov LMI, Eq. (24) in Wei, Zhao and Liu (ACC 2026). The approach in the paper hands the whole problem to MOSEK at full size, and its memory grows roughly like N⁴, so on a laptop it runs out of memory past about N = 48. My solver keeps the problem exactly as written, with the same matrices A_j and constraints as `transcient_growth_new.m`, and it reaches N = 500 on a 32 GB laptop.

Each run gives two numbers. The upper bound γ comes from matrices P_j that I check against every constraint of Eq. (24) at full size, so it is always a valid bound. The lower bound LB comes from weak duality. The true optimum lies between them, and when the two agree to four digits the answer is known to four digits.

## Results

The main case in the paper is Figure 3: a decelerating wall with kx = 1.2, kz = 0, Re = 500 and κ = 0.1, over t = 20 to 200 with a time step of dt = 1.

| N | Lower bound | γ (upper bound) | Paper | My run (laptop) | Paper's direct solve (cluster) |
|---|---|---|---|---|---|
| 24 | 121,847.130 | 121,847.689 | 121,847.19 | 11 min, 7.6 GB | 1.4 h, 21.3 GB |
| 32 | 140,027.408 | 140,029.509 | 140,027.54 | 17 min, 9.8 GB | 3.7 h, 67.7 GB |
| 48 | 160,480.889 | 160,483.657 | 160,484.37 | 17 min, 11.1 GB | 76 h, 539.6 GB |
| 96 | 179,685.398 | 179,686.975 | | 37 min, 5.3 GB | |
| 192 | 187,361.474 | 187,362.233 | | 9.8 h, 9.3 GB | |
| 300 | 189,621.224 | 189,622.955 | | 55 min, 10.2 GB | |
| 500 | 191,036.399 | 191,038.458 | | 1.7 h, 9.7 GB | |

At N = 24, 32 and 48 my bounds agree with the published values to five significant figures. The paper's direct solve at N = 48 took 76 hours and 540 GB on the UConn HPC cluster, while my run took 17 minutes and 11 GB on a laptop. The 9.8 hours at N = 192 is longer than it should be because my laptop went to sleep partway through that run.

The paper also repeats the N = 32 case with smaller time steps, and I reproduced that study as well.

| dt | Lower bound | γ (upper bound) | Paper | My run (laptop) | Paper's direct solve (cluster) |
|---|---|---|---|---|---|
| 1 | 140,027.408 | 140,029.509 | 140,027.54 | 17 min, 9.8 GB | 3.7 h, 67.7 GB |
| 0.5 | 106,436.026 | 106,437.635 | 106,436.91 | 29 min, 18.0 GB | 11.5 h, 189.3 GB |
| 0.2 | 91,656.129 | 91,660.352 | 91,658.64 | 24 min, 21.5 GB | 31.3 h, 367.4 GB |

Every case matches the paper to four significant figures. The paper values come from the authors' repository (`Plot/Figure3/*.csv`), and the cluster costs come from Table I of the paper. The full data is in `results/`, including a shorter test window (t = 0 to 30) that I ran up to N = 500.

Two things came up along the way that I think are worth a closer look. The first is that the baseline's direct solve is not always optimal: at N = 24 in the short window it returns 31.2393, while the certified optimum lies between 31.23135 and 31.23139, and MOSEK still reports the solve as optimal. The second is that γ keeps rising with N. In the paper window it goes from 140,030 at N = 32 to 191,038 at N = 500. My best guess is the grid spacing in `finitediff.m`, which uses dx = 2/N on points that are actually 2/(N−1) apart, but I have not tested that yet.

## Running it

You need MATLAB with YALMIP and MOSEK installed. The two `addpath` lines at the top of `lowrank_lmi.m` point to my install folders, so change them to yours first.

```matlab
out = lowrank_lmi(48);                                                   % short window (t0 = 0, T = 30)
out = lowrank_lmi(500, struct('t0',20,'T',200,'rho',1e8,'maxit',1000));  % paper window, N = 500 (about 1.7 h)
out = lowrank_lmi(32,  struct('t0',20,'T',200,'dt',0.2,'rho',1e8,'maxit',3000));  % smaller time step
```

The printout shows the lower bound, the upper bound γ, the gap between them and the result of the full-size check. If the check fails, `out.gamma` comes back as NaN instead of a number. The physics options (kx, kz, Re, kappa, t0, T, dt, NN) define the problem itself. The solver options, such as `maxit` and `rho`, only change how long a run takes and how tight the gap gets. They cannot make a result wrong, because the full-size check would catch it. `docs/code_guide.pdf` explains every option.

## How it works

The idea behind the solver is that each P_j only needs to differ from the identity in a handful of directions at each time step. The solver first builds a lower bound by optimizing a rank-4 point of the dual problem with L-BFGS, and then it recomputes that bound from scratch so the number does not depend on the optimizer being right. The same dual point tells it which directions matter, usually between 1 and 12 per step. With those directions fixed, one small SDP finds P_j = I + U_j S_j U_jᴴ, and a Schur complement shrinks each dynamics constraint to at most 30 × 30 without any approximation. At the end, the code checks the result against every original constraint at full size and rounds γ up to cover floating-point error.

Because kz = 0 in these cases, the velocity and vorticity parts of A_j are completely decoupled. The solver works on the velocity block alone, which halves the problem size, and it only uses the full matrices for the final check. `docs/code_guide.pdf` walks through the code line by line, and `docs/lowrank_report.pdf` is the full write-up.

## Verification

Before relying on these results, I ran an automated adversarial verification of the code. Three independent checkers, each written from scratch instead of reusing my helper functions, tried to show that the solver was solving a different problem or reporting bounds that do not hold. They confirmed that my A_j match the baseline's to 2.9e-14 and that every reported γ still holds when rechecked in 64-digit arithmetic. The lower bound was also rebuilt independently from the dual problem. The review found three small issues, which I fixed and documented in `docs/CHANGES.md`. The full report is in `verification/REPORT.md`.

## Repository layout

| Path | Contents |
|---|---|
| `lowrank_lmi.m` | the solver |
| `results/paper_window.csv` | every paper-window run, with the paper's values and cluster costs |
| `results/short_window.csv` | short-window runs from N = 16 to 500 |
| `results/paper_window_log.txt` | saved MATLAB printouts |
| `docs/results_summary.pdf` | results tables and notes |
| `docs/code_guide.pdf` | concepts and a line-by-line walkthrough of the code |
| `docs/lowrank_report.pdf` | the full report on the method and results |
| `docs/CHANGES.md` | fixes made after the verification |
| `verification/` | the verification report and the checkers' findings |
| `archive/colgen/` | my earlier column-generation method, which this solver replaced |

## What is left

Memory grows with the number of time steps, mostly while YALMIP builds the SDP. At N = 32 with dt = 0.2 a run already used about 22 to 25 GB, so running N = 500 at the smaller time steps will need the SDP built directly for MOSEK. On very coarse grids (N = 10 and 12 in the paper window) the gap is 1 to 2 percent, so four digits are not certified there.

## Reference

Z. Wei, W. Zhao and C. Liu, "Upper bound of transient growth in accelerating and decelerating wall-driven flows using the Lyapunov method," American Control Conference (ACC), 2026. The baseline code and data are in the authors' repository, `cliu124/Upper_Bound_of_transient_growth`.

# Changes to lowrank_lmi.m after the adversarial verification

The version verified had SHA-256 9f0555237ffcb4bfc1543f35476413b30b936d08c6d416433a130f3644fbae26
(453 lines); the current version has 475 lines.

Only STEP 3/4 (upper bound and check) and one line after STEP 1 changed. The A_j, the dual,
the directions U_j and the restricted SDP are unchanged.

| # | Report item | Change | Effect on numbers |
|---|---|---|---|
| 1 | P2 (rho / retry) | If the full check fails and the SDP used its slack (smax > 1e-8), rho is raised by 1e4 and the SDP re-solved (up to 4 attempts). A safety margin is used only when no slack was used (round-off case). Before, the margin was absorbed by the slack and made the violation 8x worse. | Runs that were valid on the first attempt are unchanged. Paper window with default rho now retries at rho = 1e8 instead of failing. |
| 2 | P2 (invalid output) | If still invalid, `out.gamma = NaN` (and `gap = NaN`). The candidate is kept in `out.gamma_candidate`. `run_one_lowrank.m` then writes NaN to the CSV, so an invalid number can never look like a result. | Only invalid runs. |
| 3 | P1 (box round-off) | `valid` no longer uses the tolerance `tolP`. All P_j are scaled by c = 1/min(1, minP - delta), delta = n*eps*maxP (eigenvalue round-off bound), so P_j >= I holds despite round-off; gamma = c*(maxP + delta) is rounded up. Scaling by c > 0 multiplies every M_j by c, so M_j <= 0 still holds. `out.P` is the scaled certificate. | gamma rises by about 1e-13 relative (short window) and about 1e-9 relative (paper window). 4 figures unchanged. |
| 4 | P3 (LB round-off) | LB = rigorous_lb value * (1 - 1e-8), i.e. rounded down. The verification measured double round-off up to 2.7e-10 relative. | LB lower by 1e-8 relative. 4 figures unchanged. |

New fields in `out`: `gamma_candidate`, `scale`, `rho_used`, `attempts`.

Not changed (report items P4-P7): the small-N paper-window gap (P4), the check using the code's own
build_A (P5, matches the baseline to 2.9e-14), the 1e-13 decoupling tolerance (P6, never exercised),
the forward-Euler method itself (P7, paper's method).

Re-run after the change:
1. Short window N = 24: valid, gamma ~ 31.23138788838 (+~1e-11), LB ~ 31.2313474557.
2. Paper window N = 24, rho = 1e8: valid in 1 attempt, gamma ~ 121847.6891.
3. Paper window N = 24, default rho: attempt 1 fails, rho raised to 1e8, valid; gamma ~ 121847.689.

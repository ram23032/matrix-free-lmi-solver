# Column generation (superseded)

`colgen_lmi.m` was the first low-memory method tried for Eq. (24). It solves a restricted SDP, adds directions from the duals each round, and never removes them.

It was replaced by `lowrank_lmi.m` because:
- its memory grew with every round: at N = 192 it used 25 GB and MOSEK ran out of memory in round 15;
- its certified lower bound did not close beyond N = 16;
- at N = 128 and 192 its fourth significant figure was wrong.

`colgen_report.pdf` describes the method and these results. Kept for reference only.

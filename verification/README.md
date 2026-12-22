# Verification

`REPORT.md` is the final report of an adversarial verification of `lowrank_lmi.m` (November 2026), run with three independent reviewers (a skeptic, a numerical analyst and a fluid dynamicist) who wrote their own test code, followed by one cross-examination round. `reviews/` holds each reviewer's findings.

The report checks the version of the solver before three small fixes, which address its problems P1 to P3.

File references in the report (`results/*.csv`, `logs/`, `data/`, `scripts/`, `gen/`) point to the raw evidence: 372 files, about 66 MB. They are kept out of this repository because of their size and are available on request.

Paths in the report such as `Test/lowrank_lmi.m` refer to the working folder at the time; in this repository the solver is `lowrank_lmi.m` at the top level.

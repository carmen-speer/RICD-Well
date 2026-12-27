# RICD-Well simulation: implementation notes
December 24, 2026. The five scripts were first written for specification 0.2 by ChatGPT, checked line by line and with separate calculations, then moved to specification 0.3 (design draft 12).

**What 0.3 changed in the code:** specific yield is drawn from an independent site estimate and never updated by the pumping record; pumping and renewal are projected at their mean over the last five years with both known (at least three), so the direct deficit fallback in choice 2 below no longer arises; a pumping step-up world (A19) and a dummy version of H9 were added; record-length runs are limited to worlds A1 to A6 in the central case; posterior draws are saved only with `--archive`. The checks were rerun for 0.3 (26 pass). The notes below are the original ones for 0.2.

Five complete scripts are in `src/`. They use Python 3, NumPy, and the standard library only. The validation was executed using Python 3.12.16 and NumPy 2.3.5, with PCG64/SeedSequence 20261224. No Kansas records were used.

## Commands (from the repository root)

```sh
python src/well_checks.py
# These are optional later commands, NOT executed in this delivery:
python src/well_worlds.py --pilot
python src/well_power.py --pilot
python src/well_worlds.py
python src/well_power.py
```

The first command runs deterministic, calibration and independent-reference checks, not a simulation pilot. Part A and Part B default to their full registered workloads. Do not start them until the pilot and planned execution/storage budget have been reviewed. A pilot evaluates five repeats for each applicable world/setting or power case and estimates the full time from measured timings. No runtime estimate is claimed here: the pilot was explicitly not run.

Outputs are JSON and CSV under `data/simulation`. Part A also writes compressed exact posterior draw archives and fitted cutoff inputs, with SHA-256 hashes in its result metadata. This can require substantial disk space; the full design is computationally large. An existing Part A archive can be checked separately with `python src/well_checks.py --archive PATH_TO_NPZ`.

## Implementation choices

These are the open-detail readings explicitly marked with `CHOICE:` in the source, including repeated choices in the scalar reference. No change to a stated simulation rate, grid, forecast horizon or binding comparator was made.

### Model and independent reference
1. A missing January endpoint makes the historical balance interval missing for the ledger as well as the fit. No historical debt is reconstructed across it. The future projection can still use a defined work/renewal deficit in its window; scored prediction origins still require the latest complete balance interval.
2. Margin-only uses the same direct deficit fallback when separate log work/renewal trends are unavailable. This keeps its only structural difference the absence of the ledger.
3. Treat known legal limits as enforceable for H9 unless recent observed use shows a breach; future adherence settings are never read by H9.
December 26, specification 0.5, flex accounts: `base` in `h9_projection` is the yearly limit that returns; `flex_readings` lists what a hidden account could be. A hidden account is given the statutory maximum of five yearly limits. A start is ruled out only when use since then passes six, since one more may be carried over. Where a site stays in, its strength of warning is read from the lawful yearly reading. An account smaller than the maximum is not tried; this limit is stated with the results.

4. Breach status is unknown if a recent multi-year allocation's preceding observed spending is incomplete; do not treat incomplete spending as compliance.
5. Unknown changing or limit status makes H9 unavailable; inactive records with known metadata use the unchanged headline. Deficit fallback leaves H9 unchanged.
6. An unresolved dip or gap that could hide a collapse requires the fresh recovery record before prospective re-entry; an immediately observed isolated rebound resumes scoring at once.

### Part A
7. A4's deliberate return starts with the halfway step and reaches earlier pumping in the second year.
8. A3 obeys its initial ceiling as well as the new binding order; the A3 no-breach assertion covers the entire history.
9. A14 keeps the January that triggers dropout; subsequent pumping and January readings are unavailable.
10. A13's final-figures sensitivity is a separate counterfactual vintage in which the final quantities are treated as initially available. It is explicitly marked retrospective and never describes an actual historical-information forecast.
11. Posterior coverage-status classification uses the modal status, including missing as a class; numerical order breaks exact ties. Report denominators, missing results and separate continuous renewal errors.
12. Compare absolute cumulative residual to absolute nonzero current margin; report raw residual, interval spread and exact-zero margin counts separately.
13. Candidate record length counts the most recent complete annual intervals. Calendar gaps are retained rather than compressed. The shortened-ledger arm omits observations before the earliest selected complete interval, while the fit-only arm retains the full ledger.
14. Truth labels for weather/noise and failure use a 20% change in their latent multipliers across the observed recent-two/earlier-five windows, absent a deliberate-change label. Failure labels count downward changes. This operationalizes the requested confusion breakdown without treating association as cause.
15. Synthetic unusual rainfall is the last two years' mean index at or beyond +/-1 standardized unit; otherwise ordinary.
16. The oracle's current mean is the structural mean of the last completed flow year; it does not receive a regime change beginning in an unobserved flow year.
17. Unknown-outcome bounds are a conservative outer envelope over common unresolved-window outcome assignments. Assignments may include combinations inconsistent across overlapping horizons, so these are not claims of exact physical-path bounds. No whole-test robustness is claimed.
18. World-level pooled paired intervals resample independent repeat-by-cluster units; each paired comparison uses exactly the same resampled units for both predictors.
19. Choose the changing-site cutoffs using pooled central-case classification counts. Exact ties favor the registered provisional pair, then the narrower ratio band. No collapse or predictor scores enter that selection.

### Part B

December 27, specification 0.6: `python src/well_power.py --steady` runs the go-ahead grid and `go_ahead` applies the rule to blind counts. Cases with a tie at steady sites keep their draws and reproduce the full run exactly, so they are not run again.

December 26, specification 0.4: `PLANNED_LEAD` (0.04) and `EARLIER_LEAD` (0.10) sit at the top of `src/well_power.py`. The go-ahead set and the collapse minimum are read at the planned lead; the set at the earlier lead is stored beside them. The minimum number of separate events and the sensitivity cases keep the central rates below. The cases of specification 0.3 are unchanged and reproduce exactly.
20. In the unequal-event case use as near to half as possible for the largest event while leaving at least one collapse in every other event.
21. Spillover uses cyclic numerical cluster order, with distinct starting clusters. Only touched clusters are joined for resampling.
22. The one-departure sensitivity rule applies to the agreement parameters too; infeasible marginal/paired agreements and event combinations are listed, not silently clipped.
23. A collapsing changing block has at least one changing positive forecast. Distinct changing blocks, changing forecasts and collapsing changing blocks are counted separately.
24. Pareto coordinates for stochastic count variables use medians across repeats; 5th and 95th percentiles and means are also reported.
25. Central minimum-separate-event coverage uses 400 blocks, 40 collapses, 20% changing share, equal events, rho=.3 and the central rates/agreement. Sensitivity results are separate.

Part B is conditional on the number of collapsed blocks and events, as ruled. It does not estimate the unconditional chance of reaching those counts. The unknown-outcome envelope, parameter/prior endpoint diagnostics, bootstrap and power studies have not produced empirical simulation results yet.

## Validation

The exact output is in `data/simulation/well_checks.log`; structured results in `well_checks.json` and `well_checks.csv`. Exact reloaded posterior test inputs are in `well_checks_draws.npz`. All executed checks passed. The validation includes an isolated eight-block, one-cutoff A9 reporting-path check; this is not the five-repeat pilot or a full world run. The pilot timing and stochastic-world frequencies remain unrun.

H8 is outside the implementation scope of version 0.2, as stated in the specification. No real-data inference, pass/fail verdict on the theory, fitted Kansas threshold, or substantive power result is claimed.

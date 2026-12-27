# RICD-Well: simulation specification, version 0.7

Version 0.7, December 27, 2026. Adds one simulation to version 0.6, which stands unchanged with its results. Every aquifer here is invented and no Kansas record is read. The rules in section 4 were written before the first run.

# 1. Questions

- **F1.** How large may the error of filled-in pumping reports be before filling in costs false alarms?
- **F2.** Under the final rules of the registration protocol (draft 3), does the tracker still score above both trend rivals?
- **F3.** How often would a set of sites like the one planned for Kansas give a win, using the forecasts themselves and no assumed lead?

# 2. The records

The aquifers are those of version 0.6, section 3, in the central case. A15 is left out because missing records are set here, and A9 because it is scored at one forecast only. A13 uses its final figures, as the headline would. Forecasts run at t = 8 to 29.

- **Rights.** Each block's pumping is divided among rights of unequal size (log-normal, 0.8), each with its own yearly swings.
- **Missing reports.** Half of them are single years at random, half are runs of three years of one right.
- **Missing Januaries:** 2% at random.
- **Late entry.** One site in five starts its record 1 to 10 years late.
- **Logs by date.** The error of the site estimate of specific yield falls in a straight line from 0.40 at the first forecast to 0.25 at the last, and the forecaster is told its size.
- **The map.** Clusters of eight sites, each within 4 miles of its centre, are placed at random over 150 by 200 miles.

The final rules are those of the protocol: the fit from complete years alone, eight balances, reports filled in with the 80% line, a single interior January filled in for the ledger, rivals on recorded levels, and the risk set of the design.

# 3. Runs

- **F1.** Worlds A1, A3, A4, A7 and A18. Four kinds of trial, each with 2% of reports missing: random years, 12 rights; runs of three years, 12 rights; reports missing three times as often in dry years, when each right also pumps more, 12 rights; random years, 5 rights. The rights' own yearly swings are 0.1, 0.25, 0.5, 0.8 and 1.2 on the logarithmic scale. Each case is compared with the same aquifer and complete reports, on the forecasts both can score.
- **F2.** All 21 worlds, 40 repeats of 200 sites, with 1% of reports missing and swings of 0.25; and the same with complete records.
- **F3.** Sets of 1,000 sites drawn by whole clusters from all worlds of F2, with collapsing sites thinned at random to 20, 40, 80 or 160. For each number, 500 sets, with 1,000 resamples of squares of 24 miles on four grids and their envelope.

# 4. Decisions, fixed before the first run

- **F1, the limit.** In each case the error is the 95th percentile of the absolute error of filled-in block totals over usual pumping, found by hiding complete reports in the same pattern. The limit is the largest error, rounded down to a whole percent, at or below which every case has an upper 95% bound of at most 0.01 on the rise in the false-alarm rate. The bound comes from resampling whole aquifers. If no case qualifies, nothing is filled in.
- **F2.** Reported whatever it shows. If the tracker does not score above both rivals pooled over all worlds, registration waits and the reason is sought.
- **F3, the go-ahead.** The table of version 0.6 stands if the chance of scoring above both rivals is at least 80% at 1,000 sites and 80 collapses. If not, the requirement at 1,000 sites rises to the smallest of 80 and 160 that reaches it. The requirement is never lowered on this result.

# 5. Code

`src/final_rules.py`, Python 3 with numpy, on the functions of `src/well_model.py` and `src/well_worlds.py`.

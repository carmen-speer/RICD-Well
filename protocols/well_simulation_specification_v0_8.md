# RICD-Well: simulation specification, version 0.8

Version 0.8, December 27, 2026. Repeats the simulation of version 0.7 with one rule changed, on new invented aquifers. Version 0.6 stands with its results. No Kansas record is read. The decisions in section 4 were written before this run.

**What version 0.7 showed** (`data/simulation/final_rules.json`). With gaps in the records the tracker scored 0.822, the straight line 0.808 and the percentage trend 0.735; with complete records 0.840, 0.809 and 0.732. A set of 1,000 sites would win 70% of the time with 80 collapses and 76% with 160, short of the 80% required, so registration waited.

**The cause.** Years with a filled-in report were kept out of the fit of renewal. One missing report then cost the whole year, and where dry years lose more reports, inflow was read about 6% too high and collapses were missed. In a trial on other aquifers (`src/protocol_trials/where_the_lead_goes.py`) letting them in raised the lead over the straight line from 0.009 to 0.018.

**What changes (ruled December 27).** Filled-in years enter the fit of renewal, with their label. The limit F1 now counts missed collapses beside false alarms. F3 also tries 320 collapses, and repeats every set with complete records.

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

The final rules are those of the protocol: the fit from complete and filled-in years, eight balances, reports filled in with the 80% line, a single interior January filled in for the ledger, rivals on recorded levels, and the risk set of the design.

# 3. Runs

All aquifers are new: repeats 200 onward, where earlier runs used 0 to 101.

- **F1.** Worlds A1, A3, A4, A7 and A18. Four kinds of trial, each with 2% of reports missing: random years, 12 rights; runs of three years, 12 rights; reports missing three times as often in dry years, when each right also pumps more, 12 rights; random years, 5 rights. The rights' own yearly swings are 0.1, 0.25, 0.5, 0.8 and 1.2 on the logarithmic scale. Each case is compared with the same aquifer and complete reports, on the forecasts both can score.
- **F2.** All 21 worlds, 40 repeats of 200 sites, with 1% of reports missing and swings of 0.25; and the same with complete records.
- **F3.** Sets of 1,000 sites drawn by whole clusters from all worlds of F2, with collapsing sites thinned to 40, 80, 160 or 320. For each number, 500 sets, with 1,000 resamples of squares of 24 miles on four grids and their envelope.

# 4. Decisions, fixed before the first run

- **F1, the limit.** In each case the error is the 95th percentile of the absolute error of filled-in block totals over usual pumping, found by hiding complete reports in the same pattern. The limit is the largest error, rounded down to a whole percent, at or below which every case has an upper 95% bound of at most 0.01 on the rise in the false-alarm rate and of at most 0.02 on the extra fall in the hit rate. The extra fall is counted from the case of the same kind with the smallest swings, because missing records cost some hits however well they are filled in, and that cost is no measure of the error. It is reported beside the limit. The bounds come from resampling whole aquifers. If no case qualifies, nothing is filled in.
- **F2.** Reported whatever it shows. If the tracker does not score above both rivals pooled over all worlds, registration waits and the reason is sought.
- **F3, the go-ahead.** The table of version 0.6 stands if the chance of scoring above both rivals is at least 80% at 1,000 sites and 80 collapses. If not, the requirement at 1,000 sites rises to the smaller of 160 and 320 that reaches it. If neither does, registration waits. The requirement is never lowered on this result.

# 5. Code

`src/final_rules.py`, Python 3 with numpy, on the functions of `src/well_model.py` and `src/well_worlds.py`.

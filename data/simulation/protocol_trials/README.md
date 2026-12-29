# Trials of the protocol's rules, December 27, 2026

Made-up wells only. Each trial was run to choose between two ways of writing a rule in the registration protocol. Scripts: `src/protocol_trials/`.

| File | Question | Answer |
|---|---|---|
| `missing_reports.txt` | What happens to the forecasts when pumping reports are missing? | With 1 report in 200 missing, 43% of forecasts are left if every report must be present, and 94% if a missing one is filled in from the right's own recent mean |
| `rad.txt` | Which measure finds the true radius of influence? | The fixed physical coefficient, whenever pumping rises in dry years |
| `rng.txt` | Which rule finds the distance over which wells move together? | An upper bound below 0.10; an interval that only includes zero overstates it |
| `sq.txt` | How large should the resampling squares be, and which of four grids decides? | 24 to 36 miles, and the envelope of all four |
| `drought_tests_draft_1.txt` | Do the drought-survival tests of draft 1 tell a true hypothesis from a false one? | Both could support a false one; sites that fell after the drought now count as standing at its end, and prediction is judged by order |
| `drought_tests_summary.txt` | How do the tests of draft 3 behave, and how much data do they need? | False support in 2% of worlds for weakness first (3% in the smallest cell) and in none for prediction; a failure counts from 60 and 250 usable sites that fell. This replaces the table of draft 2, whose code gave four of the five divisions the wrong rainfall in the tests of prediction and of the answer to dry years |
| `drought_tests_worlds.csv.gz` | Every invented world behind that table | One row for each world and last final January |
| `drought_later_falls.txt` | Can sites tipped by a drought be told from sites already on course? | Roughly: the share read as tipped runs 10 to 18 points too high, and single sites are often misread |
| `log_distance.txt` | Which rule finds how far a neighbouring log still helps? | Hiding nearer logs and smoothing; the rule of draft 4 swung between 0 and 20 miles on the same ground |
| `calibration_recovery.txt` | Do the calibration scripts find the truth on made-up aquifers? | The block radius in 23 of 24 trials; the distance over which wells move together within one band in all 24 |

`draft` is the rule of protocol draft 1, `revised` the alternative tried beside it.

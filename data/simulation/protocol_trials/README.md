# Trials of the protocol's rules, December 27, 2026

Made-up wells only. Each trial was run to choose between two ways of writing a rule in the registration protocol. Scripts: `src/protocol_trials/`.

| File | Question | Answer |
|---|---|---|
| `missing_reports.txt` | What happens to the forecasts when pumping reports are missing? | With 1 report in 200 missing, 43% of forecasts are left if every report must be present, and 94% if a missing one is filled in from the right's own recent mean |
| `rad.txt` | Which measure finds the true radius of influence? | The fixed physical coefficient, whenever pumping rises in dry years |
| `rng.txt` | Which rule finds the distance over which wells move together? | An upper bound below 0.10; an interval that only includes zero overstates it |
| `sq.txt` | How large should the resampling squares be, and which of four grids decides? | 24 to 36 miles, and the envelope of all four |

`draft` is the rule of protocol draft 1, `revised` the alternative tried beside it.

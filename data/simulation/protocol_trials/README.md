# Trials of the protocol's rules, December 27 to 30, 2026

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
| `reciprocal_groups_model.txt` | Can healthy wells be compared with all other wells? | No: that said yes in 99% of worlds where neighbours had no effect; pairs of like wells did so in 0 to 2% |
| `reciprocal_spreading_trouble.txt` | Can the records tell trouble that spreads from water that moves? | Only in part; the test's wording stays with "compatible" |
| `reciprocal_group_definitions.txt` | What makes a group healthy? | Three quarters of the neighbours healthy |
| `reciprocal_repeated_looks.txt`, `reciprocal_main_cause.txt` | One look, or five? | Five looks see far more of a true effect |
| `operation_ended_rule.txt` | When has a block's operation ended? | Below a quarter for five years; two years marks every rested block |
| `still_active_timing.txt`, `still_active_bands.txt` | When are the rights read, and how many blocks does a band need? | Five years later; about 80 blocks for high or low, about 300 for medium, with an earlier interval. The present one is wider and needs somewhat more |
| `limit_response_signal.txt` | What is a clear loss, and which cut binds? | A quarter of the height and 5 feet; a limit at or below 110% of use |
| `near_floor_response.txt` | Which use is a limit measured against? | Use before the loss began; recent use made real limits near the floor look loose |
| `orders_by_area.txt`, `binding_inside_area.txt`, `binding_control_in_time.txt` | How can a binding limit be told from any order? | Inside one area, less the same comparison ten years earlier |
| `limits_and_lasting_cuts_verdict.txt` | Does the limit improve the forecast? | Judged against a version that distrusts every cut; false support 1 to 6%, against 24 to 84% under the earlier rule. `limits_and_lasting_cuts_worlds.py` makes its input first |
| `need_groups.txt` | What does one standard for every well cost? | It misjudges 13% of small and 20% of large wells; groups by need, 4 and 10% |
| `need_group_floor_support.txt` | Does each group's floor pass the design's gates? | Up to 180 acres, always; above 180 acres, never where 15% of wells were drilled for so large a need, and in 8 to 96% of sets where 30% were |
| `share_intervals.txt` | Which interval suits a share from few squares? | One for the number of independent cases, capped by the sizes of the squares, each end at 1.25%; it held the truth in 99 to 100% of trials, against 76 to 95% for resampled squares |
| `unequal_units.txt` | And when one square holds most of the cases, or large squares are unlike the small ones? | The cap keeps a true half from being called a majority where one square dominates: 47% of worlds without it, none with it. With each end at 2.5% the worst world found still gave 4.8%; with each end at 1.25%, the rule now, 2.2% |
| `floor_selection.txt` | Can a floor confirm itself? | It could: 7% of sets with four thin townships passed where the ground limits nobody. Judged by townships that had no part in choosing it, none does, with a few very large townships either |
| `low_use_two_counts.txt` | Does H4 tell unused rights from farms that changed crops? | With both counts, false support falls from 100% to 0% where officials act |
| `tight_limits_pressed.txt` | Does the 90% check keep a passing shock from looking like restraint? | Mostly; the upper end at 110% of the limit closes the rest, and is now the rule |
| `forward_events.txt` | How many events does the forward test need? | At five, the lead swings by 15 points where the true one is 4; at twenty, by 8 |
| `use_before_a_cut.txt` | Which use is a lowered limit held against in H2 and H5? | The larger of early use and use just before the signal, within groups of need, and a verdict only if no other yardstick contradicts it |
| `rebound_lost_blocks.txt` | What if blocks leave the record after a cut (H9)? | Counted against the prediction, false support stays at or below 5%; counted for it, a true difference is never ruled out |
| `reciprocal_ties_and_losses.txt` | Do ties, need and lost wells change the reciprocal test? | No false support without a link between neighbours, once lost pairs are counted against the prediction |
| `scoring_whole_chain.txt` | Does the scoring script tell a true world from a false one, from rights and levels to the verdict? | Yes, within the noise of small places. Where the balance of pumping and inflow holds, the tracker scores 0.838 against 0.800 for the straight line, and a rival fires at 2 of 30 places; where pumping says nothing about the water, one fires at 23 of 30, and at one place the tracker clears both margins by luck. Run with 200 sites and 8 reruns, far fewer than the real test, with the code of protocol draft 10, which replaces the earlier figures |
| `false_worlds_at_full_size.txt` | And at 1,000 sites? | Where pumping says nothing, the tracker leads both rivals by luck at 2 of 40 places, and clears both margins at none |
| `corrections_two_checks.txt` | Do the two checks of pumping corrections tell a deserved lead from an undeserved one, at 1,000 sites? | Both are required (ruled December 30). Where the theory holds, the tracker led at 57 places, and the two checks together agreed with the true first reports, which are known in made-up worlds, at 53. With small to large corrections they rejected none of 30. Of 46 undeserved leads that rested on a hint at the future they caught 45, faint hints and hints in zeros included; the one missed hinted at years beyond those the check looks at. With the lean taken out once and not twice, 31 would have been caught. Repeated with the code of protocol draft 10, which replaces the earlier figures |
| `error_by_january.txt` | Does it matter that each January carries its own measurement error? | Too little to call: 0.868 against 0.865 with one small error for all (difference 0.004, standard error 0.003). The rule follows from how the errors arise |
| `need_mixed_sizes.txt` | Do three groups of need suit farms of every size, and can the choice of pump pass for ground? | 7% judged wrongly, against 6% with an exact standard; a floor now needs a body of weak wells below it |

`draft` is the rule of protocol draft 1, `revised` the alternative tried beside it.

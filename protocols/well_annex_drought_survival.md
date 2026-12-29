# RICD-Well: annex for the drought-survival tests (H8)

Draft 3, December 29, 2026. Not registered. It fixes the rules of H8 before any outcome is read, and it never changes the headline. Where it is more exact than the design's section 5, it governs. It replaces draft 2 after a second technical review, which found an error in the trial code. The error is corrected, the trials were run again, and the figures here are the new ones (section 9).

# 1. The question and the prediction

What separates the sites that survive a drought from the sites that do not? A drought can trigger a collapse without being its primary cause, because the weakness came first.

**Prediction, registered before any outcome (December 27).** Sites that fall in a drought were already the weaker ones at equal margin. Given enough data, knowing each site's weakness also improves the prediction of which sites fall.

**Two tests, each with its own verdict (ruled December 27).** *Weakness first* asks whether the sites that fell were already weaker. *Prediction* asks whether that weakness says ahead of time which sites will fall. Both are reported whatever they show, and they are never folded into one result for H8.

# 2. Droughts and sites

- **Droughts** are those of the design's section 5, read from rainfall alone. For a drought, t is its first dry year and e its last. Those since 1998 are used: twelve across the five climate divisions, eight of them ended by 2013.
- **A drought is ready** once January e + 7 is final, since a collapse dated to January e + 6 is confirmed a year later. Only ready droughts enter a test. For the others, the collapses, recoveries and unresolved sites are counted and described. The droughts that ended in 2022 are ready in 2029.
- **A site enters** for a drought if it is in the protocol's risk set in January t (first dip, recovery and re-entry by the design's section 4.8), stood above its floor in that January, and has at least three of the five Januaries up to it. The tests also need the least record of the design's section 4.1. A site can enter once for each drought.
- **The whole cohort is reported,** including sites whose fit, slope or outcome is unknown. Each test uses the part of it named in advance.

# 3. What is known at the start

**Cutoff for H8 alone.** January t, before any rain of the drought's first year is known. The headline's cutoff, December 31 of the forecast year, would let in what was learned during the drought. Pumping of year t − 1 is reported in the fall of year t, so the last pumping year used is t − 2. The protocol's rules on versions, labels, corrected pumping and filled-in reports (sections 3 and 5) apply to what was known at this cutoff.

| **Reading** | **How** |
|---|---|
| Margin M, feet | Level in January t above the floor |
| Path g, feet a year | The balance, below |
| Resource debt | The tracker's reading: whether the site is past its crossing, and the debt since |
| Earlier answer to dry years | The slope, below |
| Ground | Specific yield |
| Limit | Whether a binding limit was in force (design, H9): yes, no or unknown |
| Anchor | Imported or recharged water, substituted surface water, or support that lets pumping stop, from dated records: present, absent or unknown; begun before the drought or during it; ended or not |
| What weakened the site | Section 5.4 |

**The path (ruled December 27: weakness is read from the balance).** Let E be fitted renewal and Q̄ the mean pumping of the years t − 5 to t − 2, at least three of them known, both in acre-feet a year. With S the specific yield and A the block's area in acres:

> g = (E − Q̄)/(S·A)

The point reading is the mean over the registered draws, with its 90% interval; where E and S are drawn together, every quantity built from them is worked out within each draw before averaging. A site without a valid reading leaves the test that needs it and is counted as unknown. A site is weaker when g is lower. Running up resource debt is the weakness, and a run of wet years can hide it from the level. The level's own trend, the median slope of the Januaries t − 4 to t, is reported beside it.

**The earlier answer to dry years (ruled December 27).** A closed system has stopped correcting itself from feedback. A dry year is feedback, and whether farmers answer it by pumping less is a signal of a system that still listens.

- **Reading:** the least-squares slope of the logarithm of the block's yearly pumping on the division's rainfall shortfall, over years from 1990 to t − 2 with positive pumping and every report present, none filled in. At least eight such years are needed, two of them in the driest third. The rainfall of those years must vary, and both minimums are applied again after any year is left out. Years of zero pumping are counted and reported apart, with a second version that divides pumping by the median of the site's positive years and keeps the zeros; a site with no positive year has no slope.
- **Prediction:** at equal margin and path, sites with the lower slope survive more often.
- **Forced cuts kept apart.** A cut that is forced is no answer to feedback. In the restricted reading, years held by a documented binding limit are left out, as are years whose yearly limit, or remaining yearly pace of a multi-year total, was at or below 110% of use, by H9's rules. Sites within 10 feet of the floor in either January around a dry year are left out as well. Where the limit, or the well's ability to deliver, is unknown, the site is counted as unknown and never as free. The 110% line marks a limit that could have forced a cut and does not prove that it did. Unrestricted and restricted readings stand side by side.
- **What the slope can also carry:** a change of crop, a limit, a failing well or lost reports can each produce it. It is described as a response of pumping to rain, with no claim about intent. Results within sites of unchanged crop are added where dated records allow.

# 4. Outcomes

Collapse is the registered rule: two consecutive Januaries at or below the floor, dated to the first. The first line that applies decides.

1. **Fell in the drought:** a collapse dated to a January from t + 1 to e + 1. A margin regained for a moment inside the drought does not undo it.
2. **Fell later (ruled December 27):** standing at the drought's end, then a collapse dated to a January from e + 2 to e + 6, without having regained the margin of the start from January e + 1 on.
3. **Survived:** no collapse through January e + 6, or the margin of the start regained from January e + 1 on before any collapse.
4. **Unknown:** gaps leave the choice open. A missing January never shows a recovery or a survival, and a single January below the floor never shows a collapse. The share of unknowns is reported by reading and reason, and each result is bounded by giving them every admissible outcome.

**Standing at the drought's end** means that the Januaries observed rule out a collapse dated from t + 1 to e + 1. It covers sites that survived, sites that fell later and sites whose later course is unknown, since leaving those out would again sort sites by what came afterwards. If a collapse in the drought can be neither confirmed nor ruled out, the site is unknown for the tests. Fell later and survived are assigned only where the Januaries between settle the matter. The tests of section 5 compare sites that fell in the drought with sites standing at its end **(ruled December 27)**.

> **Why.** Take 10 sinking sites and 10 steady ones of equal margin, and a drought that topples 5 of each at random. The other 5 sinking sites fall on their own in the next years. If those are taken out, every survivor is steady, and the fallen look weaker in 75 of 100 pairs although weakness played no part. Counted as standing, the figure is 50, which is the truth. In the first trials on invented wells where the hypothesis was false, draft 1's comparison supported it in 4 to 87% of cases, more often the more data there were.

**Two kinds of collapse** are reported apart: a decline sped up (g below zero at the start) and a recovery cut short (g at or above zero). Results are also shown apart for sites with an anchor, without one, and unknown.

# 5. The tests

## 5.1 Weakness first

- **Pairs.** Within one drought and one division, every site that fell in the drought is paired with every site standing at its end whose margin at the start lay within 3 feet of its own.
- **Statistic.** The share of pairs in which the site that fell had the lower g, a tie counting one half, over all pairs of all droughts. The mean with each drought and division weighted equally is reported beside it.
- **Supported** if the lower end of its 95% interval is above 0.5.
- **Why 3 feet.** Sites with a thin margin are often sinking ones, so loose pairs let the margin pass for weakness. On invented wells, false support reached 4% with 5 feet and 2% with 3, or 3% in the smallest group of trials. Results at 2 and 5 feet are shown beside it.

## 5.2 Prediction

**The extra drain.** Let s(y) be the shortfall of rain in year y as a share of the division's normal, negative in a wet year. Let s_E be its mean over the years behind the fit of E, weighted as the fit weights them, and s_Q its mean over the years behind Q̄. The extra drain of drought year y, in feet, is

> x(y) = β·[max(E, 0)·(s(y) − s_E) + Q̄·(s(y) − s_Q)]/(S·A), β ≥ 0

- **What it is.** Lost inflow and added pumping together, as in the design. The shortfalls are measured from those already inside E and Q̄, so that a dry spell before the drought is not counted twice. β is a net response, with no reading of how much was lost and how much pumped.
- **How β is found.** By least squares on g less the observed yearly change in level, over the drought years of all droughts that ended before year t, with each site's readings frozen at its own start. The bracket is averaged over the registered draws before the fit. A drought with no earlier one to learn from, or whose earlier ones give the bracket no variation, is not scored. β is then held fixed when the interval is computed, and the interval is labelled as conditional on it. The trials of section 9 learn β anew in every invented world, so their rates of true and false support include its uncertainty. That leaves the five droughts of the early 2010s for now and nine from 2029.

**The course.** With n = e − t + 1 dry years, the predicted margin is

> M(j) = M + j·g − [x(t) + … + x(t + j − 1)], j = 1, …, n, and M(n + 1) = M(n) + g

The added January only confirms a collapse dated to the last one. The site's predicted low point L is the lowest level that two successive Januaries are both predicted to reach: the smallest, over j = 1 to n, of the larger of M(j) and M(j + 1).

**The rival** is our own: the same margin, drain and rule with g = 0. It also reads E and Q̄ through the drain, so the question is exact: does adding each site's own path to its margin and drain order the sites better? A rival that gives every site the average path of its group was tried beside it, and gave the same verdict in every trial.

- **Statistic.** For each version, the share of pairs in which the site that fell had the lower L, over every pair of a site that fell and a site standing at the end, within one drought and division, at any margin, a tie counting one half. The gain is the share with g less the share without it.
- **Supported** if the lower end of the gain's 95% interval is above zero.
- **Reported beside it:** hits and false alarms of the rule L ≤ 0; and the gain over pairs whose margins both lie within 30 feet of the floor.
- **Label.** The drought's actual rain is used, so this is a conditional hindcast: given such a drought, which sites fall. A second reading, at each January, follows the course only through the rain recorded by then and says nothing about how long the drought will last. Results from dated copies of the pumping data and from corrected figures are shown apart.
- **Why the order and no yes-or-no warning.** Draft 1 scored warnings against a rival that assumed no site was sinking. Knowing only that sites sink on average was then enough to win, and the rule was supported in 10 to 100% of the first trials where the hypothesis was false. The order was never supported in any trial where it was false.

## 5.3 Answer to feedback

Pairs as in 5.1, whose g also lies within 0.5 feet a year. The statistic is the share in which the site that fell had the higher slope. Supported if the lower end of the interval is above 0.5. An upper end at or below 0.5 is reported as contrary to the prediction, with the number of sites it rests on.

## 5.4 Whatever the cause

At equal margin and path, sites are predicted to collapse in the drought at similar rates whatever weakened them.

- **Sources.** Own pumping; drawdown from neighbours, with evidence of flow of its own; an earlier drought not made up, with a documented deficit. Each needs positive evidence dated before the start, by a codebook frozen before outcomes and applied blind to them. Several sources are coded mixed, none undetermined. A level that sinks faster than the reports explain is undetermined: pumping left out of the reports looks the same as water drawn away by a neighbour. Where the evidence cannot be had, the comparison is unevaluable.
- **Comparison.** Rates of collapse in the drought among all sites whose fate in the drought is known, two sources at a time, within the same drought, division, 5-foot band of margin and 0.5-foot band of path, each band including its lower edge. Bands without both sources are left out. The rest are weighted by the number of sites of the two sources together, the same weights for both. The least evidence of section 7 applies to each pair of sources.
- **Similar** if every pair of sources that must be compared has its 95% interval inside ±10 points. **Different** if an interval lies wholly outside. Anything else is inconclusive. **The figure of 10 points is ruled (December 29).** A strict line that ends in *can't tell yet* is preferred to a loose one that could confirm the prediction when it is untrue. The rates are shown side by side whatever the verdict, matched and unmatched.
- **What a difference would mean.** Matching on margin and path holds equal how much was drawn. Other things can still go with the source: a farmer can cut his own pumping in a dry year and cannot cut a neighbour's. A difference is therefore described as going with the source, and no source is called its cause.
- **What it asks of the data.** Even with 200 sites for each source and a rate of one half, the interval is about ±10 points wide before any dependence, so this test will probably be described and not decided.

# 6. Sites that fell later: a study of their own (ruled December 27)

These sites stood when the drought ended and fell within the next five years. Three questions are fixed now.

1. **Did they start weak?** Two comparisons by the pairs of 5.1: with the sites that fell in the drought, and with the sites that survived. The second compares groups sorted by what came after the drought, so it describes them and does not test H8.
2. **Did the drought tip them?** Each site is read by its own course with no extra drain: *predicted to reach the floor by the end of the five years* if M + (e + 6 − t)·g is at or below zero, and otherwise *not predicted to*. The predicted date is reported beside the real one, since a drought can also bring forward a fall that was coming. On invented wells this reading agreed with what would have happened without the drought for 72 to 79% of sites, but only 33 to 67% of those not predicted to fall had truly been tipped, and the share read as tipped ran 10 to 18 points above the true one. It is therefore reported as a share of the group, with that error, and never as a finding about one site. If another drought began before the fall, the site is marked, because the fall may belong to that one.
3. **What bought the time?** Margin, pumping during and after the drought, limits and anchors, set beside those of the sites that fell in the drought and of those that survived.

The study describes. It gives no support to H8 and takes none away.

# 7. Enough data, and what a failure means

**Intervals** come from whole squares by the protocol's section 4.6: 10,000 resamples on each of four grids, with a site's whole history kept together, pairs rebuilt in each, and the envelope of the four used. Where a resample leaves a share undefined it takes 0 for the lower end and 1 for the upper; an undefined gain takes −1 and +1.

**Least evidence.** After its own filters and pairing, each test needs 20 distinct sites that fell and 20 that stood, five drought-and-division groups holding both, and 20 occupied squares in every grid. Two collapses at one site count as one. Below that, results are described and not tested.

**Verdicts**

| **Verdict** | **When** |
|---|---|
| Supported | The least evidence is met and the interval lies above the line |
| Probably incorrect | The least evidence is met, there were enough data, and the interval does not lie above the line |
| Not yet known | Anything else |

**Enough data** means a number of usable sites that fell at which the test finds a true effect at least 9 times in 10 on invented wells, in every kind tried, with the lower end of the 95% range of that share also at or above 90%:

| **Test** | **Usable sites that fell** | **What it then finds** |
|---|---|---|
| Weakness first | 60 | The full version in 100%, the partial one in 97 to 100% |
| Prediction | 250 | The full version in 96 to 100% |
| Answer to dry years | Not yet set | Too few trials reached the numbers it needs |

*Supported* needs only the least evidence. The larger number is asked only before a failure is held against the hypothesis.

**What each failure counts against (ruled December 27)**

- **Weakness first fails:** the hypothesis as a whole is probably incorrect.
- **Only prediction fails:** the full-strength version is probably incorrect, and the partial one stands. *Full strength* means a site's own course carries wholly through the drought. *Partial* means about half of it does, and the rest depends on what could not be seen beforehand.

**How it is reported.** As the probability that the version in question is incorrect, with its margin, and never as a flat verdict.

- **The versions are three models:** the full one, the partial one (half of a site's baseline drift carries through) and the false one. Each has a weight of one third, given the design and the number of usable sites that fell.
- **The probability** of a version is how often it gave the observed verdict on invented wells, divided by the sum of that share over the three. For weakness first the verdict is that test's alone. For prediction it is the pair: weakness supported, prediction not.
- **The margin** is the range over the kinds of invented wells. The error from the limited number of trials is stated beside it. With fewer than 30 worlds in a cell no probability is given.
- **What it is conditional on.** These three models. An effect weaker than the partial one can escape: with a quarter of the drift carried through, weakness first was supported in 73% of worlds at 60 to 79 sites and in 94% at 100 to 129. That figure is shown beside any failure.

| **Observed** | **Usable sites that fell** | **Reported** |
|---|---|---|
| Weakness not supported | 60 to 79 | 97 to 99% probability that the hypothesis, in its full or partial form, is incorrect |
| Weakness supported, prediction not | 250 to 399 | 93 to 100% probability that the full-strength version is incorrect; 91 to 100% that the partial one is right |

**Final table.** Before stage 3 these trials are run again with the registered code: the real places of the sites and the calendar of droughts, the protocol's rules on missing and corrected records, re-entry after recovery, four grids and 10,000 resamples. The table then covers a range of possible counts and is frozen before any collapse is counted. Stage 3 looks up the row. A number outside the rows tried, or between them, gives no verdict of failure.

**The other two tests** (5.3 and 5.4) are secondary. Neither stands in for the two above.

# 8. Limits

- **Few droughts.** Droughts of one period struck several divisions at once and are not independent. Each period and each group is left out in turn, labelled as looking back, and the intervals hold for the droughts observed.
- **Few collapses in droughts.** On invented wells, 1,000 sites gave 8 to 14 usable sites that fell in the eight droughts up to 2013, and the least evidence was met in 0 to 9% of worlds. With 2,000 sites it was met in 41 to 99%, and a full effect was then found in 61 to 94% of all worlds. Prediction needs far more than either.
- **Adding Texas.** If the count of stage 3 shows that weakness first misses its least evidence, sites from Texas are added under the same rules before any test of H8 is run. The count alone decides this, and never a result.
- **The words are "associated with".** Sites did not receive their traits by chance, so no result is called a cause.
- **Every reading of section 3** is reported side by side for the three groups, whether or not it separates them.
- **The count of separate events** in the protocol's section 6 keeps its own definition of a site already on course, read from levels alone.
- **Frozen before stage 3:** the code of the cohort, the codebooks for causes, limits and anchors, the estimators, the pairs, the intervals and the tables of section 9. Nothing is tuned after the go-ahead counts. Later ideas are exploratory.

# 9. Trials on invented wells

The real rainfall of the five divisions from 1990 to 2025, continued with stretches of the record since 1901, was laid over invented wells: 1,000, 2,000 or 4,000 of them, over an area that grows with their number, in three kinds (ordinary; harsh, where a dry year costs about twice as much inflow and more pumping; noisy, with larger yearly swings and error in specific yield). In the false version, a site's pumping and inflow during a drought and the year after are both those of another site of its division. Two versions were tried in the ordinary kind only: a quarter of the drift carried through, and a false one in which thin margins and sinking go together. There were 150 worlds for each size, kind and version, 4,950 in all. The rules are those above, with four grids and 500 resamples; records are complete, a site leaves after its first collapse, and renewal is a simple mean, so these are trials of the tests and not yet of the whole registered procedure.

**Worlds in which weakness first was supported, % of those meeting the least evidence**

| **Usable sites that fell** | **20–29** | **30–44** | **45–59** | **60–79** | **100–129** |
|---|---|---|---|---|---|
| Full (ordinary, harsh, noisy) | 85, 77, 77 | 96, 96, 93 | 100, 98, 99 | 100, 100, 100 | 100, 100, 100 |
| Partial | 49, 49, 35 | 73, 76, 68 | 91, 89, 86 | 98, 100, 97 | 100, 100, 100 |
| A quarter (ordinary) | 21 | 39 | 56 | 73 | 94 |
| False | 0, 1, 0 | 1, 0, 1 | 1, 1, 1 | 1, 1, 0 | 2, 2, 1 |
| False, thin margins sinking (ordinary) | 1 | 0 | 1 | 1 | 1 |

**Worlds in which prediction was supported, %**

| **Usable sites that fell** | **20–29** | **45–59** | **100–129** | **170–249** | **250–399** |
|---|---|---|---|---|---|
| Full (ordinary, harsh, noisy) | 11, 3, 10 | 40, 16, 29 | 91, 55, 81 | 100, 90, 99 | 100, 96, 100 |
| Partial | 1, 0, 1 | 1, 2, 3 | 10, 4, 11 | 23, 21, 22 | 38, 42, 47 |
| False, both kinds | 0 | 0 | 0 | 0 | 0 |

**Answer to dry years** was supported in 18 to 51% of worlds with 20 to 29 usable sites that fell and in 95 to 100% with 170 to 249, and in 1% or fewer where pumping during the drought came from another site.

Scripts: `src/protocol_trials/drought_tests.py`, `drought_tests_model.py`, `drought_tests_checks.py` and `drought_tests_summary.py`; for section 6, `drought_later_falls.py`. Results: `data/simulation/protocol_trials/drought_tests_summary.txt`, `drought_later_falls.txt` and every world in `drought_tests_worlds.csv.gz`. The first trials of draft 1 are in `drought_tests_draft_1.txt`.

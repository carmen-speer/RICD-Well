# RICD-Well: annex for the drought-survival tests (H8)

Draft 2, December 27, 2026. Not registered. It fixes the rules of H8 before any outcome is read, and it never changes the headline. Where it is more exact than the design's section 5, it governs. It replaces draft 1 after one technical review and trials on invented wells (section 9).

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

The point reading is the mean over the registered draws, with its 90% interval. A site is weaker when g is lower. Running up resource debt is the weakness, and a run of wet years can hide it from the level. The level's own trend, the median slope of the Januaries t − 4 to t, is reported beside it.

**The earlier answer to dry years (ruled December 27).** A closed system has stopped correcting itself from feedback. A dry year is feedback, and whether farmers answer it by pumping less is a signal of a system that still listens.

- **Reading:** the least-squares slope of the logarithm of the block's yearly pumping on the division's rainfall shortfall, over years from 1990 to t − 2 with positive pumping and every report present, none filled in. At least eight such years are needed, two of them in the driest third. Years of zero pumping are counted and reported apart, with a second version that divides pumping by the site's median and keeps the zeros.
- **Prediction:** at equal margin and path, sites with the lower slope survive more often.
- **Forced cuts kept apart.** A cut that is forced is no answer to feedback. In the restricted reading, years held by a documented binding limit are left out, as are years whose yearly limit, or remaining yearly pace of a multi-year total, was at or below 110% of use, by H9's rules. Sites within 10 feet of the floor in either January around a dry year are left out as well. Where the limit is unknown, the site is counted as unknown and never as free. Unrestricted and restricted readings stand side by side.
- **What the slope can also carry:** a change of crop, a limit, a failing well or lost reports can each produce it. It is described as a response of pumping to rain, with no claim about intent. Results within sites of unchanged crop are added where dated records allow.

# 4. Outcomes

Collapse is the registered rule: two consecutive Januaries at or below the floor, dated to the first. The first line that applies decides.

1. **Fell in the drought:** a collapse dated to a January from t + 1 to e + 1. A margin regained for a moment inside the drought does not undo it.
2. **Fell later (ruled December 27):** standing at the drought's end, then a collapse dated to a January from e + 2 to e + 6, without having regained the margin of the start from January e + 1 on.
3. **Survived:** no collapse through January e + 6, or the margin of the start regained from January e + 1 on before any collapse.
4. **Unknown:** gaps leave the choice open. A missing January never shows a recovery or a survival, and a single January below the floor never shows a collapse. The share of unknowns is reported by reading and reason, and each result is bounded by giving them every admissible outcome.

**Standing at the drought's end** means survived or fell later. The tests of section 5 compare sites that fell in the drought with sites standing at its end **(ruled December 27)**.

> **Why.** Take 10 sinking sites and 10 steady ones of equal margin, and a drought that topples 5 of each at random. The other 5 sinking sites fall on their own in the next years. If those are taken out, every survivor is steady, and the fallen look weaker in 75 of 100 pairs although weakness played no part. Counted as standing, the figure is 50, which is the truth. On invented wells where the hypothesis was false, draft 1's comparison supported it in 4 to 87% of trials, more often the more data there were.

**Two kinds of collapse** are reported apart: a decline sped up (g below zero at the start) and a recovery cut short (g at or above zero). Results are also shown apart for sites with an anchor, without one, and unknown.

# 5. The tests

## 5.1 Weakness first

- **Pairs.** Within one drought and one division, every site that fell in the drought is paired with every site standing at its end whose margin at the start lay within 3 feet of its own.
- **Statistic.** The share of pairs in which the site that fell had the lower g, a tie counting one half, over all pairs of all droughts. The mean with each drought and division weighted equally is reported beside it.
- **Supported** if the lower end of its 95% interval is above 0.5.
- **Why 3 feet.** Sites with a thin margin are often sinking ones, so loose pairs let the margin pass for weakness. With 5 feet, false support reached 9% on invented wells; with 3 feet it stayed at or below 4%. Results at 2 and 5 feet are shown beside it.

## 5.2 Prediction

**The extra drain.** Let s(y) be the shortfall of rain in year y as a share of the division's normal, negative in a wet year. Let s_E be its mean over the years behind the fit of E, weighted as the fit weights them, and s_Q its mean over the years behind Q̄. The extra drain of drought year y, in feet, is

> x(y) = β·[max(E, 0)·(s(y) − s_E) + Q̄·(s(y) − s_Q)]/(S·A), β ≥ 0

- **What it is.** Lost inflow and added pumping together, as in the design. The shortfalls are measured from those already inside E and Q̄, so that a dry spell before the drought is not counted twice. β is a net response, with no reading of how much was lost and how much pumped.
- **How β is found.** By least squares on g less the observed yearly change in level, over the drought years of all droughts that ended before year t, with each site's readings frozen at its own start. A drought with no earlier one to learn from is not scored. That leaves the five droughts of the early 2010s for now and nine from 2029.

**The course.** With n = e − t + 1 dry years, the predicted margin is

> M(j) = M + j·g − [x(t) + … + x(t + j − 1)], j = 1, …, n, and M(n + 1) = M(n) + g

The added January only confirms a collapse dated to the last one. The site's predicted low point L is the lowest level that two successive Januaries are both predicted to reach: the smallest, over j = 1 to n, of the larger of M(j) and M(j + 1).

**The rival** is our own: the same margin, drain and rule with g = 0. It knows everything the first knows except each site's weakness.

- **Statistic.** For each version, the share of pairs in which the site that fell had the lower L, over every pair of a site that fell and a site standing at the end, within one drought and division, at any margin. The gain is the share with g less the share without it.
- **Supported** if the lower end of the gain's 95% interval is above zero.
- **Reported beside it:** hits and false alarms of the rule L ≤ 0; and the gain over pairs whose margins both lie within 30 feet of the floor.
- **Label.** The drought's actual rain is used, so this is a conditional hindcast: given such a drought, which sites fall. A second reading, at each January, uses only the rain recorded by then.
- **Why the order and no yes-or-no warning.** Draft 1 scored warnings against a rival that assumed no site was sinking. Knowing only that sites sink on average was then enough to win, and the rule was supported in 10 to 100% of trials where the hypothesis was false. Rules with a cut-off learned from earlier droughts were falsely supported in up to 62%. The order was never supported where the hypothesis was false.

## 5.3 Answer to feedback

Pairs as in 5.1, whose g also lies within 0.5 feet a year. The statistic is the share in which the site that fell had the higher slope. Supported if the lower end of the interval is above 0.5; counted against if the upper end is at or below 0.5.

## 5.4 Whatever the cause

At equal margin and path, sites are predicted to collapse in the drought at similar rates whatever weakened them.

- **Sources.** Own pumping; drawdown from neighbours, with evidence of flow of its own; an earlier drought not made up, with a documented deficit. Each needs positive evidence dated before the start, by a codebook frozen before outcomes and applied blind to them. Several sources are coded mixed, none undetermined. Where the evidence cannot be had, the comparison is unevaluable.
- **Comparison.** Rates of collapse in the drought, two sources at a time, within the same drought, division, 5-foot band of margin and 0.5-foot band of path, with both weighted alike.
- **Similar** if every pair of sources that must be compared has its 95% interval inside ±10 points. **Different** if an interval lies wholly outside. Anything else is inconclusive. **The figure of 10 points is open and awaits a ruling.**
- **What it asks of the data.** Even with 200 sites for each source and a rate of one half, the interval is about ±10 points wide before any dependence, so this test will probably be described and not decided.

# 6. Sites that fell later: a study of their own (ruled December 27)

These sites stood when the drought ended and fell within the next five years. Three questions are fixed now.

1. **Did they start weak?** Two comparisons by the pairs of 5.1: with the sites that fell in the drought, and with the sites that survived. The second compares groups sorted by what came after the drought, so it describes them and does not test H8.
2. **Did the drought tip them?** Each is read as *on course anyway* if M + (e + 6 − t)·g is at or below zero, and otherwise as *tipped*. On invented wells this was right for 72 to 79% of sites, but only 33 to 67% of those read as tipped truly were. It is therefore reported as a share of the group, with that error, and never as a finding about one site. If another drought began before the fall, the site is marked, because the fall may belong to that one.
3. **What bought the time?** Margin, pumping during and after the drought, limits and anchors, set beside those of the sites that fell in the drought and of those that survived.

The study describes. It gives no support to H8 and takes none away.

# 7. Enough data, and what a failure means

**Intervals** come from whole squares by the protocol's section 4.6: 10,000 resamples on each of four grids, with a site's whole history kept together, pairs rebuilt in each, and the envelope of the four used. Where a resample leaves a share undefined it takes 0 for the lower end and 1 for the upper; an undefined gain takes −1 and +1.

**Least evidence.** Each test needs 20 distinct sites that fell and 20 that stood among those it uses, five drought-and-division groups holding both, and 20 occupied squares in every grid. Below that, results are described and not tested.

**Verdicts**

| **Verdict** | **When** |
|---|---|
| Supported | The least evidence is met and the interval lies above the line |
| Probably incorrect | There were enough data, and the interval does not lie above the line |
| Not yet known | Anything else |

**Enough data** means enough for the test to find a true effect 9 times in 10 on invented wells, in every kind tried (section 9):

| **Test** | **Sites fallen in droughts that the test can use** | **What it then finds** |
|---|---|---|
| Weakness first | 60 | The full version in every trial or nearly, the partial one in 93 to 98% |
| Prediction | 170 | The full version in 92 to 99% |
| Answer to feedback | 250 | In 98 to 100% |

*Supported* can be reached with fewer. The larger number is asked only before a failure is held against the hypothesis.

**What each failure counts against (ruled December 27)**

- **Weakness first fails:** the hypothesis as a whole is probably incorrect.
- **Only prediction fails:** the full-strength version is probably incorrect, and the partial one stands. *Full strength* means a site's own course carries wholly through the drought. *Partial* means about half of it does, and the rest depends on what could not be seen beforehand.

**How it is reported.** As the probability that the version in question is incorrect, with its margin, and never as a flat verdict. The full, partial and false versions are given equal starting odds, one third each, stated with the result. The probability follows from how often each version gave the observed pair of verdicts on invented wells with as many collapses. Its margin is the range over the kinds of invented wells.

| **Observed** | **Collapses** | **Reported** |
|---|---|---|
| Weakness not supported | 60 to 79 | 94 to 98% probability that the hypothesis as a whole is incorrect |
| Weakness supported, prediction not | 170 to 249 | 90 to 99% probability that the full-strength version is incorrect; 87 to 96% that the partial one is right |

These are the figures on invented wells. The final table is recomputed before stage 3 with the real number of sites, squares and droughts and the protocol's four grids, and then frozen.

**The other two tests** (5.3 and 5.4) are secondary. Neither stands in for the two above.

# 8. Limits

- **Few droughts.** Droughts of one period struck several divisions at once and are not independent. Each period and each group is left out in turn, labelled as looking back, and the intervals hold for the droughts observed.
- **Few collapses in droughts.** On invented wells, 1,000 sites gave 10 to 19 collapses in the eight droughts up to 2013 and 15 to 27 with those up to 2022. That is around the least evidence for the first test and far from enough for the second. If Kansas falls short, sites from Texas are added under the same rules or the verdict stays *not yet known*. Which it is does not depend on what the tests show.
- **The words are "associated with".** Sites did not receive their traits by chance, so no result is called a cause.
- **Every reading of section 3** is reported side by side for the three groups, whether or not it separates them.
- **The count of separate events** in the protocol's section 6 keeps its own definition of a site already on course, read from levels alone.
- **Frozen before stage 3:** the code of the cohort, the codebooks for causes, limits and anchors, the estimators, the pairs, the intervals and the tables of section 9. Nothing is tuned after the go-ahead counts. Later ideas are exploratory.

# 9. Trials on invented wells

The real rainfall of the five divisions from 1990 to 2025, continued with stretches of the record since 1901, was laid over invented wells: 1,000, 2,000 or 4,000 of them, in three kinds (ordinary; harsh, where a dry year costs about twice as much inflow and more pumping; noisy, with larger yearly swings and error in specific yield), under each of the three versions of the hypothesis. In the false version, a site's whole water balance during a drought is that of another site of its division. 200 trials of each. Intervals there use one grid and 600 resamples.

**Share of trials in which weakness first was supported, %**

| **Collapses in droughts** | **10–19** | **20–29** | **30–44** | **45–59** | **60–79** | **80–99** |
|---|---|---|---|---|---|---|
| Full, by kind (ordinary, harsh, noisy) | 52, 52, 47 | 86, 71, 80 | 96, 91, 94 | 98, 97, 99 | 100, 100, 100 | 100, 100, 100 |
| Partial | 32, 27, 19 | 53, 42, 44 | 75, 75, 70 | 92, 90, 84 | 98, 97, 93 | 100, 99, 97 |
| False | 1, 2, 1 | 1, 1, 1 | 1, 2, 1 | 2, 1, 3 | 2, 2, 1 | 1, 1, 2 |

**Share of trials in which prediction was supported, %**

| **Collapses that can be scored** | **20–29** | **45–59** | **80–99** | **130–169** | **170–249** | **250–399** |
|---|---|---|---|---|---|---|
| Full, by kind | 22, 6, 17 | 43, 24, 42 | 80, 39, 75 | 97, 82, 95 | 99, 92, 99 | 100, 98, 100 |
| Partial | 1, 1, 2 | 3, 4, 5 | 4, 3, 10 | 16, 14, 19 | 20, 28, 29 | 32, 45, 47 |
| False | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |

**Answer to feedback** was supported in 86 to 100% of trials with 170 to 249 collapses, and in 3% or fewer at any size where pumping during the drought came from another site.

Scripts: `src/protocol_trials/drought_tests.py` and `drought_tests_model.py`; results in `data/simulation/protocol_trials/drought_tests_summary.txt`. The rules of draft 1 are compared in `drought_tests_draft_1.txt`.

# RICD-Well: registration protocol

Draft 11, January 1, 2027. Replaces draft 10. It holds the repairs of the sixth technical review (sections 2, 3, 4.4, 4.5 and 5). New besides: everything that can change a verdict is under the seal (section 2); the value of each material is drawn once for all sites that hold it, with the distribution it is drawn from, and a run beside the result with other values that the table allows (4.4); and the reports beside the verdict are written, each with its definition, with a climate run and a satellite check of reported pumping among them (section 8). Not yet registered. It fixes every rule of the test before any real outcome is read. It adopts the design (draft 27), the simulation specification (0.6) and the general C-CT computation specification (0.3) as they stand; where this protocol is more exact or later, it governs. In particular, section 4.5 replaces the sentence in the design's section 4.6 that has corrections disturbed by twice their size. No water level, pumping amount, legal quantity or yield was read in writing it.

Each rule below carries one of two marks:

- **Ruled:** settled as a choice about the theory, the building of the test or what a result can mean, in the design or on December 27.
- **Technical:** proposed here, for settlement between the two technical reviewers.

# 1. The question

Using only what the rules of section 5 allow at each forecast year, does the point-of-no-return reading foresee the collapse of a stretch of the Kansas High Plains aquifer within five years, scoring above every registered comparator, a tie counting as failure? (Ruled.)

# 2. Order of events

The order is part of the registration. A stage opens only when the one before it is recorded in the repository.

1. **Registration.** This protocol and the code that carries it out are committed, with a fingerprint (SHA-256) of each file. From here no rule changes. The registration includes a manifest that fixes every prior, the likelihood, the measurement error given to each accuracy code, the distribution of S over materials and descriptions, the number of draws (500 for each forecast, as in the simulation), the treatment of a failed fit, software versions and the random streams. Each procedure has its own stream, derived from the master seed and from the identifiers of site and year, so that no result depends on processing order. The headline and every rerun draw the same numbers for the same site and year; only the disturbance itself has a stream for each rerun. What differs between them is then what was disturbed, and a rerun in which nothing is disturbed gives the headline's warnings one for one. Every difference from the simulation is listed (section 13). The inputs and draws are archived with a fingerprint.
2. **Calibration.** Scripts read real measurements and report pooled figures only: the floor and the contest between shared and individual floors, the block radius, the distance over which wells move together, the reach of a neighbouring log, the size of pumping corrections, the error of the bedrock surface. Each figure follows from a rule in section 4. Levels are read only up to January 1998, which is before the first outcome.
3. **Go-ahead counts.** A script counts sites, collapses, separate events and the share of changing sites, and reports those totals alone. This is the first reading of any outcome. It is made without either predictor's flags.
4. **Scoring.** Run once, by script, if the counts meet the requirement.

**The seal between stages 3 and 4 (technical).** Whether a forecast counts depends on whether a warning can be computed, so stage 3 computes the warnings, uses only the fact that there is one, and drops them. It hands on the totals and a seal: one fingerprint of all inputs, settings and code, and one of the list of forecasts that count. Stage 4 stops if its inputs, settings or code give another fingerprint. It makes the counts again from the inputs and stops if they differ from those of stage 3 in any figure, whether they say enough or too few.

- **What the fingerprint covers:** all inputs, the errors of the rock among them; every constant, as it stands in memory, of every script that the scoring script or the ground script leads to; the text of those scripts; the table of required counts; and the versions of Python and the numerical libraries. The same content gives the same mark whatever order or machine it was written in. A script changed after it was loaded stops the run.
- **The registered recipe.** At registration, the mark of code and settings is written to `data/registration/recipe.json`. Stage 4 refuses to score as registered without that file, or under any other recipe, and refuses any number of draws, resamples or reruns other than the registered one.
- **One door.** Stage 3, stage 4 and every rerun first check the tables in full, accept only sites on the one list, and require that the ground, with the rock unmoved, gives exactly the yields, floors and dates that the headline reads. What the ground was made from is copied, so that nothing can change it behind the seal.
- **What a seal cannot do.** It shows that two stages used the same things. It does not prove that a row was computed and not typed in; the public log of the run serves for that.

**Why counts come after registration.** Counting collapses reads outcomes, if only as a total. A rule changed after the count could be suspected of having been changed because of it.

**What can still stop or return the work, by rules fixed now:** the floor of either group up to 180 acres is not supported, or neither floor method does better there than a plain guess (design, ruling 2); the size of corrections cannot be estimated (4.5); the counts fall short (section 7). Each returns to a named choice, and none permits an adjustment of the scoring.

# 3. Sites, years and data

**Sites (technical).** A site is a January network well inside the published boundary of the High Plains aquifer, with a bedrock elevation, at least nine consecutive Januaries and pumping for the eight years between them, counted from data year 1990. A site may enter in any later year in which it first meets this.

**One list of sites (technical).** Before any forecast or outcome is computed, one list is made of the sites that stay: need and floor known, group kept. Forecasts, rivals, the risk set, outcomes, events, squares and every secondary test take their sites from it, and all counts are counts of it. A site left out links no events. Example: two collapses joined only through a site that is left out are two events. With each site goes the calendar year in which its need and its floor were known, whichever is later. A forecast, or membership of a secondary test, starts at the end of that year. Levels from before that year serve to show that the site stood above its floor and had recovered; no forecast is scored for them.

**Forecast years (technical).** The first is 1998 (ruled). The last is the year t for which January t + 6 is final and not provisional, since the sixth January confirms a collapse that begins at the fifth. With January 2026 as the last final reading, that is 2020, which makes 23 forecast years. Later years are not scored even where a collapse is already confirmed: counting early collapses from unfinished windows while leaving out the quiet ones would inflate the number of collapses.

**Pumping in a block (technical).** Reported use is assigned to the block by the location of each point of diversion that applied to the right in that year. A right with several points and one reported amount is divided equally among them, and the share of block pumping that rests on this division is reported.

**Missing pumping reports.** A right in force without a report for a year is missing, never zero. A reported zero is zero.

**Filling in a missing report (ruled December 27).** The missing right is given its own mean over the five years before, from at least three of them, if the rights that did report hold at least 80% of the block's usual pumping. The year is labelled as filled in, and so is every reading that depends on it. It enters the fit of renewal, the resource debt and the projection. The share of missing reports is counted before scoring, and if it exceeds 2% of right-years the headline is reported as resting on incomplete records.

**Why the fit as well (ruled December 27).** An earlier draft kept filled-in years out of the fit. One missing report then cost it the whole year. Where dry years lose more reports, inflow was read about 6% too high, and collapses were missed. On invented aquifers with gaps, the tracker's lead over the straight line was 0.014 under that rule and 0.025 under this one, against 0.032 with complete records.

**Usual pumping (technical)** is the sum of each right's mean over the five calendar years before, from at least three of them, using only reports available at the cutoff. If a mean cannot be had or the sum is not positive, nothing is filled in. A filled-in report for the last year before a forecast is allowed by the same rule.

**Why.** Once a year inside a resource debt episode is missing, the debt is unknown from then on, and every later forecast at that site is lost. On invented aquifers with 12 rights to a block, one missing report in 200 left 43% of forecasts if every report had to be present.

Trials on invented aquifers, with no filling in, with a line of 95% and with the ruled line of 80%:

| Reports missing | Januaries missing | Kept, none filled in | Kept, 95% line | Kept, 80% line | Tracker, 80% line | Straight line, same forecasts |
|---|---|---|---|---|---|---|
| 0.5% | 0% | 43% | 58% | 94% | 0.83 | 0.79 |
| 2% | 2% | 11% | 19% | 74% | 0.83 | 0.81 |
| 5% | 3% | 6% | 5% | 31% | 0.75 | 0.78 |

**How this rule can still change.** Before any outcome is read, a script hides real reports at random, in clusters and in dry years, fills them in and compares. It shows the error that 95% of filled-in block totals stay within, as a share of usual pumping, for each of the three patterns. The largest decides, since the pattern of the real gaps is unknown. The limit for it is 38%, from trials on invented aquifers (`data/simulation/final_rules_v0_8_limit.json`). The same trials with sites grouped by need gave 40% (`data/simulation/final_rules_v0_9_limit.json`), and the lower figure stands, as fixed beforehand. Up to that error, filling in raised the false-alarm rate by less than 1 in 100 and cost less than 2 more hits in 100 as the error grew, with 95% confidence, in all twenty kinds of trial. If the real figure exceeds the limit or cannot be computed, no year is filled in.

Once outcomes have been read the rule stays, whatever the false alarms. Two things are reported beside the result: the whole test without filled-in years, and the false alarms at sites with and without them. A better rule suggested by those figures is tested on ground not yet read.

**A missing January (technical).** A deficit is pumping less renewal and needs no level, but the capacity at a crossing does. A single January missing between two known ones is filled in by a straight line between them, for the ledger alone, if both were known at the cutoff. The same value is used for the capacity and for the unexplained change, so the identity holds exactly. Both years beside it stay out of the fit of renewal. The value never enters eligibility, the risk set, recovery, R5, a trend rival or an outcome, and a missing last January is never filled in. The estimate can move a reading: with a true level of 7 units above the floor, estimated as 10, and a resource debt of 9, the distance reads +1 in place of −2. The test without such years is reported beside the result.

**After a gap (technical).** First entry, the fit of renewal, the resource debt and the risk set are judged separately. A later complete record or a physical recovery does not repair an unknown resource debt.

**Versions.** One dated download of each source is fixed by its fingerprint at stage 2 and used throughout. Dated copies of the pumping data are used for the years they cover (ruled).

**The measurement error of each January (technical).** Each level enters the fit of renewal with the error of its own accuracy code. Two neighbouring yearly changes share a January, and with it that January's error, with opposite signs; the fit takes this into account. The table from code to error comes from the Geological Survey's own list and is part of the manifest. A level without a code takes the largest error in the table, since nothing vouches for it, and the number of such levels is shown; how large its error truly is remains unknown. A code that the table does not hold stops the run. The errors serve the fit alone: a collapse is read from the levels as measured (ruled), and a wide error does not soften it. On made-up places with one January in four measured badly, the tracker scored 0.868, against 0.865 with one small error for all: a difference of 0.004 with a standard error of 0.003, too small to call (`data/simulation/protocol_trials/error_by_january.txt`). The rule rests on how the errors arise, and no gain is claimed for it.

**Bad tables stop the run (technical).** A report below zero, a report of a right not in force, a date that is no calendar year, a place without coordinates, points whose shares do not add up to one, a level without an error above zero, or a site listed twice is refused in words. No sites or no forecast years give “not enough evidence”, with the reason.

**Permission.** Bulk use of the water-level database waits on the Geological Survey's answer about its copyright notice. No bulk file is read before then.

# 4. Rules that turn the calibration into figures

## 4.1 The floor (ruled)

Design, ruling 2, with its three reasons for return and its switching rule. Each group of need has its own standard and its own floor (ruled December 29, `well_annex_groups_by_need.md`), and "the floor" below means that of the site's group. If the floor of the group above 180 acres is not supported, its sites are left out of the headline and counted, and are scored beside it on a calculated floor that decides nothing (ruled December 29, section 3a of that annex). The code fixes the details: the quarter with the greatest thickness begins at an observed thickness, whole ties kept together, for the floor and for its proof alike, the floor is an observed thickness and never interpolated, and townships are dealt into ten rounds by a seeded order of their names. In each round the band of 15 feet is drawn around the floor learned from the other nine tenths. Both methods do badly, and the choice returns for ruling, if neither makes fewer errors in the band than calling every well there able or every well unable, whichever errs less. (Technical.)

Small pumps lower the reported yield of wells whose ground is good. They add errors to both methods, though not necessarily equally.

**What a floor must rest on (technical, December 30).**

- **Spread of the evidence.** At least 30 townships in all, and at least 20 wells in 10 townships within 15 feet of the floor. Two hundred wells from one township gave an interval of no width, and passed under an earlier draft.
- **The fall must be shown by other townships (changed in draft 9).** A floor chosen on some wells picks out whatever happened to be weak among them, and the same wells then confirm it. So townships are dealt into ten rounds. The wells of each round are sorted by a floor, and by a quarter of greatest thickness, learned from the other nine. Among all wells sorted below, at least 20 in at least 10 townships, the highest plausible share able must lie under half of the lowest plausible share able over the thickest quarter. Both ends come from the interval of section 4.6 for unequal units, with townships as units. The interval takes the sorting as given; the ten rounds share most of their townships, so it is approximate. Example with made-up figures: at most 25% able below and at least 60% over thick aquifer passes, since 25 is under 30.
- **What that changed.** Under draft 8, four thin townships that all happened to have small pumps were enough for a floor where the ground limits nobody: 7% of made-up sets of 30 townships passed. Now none does, in any of the 20 worlds tried in which the ground sets no limit and the size of pumps has nothing to do with thickness, four with a few very large townships included. Where the ground does limit wells, 3,000 wells from 300 townships still give a supported floor in 95 to 100% of sets, 1,000 from 200 in 65 to 98%, and 1,000 from only 60 in 0 to 35% (`data/simulation/protocol_trials/floor_selection.txt`).
- **What stays assumed.** Every result that rests on the measured floor carries this condition. The gates show a threshold in these wells. They cannot show by themselves that the aquifer sets it and not the choice of pump. Where farmers over thicker aquifer simply bought much larger pumps, 22% of made-up sets still passed. The share of large casings by thickness, and the number of wells with none recorded, are therefore shown beside every floor, and the floor is always described as the thickness below which these wells stop reaching the standard, on the assumption of design ruling 2 that small pumps are about as common everywhere. Casing cannot settle the matter alone, because drillers fit the casing to the water they expect. The runs 10 feet lower and higher show how much hangs on it.
- **Logs.** The bottom run of rock is unbroken only where its layers meet within a foot. A gap just above it, or another layer lying over it, leaves the top of the rock unknown, and the well is left out and counted. A layer listed twice counts once.
- **Reports.** Two reports under one well number that disagree, in the date of completion as in the rest, are left out. So is a report without a place, or without a real township: whole numbers, with directions that exist. Every kind is counted.
- **The field STATUS** is read, for the time being, as the kind of work reported, so reports of plugging are not completions. The Survey is asked what the field and its code 3 mean, and the answer decides if it comes before registration. Both readings are run, and the support of each group under each is shown. If the reading decides whether a group has a floor, the choice returns for ruling.
- **Rock named together with loose material.** A run without such wells is shown beside the result.
- **The boundary** is the union of its pieces, less their holes.
- **Layers.** Grades that add up to more than 102% of a layer count as unknown. No floor lies deeper than its log. A height whose layers are unknown leaves the site without a floor only if the line is found crossed at the next known height: what the ground can give never falls with height, so a known height still below the line rules out every crossing under it. This holds on one and the same curve. Where the layers at that height were partly filled in from the known ones, it holds as far as that filling in does.
- **Exact figures decide.** Gates, forecasts and outcomes use the unrounded floor, which stays inside the scripts. Whole feet are shown.

**The contest is held once for each group of need (settled between the reviewers).** Section 3a of the annex decides first which groups have a floor. The same townships then fall into the same rounds for every group, errors are never pooled, and a group switches only by winning its own contest. A contest without the full list of wells that the shared floors rest on is refused. In every round the shared floor is learned from all of them, and the individual floors from those that also have layers; both then judge the same wells with layers. Learned from the wells with layers alone, the shared floor in the contest would be another one than the floor in use. A group without a supported shared floor holds no contest and gets no floor of either kind. A contest with fewer than 20 wells or 10 townships in the band, with a round whose learning does not settle, or with more than 2.5% of resamples without a value cannot be evaluated, and the shared floor stands.

**One list of floors.** Each site's floor, group and first possible forecast year come from one list, joined by the site's number, which the tracker, both rivals, the risk set, the outcome and the count of events all read. A site without a known need or a supported floor is unscored in all of them.

## 4.2 Block radius (technical)

- **Candidates:** 1, 1.5, 2, 3 and 4 miles.
- **Measure:** how well a block's own pumping explains its own yearly change in level. For each candidate, each well and each year up to January 1998, the predicted change is the pumping term of the design's balance, −Q/(S·A), with S from the site's rock layers. Well means and the means of each climate division in each year are removed jointly from both the predicted and the observed changes. The same well-years are used for every candidate. The error is the mean squared difference.
- **Choice:** the smallest radius whose error exceeds the lowest by no more than one standard error of their paired difference, from resampling squares 16 miles a side. The smallest is preferred because it overlaps least with its neighbours.
- **If no candidate does better than predicting no difference,** two miles is kept, and this is reported.
- **Order.** The radius is chosen with filled-in reports, and the check of section 3 is then run at that radius. If filling in is refused, the radius is chosen again from complete years alone.
- **Why the coefficient is held at −1/S.** A fitted coefficient was tried beside it on made-up wells. With pumping that rises in dry years, the fitted version chose too large a block in 47 of 50 trials with a true radius of 1.5 miles and the ground's yield estimated 40% low or correctly, because a wider circle picks up regional weather. The fixed version chose the true radius in all 50. Its weak case is a site estimate 60% too high with a true radius of 3 miles (13 of 25 right). The fitted version is reported beside it.

## 4.3 The distance over which wells move together (technical)

- **Data:** yearly January changes at all wells with usable records, from January 1990 to January 1998. A pair needs five common years.
- **Bands, in miles:** 0–2, 2–4, 4–6, 6–10, 10–15, 15–20, 20–30, 30–50, each including its lower edge.
- **Measure:** the pooled correlation of yearly changes in each band, before and after subtracting the mean of all wells of the same year. The first shows movement shared at every distance, the second shows local movement. The variogram is reported beside them. The subtraction makes independent wells look very slightly opposed, by −1/(N − 1), which is negligible for hundreds of wells.
- **Interval:** pairs are assigned to squares 25 miles a side by their midpoints, and whole squares are resampled. It is approximate, since pairs can share a well.
- **The range:** the lower edge of the first band whose own upper 95% bound, and that of every later band, is below 0.10, on the correlations after the yearly mean is removed. An empty band does not qualify.
- **If no such band exists,** the range is recorded as not established, and 50 miles is used for the computation.
- **Tested on made-up wells.** Where correlation truly falls below 0.10 at 7 miles, this rule gave 6 to 10. An interval that merely includes zero, the rule of draft 1, gave 10 to 20, and 50 where the truth was 20.

## 4.4 How far a neighbouring log may be (technical)

- **Rule:** the distance is chosen by trying the actual procedure. Each log is predicted from the mean of the nearest five logs, in the design's order of sources, in ten rounds that leave out whole townships. For each candidate distance, every log nearer than that is hidden first, so the error is that of a site whose nearest log is at least that far away. Its mean square is divided by that of the mean of the training logs, on the same logs, and the ratios are smoothed so that they never fall as the distance grows. The distance is the greatest at which the smoothed ratio is below one. A site uses its nearest five logs if the nearest lies within it. Logs that cannot give a yield are passed over, and the search goes outward until five usable ones are found (technical, draft 11; an earlier limit of 40 logs is gone). If no ratio is below one, the regional mean is used everywhere.
- **Hidden logs stay hidden (December 30).** A test counts only if five logs remain in view. A distance counts with at least 200 such tests from 20 townships, and the first that falls short ends the list. If logs do not differ at all, or too few can be tested, the reach is reported as not evaluable, which is not the same as a finding that neighbours do not help.
- **The site's own log.** Places are approximate, so a log within half a mile counts as the site's own, even if the distance chosen is 0.
- **Equal weights in the smoothing.** Each candidate distance counts alike. This is a choice of what is smoothed, made beforehand, and no statement that all are known equally well. The distance that weighting by the size of the errors would give is shown beside it and decides nothing.
- **Five logs or none.** The procedure was tried with five logs. A site, or a round of the trial, with fewer in view takes the regional mean.
- **True distances.** The median distance of the first and the fifth log actually used is reported for every candidate, with its number of tests and townships.
- **Candidates:** 0, half-mile steps up to 6 miles, then one mile up to 20.
- **Why this rule (December 29).** Draft 4 took the greatest distance up to which every candidate, starting from the nearest, did better than the mean. On made-up ground it was unstable: where logs helped to about 9 miles it gave 0 in some trials and 20 in others, because a few near tests could stop it at once, and near logs could carry far ones. The new rule gave 5 to 13 miles there, and its error was no larger than draft 4's at any distance tried (`data/simulation/protocol_trials/log_distance.txt`).
- **Shown beside it:** 2γ(d) against σ², which is exact for one neighbour and not for an average of five.
- **Stated error:** the error of the same procedure at the chosen distance. It is an average over logs whose nearer neighbours were hidden, so a single site may do better or worse than it. The error with no log hidden is shown beside it. The uncertainty of the material values is drawn once for each material in each posterior draw and carried through the average, so that it is not counted twice (next point).
- **One value for each material (technical, draft 11).** Nobody has measured what a material yields across Kansas. The table gives an average with the lowest and highest sample. In each of the 500 draws every line of the table takes one value, and every site that holds the material, every year and every rerun reads the same one. Materials that stand on the same line of the table (sand, and fine to coarse sand) take the same value. The value is drawn from a beta distribution over the range from lowest to highest, with the table's value as its mean and exponents that add up to 6; every line of the table allows this. Example: fine sand averages 21% with samples from 10 to 28%, and its draws have a standard deviation of 3.3 points. To this comes the site's own error of reading its ground from logs, drawn for each site by itself.
- **What this does and does not do.** It widens each site's yield to what is truly known: on made-up places whose materials differ from the table, the true yield lies inside the 90% interval 90% of the time, against 43% if the table is taken as certain. It changes few warnings, and so does sharing the draw among sites (fewer than 1 in 1,000 each), because each site's warning rests on its own 500 draws. The interval of the lead does not show an error that all sites have in common.
- **Beside the result, therefore,** 100 reruns give the tracker another table each time, drawn from the same ranges and the same at every site. Outcomes and rivals stay as they are, since they read no yields. The share of tables with which the tracker leads is reported and decides nothing (`data/simulation/protocol_trials/material_values.txt`).
- **No log within the distance:** the regional mean is used, with the regional spread as its error, and the number of such sites is reported. It supplies a specific yield and no layers.
- **Sites without a usable log (ruled December 27).** If individual floors lead, a site needs layers of its own or from a log within the distance above. Where neighbours' logs are used, the floor is worked out for each and averaged. A site with neither is left out, and the number is reported. Giving it the shared floor would use the method that had just proved less accurate, and mix two meanings of collapse. A second run with the shared floor at those sites is reported beside the result.
- **Fixed layers.** S is averaged over the soaked interval at the site's first eligible January and keeps that value for the whole history, since the balance assumes one S.
- **Caliche and cemented ground.** Johnson's summary table has no value for them. Values assigned in the California studies he quotes are 5 and 10% for caliche, and 5 to 18% for cemented sand and gravel. Their averages, 7.5% and 10.5%, are used with those ranges, and filling in from the known layers is a sensitivity run. They are values assigned elsewhere, not measured in Kansas.

## 4.5 Pumping corrections: their size and the two checks

**Why there are checks.** The state sometimes corrects a pumping report years later. For years without a dated copy, the forecasts read the corrected figure, which nobody had at the time. Only the tracker reads pumping, so any hint the correction holds would help the tracker alone. A lead that rests on such a hint has not been earned.

**Both checks are required (ruled December 30).** The first asks whether the tracker still leads when it is given reports as rough as those people had. The second asks whether corrected reports lean toward the future. The first alone missed nearly all false wins that were built on such hints.

**The size of corrections**

- **Measure (technical).** Each right-year is taken once: the figure in the earliest dated copy that covers it, against the figure in use today, which is the one the forecasts read. The copy's own record of the right's status counts. Recorded, pooled: how often a figure changed, the ratio r of late to early with its direction, and the moves between an amount, a zero and a missing report.
- **Fresh reports alone show it.** A copy made in 2018 holds 2005 as already corrected. The measure therefore uses the youngest age at first sight that at least 200 right-years have: one year, where a copy was made in the year after. If the youngest such age is higher, part of the correction has been missed, and the result says so.
- **Covered is not the same as reported.** A copy that says a report was missing covers it. A copy that lacks the year, the right or the district does not, and lends nothing.
- **Fallback (ruled):** the frozen annual reports. If neither is possible, no headline rests on corrected years.
- **What no copy can show.** The copies cover recent years only, and corrections before them are assumed to be alike. A hint that entered before the first copy was made cannot be seen.

**The first check: corrections undone once (ruled December 30)**

- **What is done.** In each of 500 reruns, every right-year known only in its corrected form is put back once, by a correction borrowed from the fresh reports, before blocks, filling in, fits, eligibility and scores are worked out again. A changed amount is divided by r. Example: a figure corrected from 100 to 110 has r = 1.10, and 110 becomes 100. The share of figures that never change is kept.
- **Why once.** Once gives back a figure like the one people had. Twice gives a figure nobody had, and it rejected results that were true.
- **Beside it:** the same with corrections doubled (110 becomes 90.9, and a change of state found in 10% of reports occurs in 19%). It decides nothing.
- **Who lends (technical).** Each year of the record is given one fresh year, the same for all rights, so that an error shared by a whole year stays shared. Each right takes a new lender for each run of years, a run being as long as the number of fresh years, so that errors that persist are kept as far as the copies can show them. One lender for all years cancelled out: every comparison of early with late pumping then held the same error on both sides. If the lender's late report was of another kind (an amount, a zero, a missing report), another right with the right kind is taken from the same fresh year, and only failing that from another year. The shares found each way are reported.
- **An amount in place of a zero or a gap (technical)** is the lender's early amount, scaled by the two rights' means over the known years of the five before, years without pumping included (technical, draft 11). Never by later years, since that would hand the forecast the future it is not to see.
- **What cannot be put back** (no lender of that kind, or nothing pumped before) stays as it is and is counted. Above 2.5%, the check is not evaluable. The share is taken over the right-years that at least one forecast reads in corrected form, each counted once (technical, draft 11); the share over all right-years is shown beside it. A row that does not state its share stops the run.

**The second check: the lean of each kind of future (ruled December 30)**

- **What is done.** Reports are grouped by what the ground they draw on went on to do, and the average correction of each group is measured in the fresh reports. Honest corrections go up and down alike in every group. If the corrected reports of sites that later fell were raised more than others, that is a lean. Each group's lean is taken out of every corrected report twice, and the test is run once more. Nothing is drawn at random.
- **Example with made-up figures.** Early totals of 100 in two groups become 150 and 100. Together they rose by 1.25; the first leans up by 1.2, the second down by 0.8. Taken out once, both totals are 125, and the hint is gone. Taken out twice, they are 104 and 156: the hint is turned round.
- **What twice means.** It is a strain put on the result, not an estimate of the first reports. A tracker that leaned on the hint is misled by it, and one that did not still leads. A failure says that the lead does not withstand this strain, and accuses nobody. The run with the lean taken out once is reported beside it and decides nothing.
- **The groups (technical).** The newest report that a forecast reads is that of the year before it. For a report of year k, that forecast is made at the end of k + 1, and the six Januaries its outcome can read are those of k + 2 to k + 7. Sites known to be at or below the floor in one of the six form one kind, halved by how fast they fell in the three years after the report. All others are sorted into thirds by that fall. Near the end of the record some of the six Januaries are still to come; such reports stay in their third, and their number is shown. A January missing from the record is counted apart from one still to come. Without a known fall a report belongs to no kind, even if its site is known to reach the floor.
- **Where a report belongs (technical).** To the sites nearest to the points in use in that year, within a block's radius, in the same shares by which it is divided among blocks. A right with points at two sites belongs half to each, and nothing counts twice. Each part of a report is corrected by the lean of its own kind, and each block receives its own corrected part (technical, draft 11): a report corrected as a whole and divided again gave one kind part of the other's correction, and the contrast was not turned round.
- **What it rests on (technical).** Each kind needs 200 fresh reports with both figures on record. If the halves that reach the floor hold fewer, they are read as one, and then with the third that falls most. If a third holds fewer, or a group's early or late total is zero, there is no lean to measure and the check is not evaluable.
- **Shown beside it:** for each kind, the totals, the number of rights and years, the moves between amounts, zeros and gaps, the share of the largest right, and the lean without that right and without each year. Also the lean measured from complete futures alone, those whose six Januaries are all on record, with its evidence: a hint at a fall that no January shows yet hides among the others of its third. It decides nothing, since it has far fewer fresh reports to rest on.
- **What it cannot see (limitation).** Multiplying leaves a zero a zero, and a hint that raises some reports of a group and lowers others by as much has no lean. The registered claim is that much and no more: the lead does not rest on a difference between these kinds of future in how far reports were corrected.
- **Its price (limitation).** An honest correction can go with a later fall, for example where farms in trouble report late and low at first. The check may then take back a lead that was earned. On made-up places where first reports understated pumping at sites about to fall, the tracker led at 15. On the true first reports it fails at 5 of these. The checks rejected 5: four of the five, and one lead that was earned.

**When a check passes (technical).** In each rerun, the tracker's lead over R7 and over R7L is computed on the forecasts both can score. A lead that is undefined is set to −2 for a lower median and +2 for an upper one. A check is passed if both lower medians are above zero, fires if either upper median is zero or less, and is otherwise not evaluable. The second check is a single run, read in the same way. A set of reruns decides only when it is complete: each of its numbers present once, with both leads, all made from the same inputs, settings and code. The bedrock check of section 5 is read by this rule as well.

**Trials.** On 1,000 made-up sites with about 100 collapses, 3 reruns and 30 draws: where the theory holds, the tracker led at 57 places, and the two checks together agreed with the true first reports, known in made-up worlds, at 53. They rejected two leads that were earned and let two pass that were not. With small to large corrections they rejected none of 30. Where pumping says nothing and corrected reports hint at the future, 46 leads arose that were not earned, and 45 were caught: hints at the next years, at reaching the floor (faint ones included), in zeros, and inside each third alone. The first check by itself caught 8, and the lean taken out once would have caught 31. The one missed hinted at the fall in the three years after those that the groups look at, and more draws did not catch it. These figures replace those of the first trial, whose code left filled-in years out of the fit. Without any hint, the tracker led both rivals by luck at 2 of 40 such places, and at none did both leads clear their margin (`corrections_two_checks.txt` and `false_worlds_at_full_size.txt` in `data/simulation/protocol_trials/`). Repeated with the repairs of draft 11 on six places of each world: none of 18 earned leads under small to large corrections was rejected, and 29 of 30 unearned leads were caught. The one that passed both checks again hinted at the three years after, at a place whose counts would not have sufficed (`corrections_after_sixth_review.txt`).

## 4.6 Resampling units (technical)

- **Squares.** The aquifer is divided into squares in one named projection, UTM zone 14 north (NAD 83), with its own origin, lower edges included. Every distance uses the same projection. Each site belongs to one square with its whole history. The side is twice the range of section 4.3 or four times the radius, whichever is greater, and never more than 36 miles.
- **Why a limit.** An unbounded side could leave too few squares for any verdict: a range of 50 miles would give squares of 100. On made-up sites over 150 by 200 miles, squares of 24 to 36 miles did about as well as any size. If the limit applies, the interval is labelled as possibly too narrow.
- **Resampling:** 10,000 resamples of whole squares, as many as are occupied, the same draws for every predictor, 95% percentile interval, generator PCG64, seed 20261218. A resample without a collapse or without a quiet case takes J = 0 for every predictor and is counted.
- **Four grids.** The procedure is repeated with the grid shifted by half a side east, north and both. The interval used is the envelope: the lowest of the four lower ends and the highest of the four upper ends. On made-up sites it held the true lead in 90 to 97% of trials for squares of 24 to 36 miles, against 86 to 95% for one grid. It remains an approximate interval.
- **Reported:** the squares occupied, those holding collapses, and the resamples without a collapse. With fewer than 20 occupied squares in any grid, the interval checks are unevaluable.
- **Each comparison by its own evidence (technical, draft 10).** The same draws serve the tracker and every comparison, but the squares, the squares with a collapse and the draws without a value are counted for each comparison on its own forecasts. A comparison that rests on two squares has two, however many the tracker has. Below 20 it gets no interval, and neither does one without a collapse or without a quiet case. Its point score still decides its check (section 8).
- **Shares from few or unequal squares (H2, H4 and the floor of 4.1).** Resampling squares gives an interval of no width when every case agrees. These use the interval set out in section 4 of `well_annex_active_on_paper.md`: H2 and H4 on the same four grids, the floor with townships as units. Each end is drawn at 1.25% (draft 9: 2.5%), because large squares unlike the small ones let a true half pass as a majority in up to 4.8% of draws; now in at most 2.2% in the worst world found. The floor keeps 2.5%: a false floor needs two shares to err at once and none came up in any world tried, while the wider interval would lose true floors (48% in place of 78% of sets in one of the worlds tried). It is approximate, is called so, and rests on units that are independent of one another.
- **No answer is not zero.** A resample in which a comparison lacks one of its sides has no value. It is counted, and above 2.5% of such resamples no interval is given. (J = 0 in a resample without a collapse or a quiet case, above, stays as ruled for the scores.)

# 5. What a forecast may know

**Ruled.** The cutoff is December 31 of the forecast year. Pumping uses the dated copy where one exists and otherwise the corrected figure, under the label, the safeguard and the no-estimate rule of the design's section 4.6.

**Bedrock (ruled December 27).** The design admits a forecast to the headline only if every input other than pumping is in the version available at the time, and it also fixes one dated version of the Geological Survey's bedrock surface for use throughout. Taken together, the two rules would have left no forecast in the headline. The fixed version is therefore allowed in the headline, under a label and a check.

- **Label.** Thickness is computed from a bedrock surface of a stated later date. The result is never described as a forecast made only from what was known at the time.
- **Why it is allowed.** The tracker, R7, R7L and the outcome all read the same thickness from it, so none has access to a revision the others lack. They may still respond to it differently, which the check measures. Corrected pumping is different, because only the tracker reads pumping.
- **Check, binding.** The test is rerun 500 times with each site's bedrock disturbed at random and held at that value for all its years. What is drawn, with its sign, is the height of the rock in a log less its height on the map, and it is added to the map. If the log finds rock 2 feet higher than the map, the water is 2 feet thinner. If those logs helped to build the surface, the error is labelled as probably too small. Thickness, layers, forecasts, risk set, collapses and events are all recomputed, and so are specific yield and an individual floor, which depend on the layers. **How the layers follow (technical, draft 10):** a log's layers are laid on the site's map by their height above the log's own rock. When the rock is moved the layers stay, and the rock cuts them: rock 2 feet higher takes the lowest 2 feet away, and rock 2 feet lower lies under 2 feet of ground that no log describes. If a log then no longer tells enough for a site's specific yield, the next nearest takes its place. An individual floor keeps its logs and its date. It is worked out with the coefficients of the site's own group of need, and a log that gives no floor, the site's own among them, gives way to the nearest that do (technical, draft 11). The shared floor, the learned coefficients, the radius and the other calibrated settings stay fixed. A site whose floor or specific yield can no longer be computed is unscored in that rerun and counted, and forecasts that lose their yield are counted beside it. The same disturbed bedrock goes to the tracker, to both rivals and to the outcome. The condition is that of section 4.5, and a rerun without the logs that yield and floor rest on is refused. The share of reruns in which the tracker leads is reported, with the number of collapses and events in each. (Technical form of the ruling.)
- **Second run, reported beside it:** the disturbance shared by all sites of one square of the unshifted grid, since errors in a map are shared by neighbours. (Technical.)
- **Rejected:** keeping the rule unchanged, which leaves no headline on past years; and using the bedrock known in each year, which makes a site's thickness jump when the map changes although no water moved.

**Site locations and accuracy codes (ruled December 27).** The later version is allowed under the same label. They describe the well and hold nothing about its future. Where dated copies exist, the number of sites whose entry changed is reported.

**What counts as known at the time (technical).** A dated copy of the pumping data is historical for a forecast only if it had been made by that forecast's cutoff. A later copy that contains an earlier year does not count.

**One version, read whole (technical, draft 10).** For each block, a forecast reads the latest such copy that covers every report of the block's rights up to the year before the forecast. Where there is none, it reads the corrected reports, as a whole, under their label. One series is never pieced together from two versions: early figures followed by a last year revised differently would show a jump that nobody pumped. A year that the copy covers but in which no report came is missing, and section 3 applies to it. A right that the copy leaves out sends only the blocks it pumps in to the corrected reports. This holds for every right that today's record or any dated copy has in force in that year, so that a right that is gone today is missed as well (technical, draft 11). If the copies turn out to hold one year each, how to join them returns for settlement before registration.

**Drillers' logs (ruled December 27).** Specific yield is read from rock layers, and only the tracker uses it, so the exception for bedrock does not carry over. A forecast uses only logs of wells drilled before it. The Survey's later translation of drillers' words into materials is allowed under a label, because it sorts words that already existed and adds no fact from the future. Early forecasts therefore rest on fewer logs, and the number of sites that rely on neighbours or on the regional mean is reported for each year. A second run with every log, whatever its date, is reported beside the result and does not decide.

**One floor for each site (technical).** Where individual floors lead, a site's floor is worked out once, from the layers available when it first becomes available, and is kept for every forecast, rival, outcome and event. Without this, a log drilled later could turn a January above the floor into one below it. A site enters only once its floor exists.

**What may still be later.** The status of a right is read from the copy itself. The places of its points of diversion are read from today's record, by the years each point was in use, under the label of site locations.

**Strictly historical** is said only of a forecast for which every input was in the version available at its cutoff. Forecasts from dated pumping and from corrected pumping are reported apart, and both carry the labels of any later version they use.

# 6. Collapses and separate events

**Collapse (ruled).** Two consecutive Januaries at or below the floor, dated to the first. The risk set, first dip, recovery and dropped wells follow the design's section 4.8.

**What counts as a separate event (ruled December 27): drought as trigger or as cause.** A drought can trigger a collapse without being its primary cause, because the weakness came first.

- **Unit.** What is counted is a confirmed collapse, named by its site and first January. It counts once, however many forecasts warned of it. A second collapse after a confirmed recovery is another one. A collapse counts only if at least one scored forecast had it in its horizon.
- **Drought collapse.** A drought's last year is its last dry year. A site's division comes from the published boundary file; on a line, the division with the lower number. A collapse belongs to a drought of its climate division if it is dated to a January from the one after the drought's first year to the one after its last. Rainfall gives twelve such droughts across the five divisions from 1998 on.
- **Already on course.** A site was on course for the floor if a straight line through the five Januaries up to and including that of the drought's first year, by the median-slope method of R7L, reaches the floor within five years. At least three of the five are required, that of the drought's first year among them, and no later reading is used. Such a site is counted by its own decline.
- **Not on course.** All other sites that collapsed in the same drought of the same division form one event. A site whose earlier course cannot be read joins them.
- **Neighbours.** Sites counted by their own decline, and sites that collapsed outside any drought, form a second class, never joined to a drought's event. Within it they are joined when they lie within the range of section 4.3 and within two years of each other. Joining passes along a chain: if A joins B and B joins C, all three are one event, however far A lies from C. This is a cautious way of counting and no finding of a shared cause.
- **Repeated collapses link as well (technical).** The chains are drawn over all collapses that count, a site's second included. A second collapse can therefore join two first ones that lie too far apart in time by themselves. The go-ahead counts the events that hold at least one first collapse, and the number that first collapses alone would give is shown beside it. This only ever lowers the count.
- **Beside the ruled count:** the strictest count, which keeps every link of the ruled count and also joins all collapses of the same drought and division; and the largest, in which neighbours are not joined and only the sites of the drought rule are. The ruled count must meet the minimum of 20. This replaces the design's section 4.9, which asked it of the smallest number.
- **Blind to the tracker.** The rule uses levels and rainfall only, never either predictor's flags.

**Survivors.** The purpose of the drought analysis is to find what separates sites that survive a drought from sites that do not. Every scored site in a drought is therefore kept, survivors and collapses alike. For each drought, the hit rate, the false-alarm rate and J are reported for every forecast made in its division during the drought, including those for sites that then collapsed, and the tracker's lead is reported with each drought left out in turn. H8 tests the reasons: margin, earlier path and what weakened the site. Few droughts exist, so H8 stays exploratory in strength.

# 7. Go-ahead (ruled)

**What is counted.** To match the simulation, which lets a site collapse once:

- distinct sites with a scored forecast;
- distinct sites with at least one collapse that counts, by their first one;
- the events that contain those first collapses;
- the share of scored forecasts, not of sites, that are changing (design, section 4.10).

Repeated collapses, the share of changing forecasts before collapses and in quiet cases, unknown and inactive forecasts, and the forecasts lost for each reason are reported beside them, all without any flag. Each site-year is either a scored forecast or lost for one named reason: need or floor not known yet, record too short, no level, no pumping for the last year, at or below the floor or not recovered, no warning computable, outcome not known.

**The share of changing forecasts (technical)** is taken over all scored forecasts, those of unknown status included, first as unchanged and then as changed. Example: 20 changing, 75 not and 5 unknown give 20 to 25%, and the requirement must hold across that range. Leaving the unknown out would give 21% and hide the doubt.

**The requirement.** The counts must meet a combination in `data/simulation/well_site_count.json` at the run shares on both sides of the share found, or at the one share if it falls exactly on it, with at least 20 separate events. The run shares go from 5 to 50%, and nothing is read outside them. If forecasts of unknown status could move the share into another step, that step must be met too.

For about 1,000 sites this means 40 to 80 collapses, depending on the share. Meeting it gives at least an 80% chance of scoring above the stronger rival under the assumptions of the simulation: a lead of 0.04 at changing and 0.02 at steady forecasts, and an equal share of changing forecasts before collapses and in quiet cases. The chance that the interval of the lead also lies wholly above zero is then only about 15 to 17%. This is stated whenever the result is discussed. A second simulation used the tracker's own forecasts under the final rules, with sites grouped by need and gaps in the records (`data/simulation/final_rules_v0_9.json`). At 1,000 sites the chance of scoring above both rivals was 86% with 80 collapses and 75% with 40, and the chance that both leads also clear their margin of error was 17% and 10%. Without the group above 180 acres the figures were 83% and 77%, and 15% and 12%. Each chance comes from 500 sets and is uncertain by about 3 to 4 points. The collapses are counted among the sites that enter the headline. This gate alone decides whether scoring goes ahead; the two older gates of the design are reported beside it.

If the counts fall short, the finding is that Kansas cannot tell the forecasters apart. Texas is added or the test moves.

# 8. The verdict

**Scores.** Hit rate S, false-alarm rate F, and J = S − F, over scored site-years with a known outcome. Each comparator is scored against the tracker on the site-years where both can run.

| **Check** | **Fires if** | **Standing** |
|---|---|---|
| Go-ahead | Read first, and never a failure: section 7 | Ruled |
| R1 | The lower bound of J's 95% interval is 0 or below | Ruled |
| R2 | S is below 0.50 | Ruled |
| R3 | F is above 0.30 | Ruled |
| R4, critical slowing down in pumping | Its J equals or beats the tracker's | Ruled |
| R5, depletion among the other sites of the district | Its J equals or beats the tracker's | Ruled |
| R6, where the official record is silent | The lower bound of J's interval there is 0 or below; unevaluable with fewer than ten collapses | Ruled |
| R7, constant yearly percentage | Its J equals or beats the tracker's | Ruled, binding |
| R7L, straight line | Its J equals or beats the tracker's | Ruled, binding |
| Pumping corrections undone once | Section 4.5, first check | Ruled, binding |
| The lean of pumping corrections | Section 4.5, second check | Ruled, binding |
| Bedrock check | Section 5 | Ruled |

The verdict is read in this order:

1. **Not enough evidence:** any part of the go-ahead of section 7 is not met or cannot be read. Nothing is scored. This is a finding about the records and no failure.
2. **Fail:** any check that can be evaluated fires. The check is named.
3. **Incomplete:** nothing fires, but a check could not be evaluated.
4. **Pass:** every check was evaluated and none fired.

**When a check cannot be evaluated (technical).** A comparison needs at least one collapse and one quiet case among the forecasts both can score. Without them it is neither a win nor a tie. The same holds for R1 to R3 on the tracker's own scored forecasts. R6 also needs ten distinct collapses.

**R4's series (technical).** The memory of pumping is read from a site's first year on record without a break. A gap that cannot be filled in ends R4 at that site. The version that starts again after the last gap is shown beside it, on the same forecasts, and decides nothing.

**R5's reference sites (technical).** The share of depleted sites in a district counts every other site with a current January whose need and floor were known by the forecast year, including those already below the floor. A site whose floor becomes known later is no reference site before that. If there is no other region to compare with, R5 has no answer, which is not a quiet one. If only sites open to scoring were counted, all of them would stand above the floor, R5 could never flag, and the tracker would beat it by default. The regions are the five districts and the area outside them. Regions with fewer than three other sites are pooled by adding up their sites, so that one depleted site of two and none of two make one in four. R5 flags if the region's share is above that of all other reference sites. If fewer than three remain after pooling, it is unevaluable.

**Wording (ruled for every tracker).** “Scored above” is used with the lead and its interval. “Outperformed” is used only if the interval lies wholly above zero. A comparison without an interval of its own (4.6) is worded “scored above; its interval cannot be evaluated”, and one that cannot be scored is never worded as a win or a loss. “Robust” is used only if the verdict survives every admissible outcome for wells that vanished.

**Reported beside the verdict, without deciding it (`src/beside.py`).** All of it opens with the seal of stage 3, since each figure is a score. Each part gives the scores of the tracker, R7 and R7L on the forecasts that all three can score, and the lead with its interval. A part with fewer than 20 sites is given as a count alone. With this many parts some will lead or trail by luck, so no part is a finding by itself.

- **The headline's forecasts in parts:** by dated and corrected pumping; changing, steady and inactive sites and those of unknown status; forecasts and sites with and without filled-in years; groups of need, with and without the sites near a limit; dry spells, wet spells and ordinary years. A wet spell is the mirror of the drought rule: a run of years in the wettest third of 1901 to 2000 with at least one in the wettest fifth. Hits are also given by the kind of collapse (outside a drought; in a drought and already on course; in a drought and not on course).
- **Each drought:** the forecasts made in its division during it, and the lead with it left out in two ways: without the forecasts made during it, and without all forecasts whose five years hold a January that belongs to it. The second drops collapses and quiet cases alike, so that nothing is chosen by its outcome.
- **Versions of the tracker:** the margin-only version and the one that credits unexpected water (the windfall diagnostic), the latter also by the sign of what the balance leaves unexplained and by whether the crossing may lie before the record. R7b must give R7's warnings, as a check of the code. R4 is started again after a gap.
- **Vanished wells, both ways:** the lowest and highest value of each score and each lead over every way of filling in the outcomes that are not known, the same for both sides, with the tracker's interval when all of them go against it. A check that some of these outcomes could turn is said to depend on them.
- **The test once more with one thing changed:** without filled-in years; without bridged Januaries; the floor less 10 and plus 10 feet, at one-third and two-thirds of P, at half of each group's own standard (295 gallons a minute for the middle group), and at the official 30 feet, which is labelled as the official line; shared and individual floors; every log whatever its date; the 1984 map of specific yield; flagged readings removed; years before 1990 included. Each is shown by itself and beside the headline on the forecasts the two have in common, so that a change in the readings can be told from a change in who is read. A run that could not be made is named.
- **The climate run (secondary, `src/climate.py`).** Ruling 4 of the design proposed net inflow that follows rainfall. The level change of a year is a + b x less pumping over S, where x is the division's rainfall in standard deviations from its mean of 1901 to 2000. b is held toward zero (0.5 feet a year for each standard deviation), and pumping answers to rain by a factor found from year-to-year changes. Each of the 500 draws then takes one real run of five years from the record since 1901 that ended before the forecast year. Reported: warnings, the stated chance of collapse with its error, and a rival that knows rain and levels but no pumping, so that a gain from rain is not taken for a gain from the balance. Heat waits for temperature records (`data/simulation/protocol_trials/climate_run.txt`).
- **The satellite check of reported pumping (`src/watered_land.py`, ruled January 1, 2027, as a report that decides nothing).** For each site, the water reported per acre that the yearly maps (LANID, 1997 to 2017) show as irrigated. Its yearly drift, with rainfall beside it, is compared with the median drift of the other sites of the district. A site is flagged where it parts from them by at least 1% a year and by more than 1.645 standard errors, with at least ten years and ten neighbours. A forecast reads only maps and reports of years before it. Scores are given for sites in step, flagged either way, and without an answer. A drift that a whole district shares is given by itself. Less water reported on the same land can be a report that fell behind or a farmer who uses less; the map cannot tell them apart, no figure is corrected, and nobody is accused.
- **How the satellite check is read, fixed in advance.** It changes no verdict, and it is read only if the tracker fails (ruled January 1, 2027). Each site is judged once, on all its maps: judged forecast by forecast, a report that is about to fall behind would count as in step until it shows. Three readings are allowed:
  1. At sites in step the tracker leads both R7 and R7L with the whole interval above zero, and at flagged sites it fails to lead one of them: "compatible with reports that drift, or with real cutbacks the map missed". The second half is needed because land left unwatered for long may be absent from the maps altogether, and then an honest cutback looks like a report that fell behind.
  2. At sites in step it fails to lead one of them: the drift of reports explains nothing, and the failure counts against the hypothesis in this domain.
  3. Anything between, or too few sites: "cannot tell".
  How often each comes out, on made-up places of 1,000 sites: where pumping says nothing about the water, the first reading came out at none of 8 places and the second at all 8. Where the hypothesis holds and a third of the sites falls to 40% of the truth, the tracker failed at all 8, and the readings were the first at 2, the second at 4 and the third at 2. The second reading is therefore always given with this table beside it: it refuses an excuse, and by itself it does not show that reports were sound.
  An excuse therefore asks for more evidence than a failure does. Example: +0.03 (interval 0.01 to 0.05) in step and −0.20 at flagged sites is the first reading; +0.005 (interval −0.02 to 0.03) in step is the third (`data/simulation/protocol_trials/watered_land.txt`, `watered_land_readings.txt`).
- **Reruns:** corrections doubled; the lean taken out once; the bedrock disturbed by whole squares; other tables of specific yield (4.4).
- **The two older gates of the design:** ten collapses, and an 80% chance of clearing R1 at the two old settings.
- **Strictly historical forecasts** are none, since the bedrock is of one later version for all (section 5). Their number is reported as zero with the reason.

# 9. The meta layer

The headline does not read the meta layer. H2, H3 and H9 do.

**Messengers (ruled December 27).**

| **Messenger** | **Source** | **Standing** |
|---|---|---|
| Geological Survey, pumping that would hold levels steady | Dated reports, 2018 and 2023 | Read by district; built from the same records as the tracker, so never independent confirmation |
| Geological Survey, usable-lifetime maps | Every dated edition that can be recovered. Posted: maps of data periods 1996–2000, 2000–2005 and 1996–2006 | Read by script. Publication dates to confirm before use, since an edition speaks only after it was published; the years 2000, 2005 and 2007 of the design may be data years |
| The five groundwater management district boards | Dated management programmes, and board minutes where posted, read board by board | District 5: programmes of 1976, 1979, 1988, 2018 and 2025 posted. Districts 1 to 4: only the current one posted. Minutes: district 3 from 2012, district 2 from 2016, districts 1 and 4 from about 2023. The rest is a gap of kind 1, to be requested |
| Voluntary conservation plans | Filed plans, since 2015 | Read plan by plan, where one exists |
| Voices that put continued pumping first | Dated positions of organizations in public hearing records | One record found with its speakers sorted (Sheridan 6, 2012); it holds no organization opposed. The state's files could not be opened. Unmeasured for now, kind 1, to be requested |

- **Dates.** An edition or programme speaks only for years after its publication, until the next one replaces it.
- **At least two messengers that serve different values** must speak in the same area and year before a split can be reported. Where only one speaks, the reading is labelled partial.
- **What is registered for each messenger is the value it serves,** read from dated commitments. Its alignment is stated only together with the regime it presupposes, and no regime is assumed.

**Reading commitments from text (technical).** Two separate agents each read every document without seeing the other's reading, any outcome, or any flag. The unit is one dated commitment by one body for one area and proposal, so a document may hold several. Proposals are told apart from adopted measures. Each commitment receives one of five codes: a binding reduction is proposed or adopted; a numerical goal without a binding limit; voluntary measures alone; present use is defended or a reduction opposed; no commitment. The code rests on a quoted passage with its page. Disagreements are reported with their number and settled by a third reader. Private names are dropped.

# 10. Secondary hypotheses

H2 to H9 and the reciprocal comparison group stand as in the design's section 5 and in their annexes. Where an annex is more exact or later than the design, the annex governs, and every rule of this protocol holds unless an annex names it and replaces it. The design gives the question and the prediction of each; the table of verdicts in the annex is the complete one. Each hypothesis has its own data gate, and none can rescue or overturn the headline. H9's scope stays open until the Division of Water Resources says whether earlier authorized quantities can be had: at every site if they can, and otherwise only where dated public orders set the limits.

The annexes are written: `well_annex_limit_response.md` (H2), `well_annex_advice_and_limits.md` (H3), `well_annex_active_on_paper.md` (H4), `well_annex_near_the_floor.md` (H5), `well_annex_forward_test.md` (H6), `well_annex_binding_limits.md` (H7), `well_annex_drought_survival.md` (H8), `well_annex_lasting_cuts.md` (H9) and `well_annex_reciprocal_group.md`. Each secondary test needs its own annex, which fixes its population, thresholds, estimators and what counts for and against it. An annex is frozen before stage 3. A hypothesis without one by then is not registered, and any later analysis of it is labelled exploratory.

R6 is read from a dated list of official instruments with their areas and terms. A record that cannot be found is no evidence of silence, and such a site-year is left out of R6.

The shares of resource debt by layer are shares of the deficits accrued. Repayments and the net resource debt are shown beside them, since assigning repayments to a layer would need a rule of its own.

# 11. Blindness and departures

- The rules of `CLAUDE.md` hold until scoring is complete. Every exposure is entered in `exposure_record.md`.
- Scripts print pooled figures and counts. A cell with fewer than 20 wells is reported as a count alone.
- Each script is tested on made-up files of the same layout before it reads a real one. A failure on a real file is repaired only for reading and format, with the change recorded.
- A return named in section 2 may lead to a new, numbered registration as long as no outcome has been read. The earlier one is kept, with the reason.
- Once stage 3 has begun, nothing changes in the headline. If a defect stops the computation, the result is suspended and the defect reported.

# 12. To settle before registration

| **Item** | **Standing** |
|---|---|
| A. Bedrock, site locations and accuracy codes in the headline | Ruled December 27 |
| B. What counts as a separate event | Ruled December 27 |
| C. Messengers and map editions | Ruled December 27; the search for the boards' older programmes and for hearing records is under way |
| Rules marked technical | Reviewed December 27; corrected here after tests on made-up wells |
| D. Filling in a missing pumping report | Ruled December 27 |
| E. Drillers' logs made after the forecast | Ruled December 27 |
| F. A site without a usable log, if individual floors lead | Ruled December 27 |
| Projection window | The last five calendar years, at least three of them known, as the simulation code has it. Pumping and renewal must both be known in those years. This replaces the drifts of the general specification's section 6 |
| The limit for the error of filled-in reports (section 3) | Set at 38% from trials, December 27 |
| A simulation with the final rules | Done December 27 (specification 0.8) and again December 29 with sites grouped by need (specification 0.9); the tracker scored above both rivals each time, and the go-ahead table stands |
| Second review (December 27) | Its points are worked in here |
| J. Filled-in years in the fit of renewal | Ruled December 27 |
| Annex for H8, drought survival | Draft 3, `well_annex_drought_survival.md`, after two reviews; all rulings made (December 27 and 29); its trials are run again with the registered code before stage 3 |
| Annexes for H2 to H7, H9 and the reciprocal group | New drafts December 30, after the third, fourth and fifth technical reviews and the rulings of December 30 on H4, H6 and H7; their trials are run again with the registered code before stage 3 |
| Sites grouped by need, each group with its own standard and floor | Ruled December 29 (`well_annex_groups_by_need.md`). The floor script finds a floor for each group, and the final simulation has been run with them (December 29). The area watered in the first years is still to be found in the records |
| Sites above 180 acres whose floor is not supported | Ruled December 29: left out of the headline and counted, with a calculated floor beside it |
| A contest between floors for each group of need | Settled between the reviewers, December 30 |
| What the field STATUS of the drillers' reports means, code 3 included | To ask the Geological Survey |
| A second source for the floor of the largest group (drillers' reports linked to rights) | Unavailable until it is written and tried; until then the group is treated by section 3a of its annex |
| The fourth review: the test of the fall, unequal squares, the contest, dates of need and floor, the secondary rules | Repaired December 30, each repair with a check that fails when the old error is put back |
| The third review: code of the floors, the neighbouring logs, the rivals and the secondary rules | Repaired December 30, each repair with a check that fails when the old error is put back (`src/floor_repairs_checks.py`, `src/secondary_rules_checks.py`) |
| The fifth review: filled-in years in the fit, which copy is read, the two checks of corrections, the moved rock, the seal, squares of each comparison, the share interval | Repaired December 30, each repair with a check that fails when the old error is put back (`src/scoring_checks.py`) |
| Two checks of pumping corrections, the first undone once | Ruled December 30 |
| H9's scope | Waits on the Division of Water Resources |
| Use of the water-level database | Waits on the Geological Survey |
| Kansas State handbook C560 (0.25 inch a day, 589 gallons a minute on 125 acres; 0.30 to 0.32 inch on sandy soils) | Confirmed on the page image, December 27 |
| Nebraska guide G1851: its rates are net, before losses in the sprinkler, and draft 22 of the design now says so | Numbers still to be seen on the page |
| Johnson's table of specific yields (Water-Supply Paper 1662-D, pages D1 and D70) | Confirmed on the page image, December 27: all ten materials match, and so do the 24 entries of our file taken directly from it |
| Corrected sentences of the design | Done, design draft 22 |
| Code for sections 4.2 to 4.5, the check of section 3 and the error of the bedrock map | Written and tested on made-up files, December 29 (`src/calibration.py`, `src/calibration_checks.py`) |
| Forecasts of the control areas that read their limits (H6), over six years | To write before January 1, 2028; the tracker and both rivals already project six |
| Converters from the agencies' files to the tables that code reads | To write once the files' layouts are known |
| Code for the disturbed reruns of 4.5 and 5 and for section 4.6 | Written and tried on made-up places, December 30 (`src/scoring.py`, `src/ground.py`). The full sets of 500 on made-up places are still to be run |
| The error of each accuracy code | To ask the Geological Survey for its list; the table is empty until then |
| The value of each material, drawn once for all sites that hold it (4.4) | Written and tried on made-up places, December 31 (`src/materials.py`, `src/ground.py`, `src/scoring.py`) |
| Reports beside the verdict (section 8) | Written and tried on made-up places, December 31 (`src/beside.py`, `src/beside_checks.py`); the floors, maps and longer records that some runs need come from the calibration and the converters |
| The seal and the other findings of the sixth review | Repaired January 1, 2027, each repair with a check that fails when the old error is put back |
| The registered recipe (section 2) | Written at registration; to be compared on both machines that will run the code |
| The climate run and the satellite check (section 8) | Written and tried on made-up places, January 1, 2027; the maps are still to be fetched, and their values are read by script alone |
| R6 | Waits for the dated list of official instruments; until then no verdict can be better than incomplete |
| Copies that hold one year each | How to join them, if the copies turn out to be of that kind |
| Section 4.4, a new rule for the distance of a neighbouring log | Technical; corrected December 30 after each review |
| The planning simulation (specification 0.9) | It draws illustrative clusters and lets sites collapse once. It shows the chance of winning if the counts are reached, and says nothing about the chance of reaching 20 separate events |

# 13. Differences from the simulation

| **Matter** | **Simulation 0.6** | **This protocol** |
|---|---|---|
| Collapses at a site | One at most | May recur; the go-ahead counts the first |
| Forecast years | 18 for every site | Up to 23, with later entry and re-entry |
| Least record for the fit | 10 balances, with 8 tried separately | 8 consecutive balances at entry |
| Floor | 30 feet, for illustration (0.9: one for each group of need) | Measured for each group of need; shared or individual |
| Missing records | Dropped | Filled in by section 3 |
| Units resampled | Clusters joined by an event | Squares, four grids |
| Resamples | 1,000 | 10,000 |
| Specific yield | One estimate per site, error 0.25 | From dated logs, with one draw of each material's value for all sites and the site's own error of reading |
| Level error | Known and equal | One for each January, by its accuracy code (section 3) |
| Random numbers | One set | The same set in the headline and in every rerun |
| Kept the same | 500 draws, a flat prior on inflow, the grid of 20 values for yearly variation, the five-year projection | |

**A formula in simulation 0.6, section 4.2,** gives the overall advantage from changing sites alone. With a lead at steady sites it is p₊·ΔTPR(changing) + (1 − p₊)·ΔTPR(steady) − p₋·ΔFPR(changing) − (1 − p₋)·ΔFPR(steady). With 10% of forecasts changing, a lead of 0.04 there and 0.02 elsewhere, the overall lead is 0.022. The go-ahead table counts wins from drawn flags and does not use the formula.

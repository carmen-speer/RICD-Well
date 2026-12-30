# RICD-Well: annex for the forward test (H6)

Draft 3, December 30, 2026. Replaces draft 2. New: the bridge year uses the headline's own rule, and what counts as a warning. Not registered. It fixes the rules of H6 before any outcome is read, and it never changes the headline. Where it is more exact than the design, it governs. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. The question

Do forecasts frozen before a new period of limits begins come true? Nobody can know the answer when they are made.

# 2. The two sets of places

- **The control areas (ruled December 29).** Every control area over the High Plains aquifer in Kansas whose new limits begin in 2028. The list closes when the forecasts are frozen, and an area whose order is not signed by then is left out of this set. Known on December 29, 2026: the southwest Kansas control area named in the design, and two areas in northwest Kansas (Sheridan 6 and the district-wide area of district 4) that have requested terms for 2028 to 2032.
- **All of Kansas (ruled December 30).** Every eligible site of the headline test, frozen on the same day. This set has its own verdict.

The two are reported separately. The first is part of the second, so their results are not independent and are never added together.

**Why a second set.** Five events cannot tell skill from luck, and the control areas alone probably never reach the bar.

# 3. The freeze

- **Before January 1, 2028,** a public commit holds the forecasts, the code, the settings, the list of sites in each set and a fingerprint (SHA-256) of every input, with the last January and the last year of pumping known.
- **What is forecast:** whether a site collapses within the window. The tracker, R7 and R7L each give a forecast for both sets. The version of H9 that reads the limit gives one for the control areas.
- **What may be read:** only what is known on the day of the freeze, with the protocol's rules on what counts as known. The new limits are read from the signed orders.
- **Window (technical).** Collapses dated to the Januaries of 2029 to 2033, which close the years 2028 to 2032.
- **Six projected years (technical).** The last January known at the freeze will be that of 2027. Every forecaster therefore projects one bridge year, 2027, and then the five years of the new terms. The tracker carries pumping forward in all six years as it does in the headline, at the mean of the last five known years, because H6 tests that tracker and a rule of its own for one year would make it another. (Draft 2 named the last known year's pumping for the bridge.) R7 and R7L carry the level forward. A new limit is applied only from the year it takes effect. Example with made-up figures: a level 10 feet above the floor that falls by 4 in the bridge year and by 2 in each later year reaches the floor in January 2031. A projection of five steps would never look at January 2033.
- **What counts as a warning (technical).** Only the Januaries of 2029 to 2033 are read for it, by each forecaster's own rule. A dip projected for January 2028 alone warns of nothing in the window, and such forecasts are published apart.
- **If January 2027 is not final at the freeze,** no six-year forecast reaches the window, and none is made for that site.

# 4. Scoring

- **Confirmation (technical).** A collapse needs two Januaries in a row. One dated to January 2033 needs the final reading of January 2034, so the result is read once January 2034 is final.
- **A collapse in the bridge year,** dated to January 2028, came before the new limits. It is neither a hit nor a quiet case, and is reported by number. A single dip in January 2028 leaves the site in.
- **Scores:** Youden's J against R7 and R7L, a tie counting as failure, on the sites all three can forecast.
- **When a verdict is given (ruled December 30).** Only at the headline's own bar: at least 20 separate events, counted by the protocol's section 6. The interval also needs 20 occupied squares in every grid, and both collapses and quiet sites among the common forecasts. These are the whole bar: the table of site counts in the protocol's section 7 belongs to the headline. This holds for each of the two sets by itself. Resamples without a value are counted.
- **Below the bar** every forecast is published beside what happened, with the scores, and no win or loss is claimed.
- **At the bar, how it is worded (technical).** The lead is always given with its interval, and "outperformed" is used only if the interval lies wholly above zero. In the trials below, forecasters of equal skill still put one of them ahead of the two others about 1 time in 3, whatever the number of events. A lead without its interval is therefore a result of the count and no finding of skill.
- **Also read:** H7's comparison for the control areas, and the first question of H9.
- **Nothing is refitted** after the freeze. An error found later is corrected in a second, labelled run, and the frozen one stays the result.

# 5. Trials on invented places

Sites collapse in groups, and forecasts of neighbours tend to be right or wrong together; 1,500 worlds in each row (`data/simulation/protocol_trials/forward_events.txt`).

| **Separate events** | **Equal skill: 10 points or more ahead of both rivals by luck** | **Truly 4 points ahead: scores below one rival anyway** | **Spread of the lead, points** |
|---|---|---|---|
| 5 | 12% | 57% | 15 |
| 10 | 9% | 53% | 11 |
| 20 | 5% | 50% | 8 |
| 40 | 2% | 41% | 6 |
| 80 | 0% | 31% | 4 |

With five events, the least that draft 1 asked for, the lead swings by 15 points where the true one is 4. Twenty is the least at which a large lead by luck becomes rare, and more is better.

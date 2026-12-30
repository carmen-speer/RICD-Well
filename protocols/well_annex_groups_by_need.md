# RICD-Well: annex for grouping sites by need

Draft 4, December 30, 2026. Replaces draft 3. New: calendar years for need and floor, a calculated floor only from supported ones, and what counts as near a limit. Not registered. It changes the main test: whose full job is lost when a site is counted as collapsed. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. Why

Collapse means losing the ability to do the full job, at whatever level that happens for the individual container (ruled December 27). The design holds every site to one job, a full circle of 125 acres at 590 gallons a minute. A well that waters 60 acres and still does so would be counted as collapsed.

# 2. The rule (ruled December 29)

- **Sites are grouped by need.** Irrigation sites are grouped by the area they water, and each group has its own standard and floor.
- **Need is fixed from the first years on record and never lowered.** A farmer whose failing well forces him from 125 acres to 60 has lost the full job. Reading the need again each year would move the goalpost down with the well.
- **Towns, livestock and industry** form separate groups. They are reported beside the main result, unless a sound standard can be set for them.

# 3. The standard and the floor (technical)

- **Standard:** Y(a) = 590 · a / 125 gallons a minute for a acres, the same rate for each acre as the ruled standard. A block served by several wells is judged by the acres of each well, the block's acres divided by its wells in the first years.
- **First years:** five calendar years in a row, from the first year from 1990 on with any entry of the site's area, zero included. Of these, the first three years with some land watered and a known number of wells are used, and the largest area counts. A year that watered nothing shows no need. The block's area is divided by its wells year by year, before the largest is taken.
- **When the need is known.** At the end of the third such year, or of the fifth calendar year, whichever comes first. The script gives the place of that year in its table; it is stored as a calendar year, with the year of the source it came from, and no forecast, group or comparison before its end may use it. No later year is read. Example: a site with 60 acres in 1998, no entries for four years and 200 acres in 2003 has a need of 60, known from the end of 2002.
- **No need by this rule:** the site is unscored and counted. An area or number of wells that is no real figure counts as missing.
- **Groups:** up to 90 acres, 90 to 180, and above 180, judged at 60, 125 and 250 acres. An area of exactly 90 or 180 acres belongs to the smaller group. The limits are open for review.
- **Floor of each group:** the design's method, with Y(a) in place of 590, on the same drillers' wells. No record is split, because a yield can be held against any standard. Individual floors take Y(a) in the same way.
- **Each group has its own contest** between the shared floor and individual floors, by the switching rule of the design's ruling 2. The same townships fall into the same rounds for all groups, errors are never pooled across groups, and only a group that wins its contest switches. Example with made-up figures: individual floors err 20 points less among 600 middle wells and 5 points more among 100 small and 100 large ones. Pooled, they would win by 14 points and make two groups worse.
- **One floor from one place.** Every step that reads a floor takes it from one list, joined by the site's number (`src/site_floors.py`). A site whose need or floor is unknown has none anywhere.
- **The three figures are standards for a group,** not the exact job of each farm: 91 and 180 acres are both judged at 125. Section 4b shows the cost. The limits stay as they are and do not move after any outcome is read.
- **Everything else** in the main test stands. Sites of all irrigation groups are scored together, each against its own floor. The ten collapses are counted over all groups, and sites, collapses, events and squares are counted on the sites that remain once any group is left out.

# 3a. When a group's floor is not supported

The gates of the design's ruling 2 apply to each group. On made-up wells the two smaller groups always passed. The group above 180 acres never did where 15% of the drillers' wells were built for so large a need, and passed in 8 to 96% of sets where 30% were (`data/simulation/protocol_trials/need_group_floor_support.txt`). The usual reason is the first gate: few farmers install a well of 1,180 gallons a minute, so fewer than 20 in 100 reach that standard even over thick aquifer.

1. **First, a second source (technical).** If the State records the acres of each right, drillers' reports that carry a right's number are linked to it, and the floor is found from the wells built for that group alone, with the same gates. It decides only for a group whose first floor is not supported. Until this source is written and tried, it counts as unavailable. Both floors are reported wherever they can be found, which wells are linked is fixed before any yield is read, and the interval repeats the whole choice between the two sources in each resample, because a second try raises the chance that one of them passes by luck.
2. **If the floor is still not supported (ruled December 29),** sites above 180 acres are left out of the headline, and their number is reported with the reason. Collapse has to mean the same thing, on a floor that can be trusted, at every site that decides the verdict.
3. **Beside the result (ruled December 29),** those sites are scored on a calculated floor. It is labelled as calculated and never changes the verdict.
4. **If the floor passes the gates,** the sites stay in the headline and none of this applies.

**The calculated floor (technical).** A curve H(a) = c·a^β is drawn through the floors of the two smaller groups:

> β = ln(H₁₂₅/H₆₀) / ln(125/60), and H₂₅₀ = H₁₂₅·2^β.

Example with made-up figures: floors of 35 and 50 feet give β = 0.49 and a calculated floor of 70 feet. Both smaller floors must be supported, and H₆₀ must lie below H₁₂₅; otherwise there is no calculated floor. Its interval comes from resampling whole townships, both floors from the same draw. On made-up wells it averaged 73 feet where the truth was 71, and its interval held the truth in 93% of 30 sets. The interval covers the chance in the sample alone. How far the true floor may lie from the curve is not in it, and no interval is named if more than 2.5% of the resamples give no value.

If the floor of either smaller group is not supported, the choice returns for ruling, as the design says.

# 4. Trials on invented wells

Two hundred sets of 2,000 drillers' wells and 1,000 sites, over ground that varies.

| **Rule** | **60 acres judged wrongly** | **125 acres** | **250 acres** | **Lost sites found** |
|---|---|---|---|---|
| One standard for all | 13% | 7% | 20% | 88% |
| By need, all drillers' wells | 4% | 7% | 10% | 92% |
| By need, each group's own drillers' wells | 5% | 7% | 9% | 92% |
| By need, read again each year | 5% | 13% | 24% | 78% |

# 4a. The simulation with groups

On new invented aquifers with gaps in the records (`data/simulation/final_rules_v0_9.json`), each site held to the floor of its own group:

| **Sites** | **Tracker** | **Straight line (R7L)** | **Constant percentage (R7)** |
|---|---|---|---|
| All | 0.834 | 0.810 | 0.729 |
| Judged at 60 acres | 0.858 | 0.837 | 0.709 |
| Judged at 125 acres | 0.831 | 0.807 | 0.734 |
| Judged at 250 acres | 0.808 | 0.778 | 0.738 |
| Without the largest group | 0.838 | 0.814 | 0.728 |

# 4b. Farms of every size (December 30)

The trials above used farms of exactly 60, 125 and 250 acres. These use sizes from 20 to 700 acres, heaped near the usual ones, with 11% of farms within a tenth of a limit; 200 sets of 1,000 sites (`data/simulation/protocol_trials/need_mixed_sizes.txt`).

| **Sites judged wrongly** | **One standard for all** | **By group** | **A floor for each farm's exact size** |
|---|---|---|---|
| Size and ground unrelated | 10% | 7% | 6% |
| Large farms on better ground | 8% | 7% | 6% |

By group, 5 to 7% of the farms up to 90 acres were judged wrongly, 6 to 7% of the middle ones and 10 to 11% of the largest. Near a limit it was 8 to 9%. Three groups therefore capture most of what an exact standard would, and the gain over one standard is smaller than on the three exact sizes above. Where large farms stand on better ground, the largest group is called collapsed somewhat too often and the smallest too seldom. The main result is reported by group, with and without the sites near a limit: from 81 to 99 acres and from 162 to 198.

# 5. What the records must show

The kinds of use are documented. Whether the acres watered are recorded for each well and year could not be confirmed on a public page (December 29; kind 1), and Kansas is to be asked. If they are not, another measure of need comes back for ruling.

**In the secondary tests,** wells are compared only within the same group of need.

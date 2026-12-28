# RICD-Well: annex for the drought-survival test (H8)

Draft 1, December 27, 2026. Not registered. Fixes the rules of H8 before any outcome is read. It never changes the headline. Its three rulings (G, H and I) were made on December 27; the rest is technical and awaits review.

# 1. The question

What separates the sites that survive a drought from the sites that do not? A drought can trigger a collapse without being its primary cause, because the weakness came first.

# 2. Droughts and sites

- **Droughts** are those of the design's section 5, read from rainfall alone. Those since 1998 are used: twelve across the five climate divisions, in three groups: early 2000s, early 2010s, early 2020s.
- **A site is in the test** for a drought if it stood above its floor in the January of the drought's first year (the start), has a known margin there, and has at least three of the five Januaries up to it. Survivors and collapses are both kept. A site can enter once for each drought.
- **What is known at the start** is read with the inputs that the protocol's section 5 allows at that date.

# 3. What is read at the start

| **Reading** | **How** |
|---|---|
| Margin M | Feet above the floor |
| Path g, feet a year | The balance, below |
| Resource debt | The tracker's reading: whether the site is past its crossing, and the debt since |
| Earlier answer to dry years | The slope, below |
| Ground | Specific yield |
| Limit | Whether a binding limit was in force (design, H9) |
| Anchor | Imported or recharged water, substituted surface water, or support that lets pumping stop, where dated records show it |
| What weakened the site | Own pumping, neighbours' pumping, or an earlier drought not made up, each only where the records can show it; otherwise undetermined |

**How "already weakened" is read (ruled December 27).** From the balance: fitted renewal less the mean pumping of the last five years, over specific yield. Running up resource debt is the weakness, and a run of wet years can hide it from the level. The level's own trend over the five Januaries is reported beside it.

On made-up sites, the chance of ranking a site that fell in the drought above one of similar margin that survived:

| Years before the drought | Falling level | Balance |
|---|---|---|
| Ordinary | 0.87 | 0.89 |
| Wet | 0.64 | 0.80 |
| Dry | 0.93 | 0.91 |

**The earlier answer to dry years (ruled December 27).** The theory holds that a closed system has stopped correcting itself from feedback. A dry year is feedback, and whether farmers respond to it by pumping less is a signal of a system that still listens.

- **Reading:** the slope of the logarithm of a site's yearly pumping on the division's rainfall shortfall, over all years before the drought with every report present. At least eight such years are needed, two of them in the driest third. A slope at or below zero means the site pumped less, or no more, when it was dry. Only years before the drought are used, since pumping that falls during it may fall because the well is failing.
- **Prediction, registered before any outcome:** at equal margin and path, sites with the lower slope survive more often.
- **Kept apart:** years in which a binding limit held the site's pumping, and sites within 10 feet of the floor in any of the dry years, since a cut that is forced is no answer to feedback. The test is run without them, and the result with them is shown beside it.
- **Limit:** the first droughts have about eight earlier years to learn from, so the reading is rough there. On made-up sites that differed in this trait it picked the site that fell in 71 to 74% of pairs of similar margin, and in about 50% where they did not differ.

# 4. Outcomes

- **Collapse in the drought:** dated, by the registered two-January rule, to a January from the one after the drought's first year to the one after its last.
- **Fell later (ruled December 27):** still standing at the drought's end, then a collapse dated to one of the five Januaries after that, without having regained its margin of the start in between.
- **Survived:** no collapse through those five Januaries, or the margin of the start regained before any collapse.
- **Not known yet:** the records end before one of these can be said. For droughts that ended in 2022 the five Januaries run to 2028, with 2029 to confirm.
- **The main comparison** is between sites that fell in the drought and sites that survived. Those that fell later are studied as their own group: did they start like the first or like the second, with more water to spend? If another drought began before the later fall, the site is marked, because the fall may belong to that one.

- **Two kinds of collapse** are reported apart: a decline sped up (g below zero at the start) and a recovery cut short (g at or above zero).

# 5. The extra drain

For a site in year y of a drought, with rainfall shortfall s(y) as a share of the division's normal:

> X(y) = [β₁·E⁺ + β₂·Q]·s(y)/S

E⁺ is fitted renewal where positive, Q the mean pumping of the five years before and S specific yield. β₁ is the share of inflow lost and β₂ the share of pumping added when rain fails entirely. Both are pooled over all sites and never below zero. They are estimated by least squares from the yearly changes in level during earlier droughts, less g.

- **Sequence:** estimated on the early 2000s and tested on the early 2010s; estimated on both and tested on the early 2020s.
- **What the early 2020s can serve for now:** collapses in the drought against sites that had already regained their margin. The full comparison waits for the records. The tests of path and of the answer to dry years fit nothing, so they use the early 2000s as well as the early 2010s, eight droughts in all.
- **Check:** each group of droughts left out in turn, labelled as looking back.
- **Predicted margin:** M(j) = M + j·g − the drain up to year j. A collapse is predicted if two successive Januaries stand at or below zero.
- **Two uses:** with the drought's actual shortfall, labelled a conditional hindcast; and with only the rainfall recorded by each January.

# 6. The tests

Sites are compared only with sites of similar margin, in bands of 5 feet, because a thinner margin alone makes collapse likelier.

| **Test** | **Statistic** | **Supported if** | **Counts against it** |
|---|---|---|---|
| Weakness first | The chance, within bands, that a site that collapsed had the worse path g than one that survived | The lower end of its 95% interval is above 0.5 | The upper end is at or below 0.5 |
| The path adds to the margin | J of the rule with g less J of the rule with g = 0 | The lower end of the interval is above zero | The upper end is at or below zero |
| Answer to feedback | The chance, within bands of margin (5 feet) and path (0.5 feet a year), that a site that collapsed had the higher slope than one that survived | The lower end is above 0.5 | The upper end is at or below 0.5 |
| Whatever the cause | Collapse rates at equal margin and path, by what weakened the site | Interval of each difference within 10 points of zero | An interval wholly beyond 10 points |

- **Intervals** come from whole squares on four grids, by the protocol's section 4.6, with one site's droughts kept together.
- **Least evidence:** 20 collapses and 20 survivals in bands that hold both, from at least five drought-and-division groups. Below that, results are described and not tested.
- **The words** are "associated with survival". Sites did not receive their traits by chance, so no result is called a cause.
- **Every reading of section 3** is reported for survivors and collapses side by side, whether or not it separates them.

# 7. Limits

Few droughts exist, so the result is exploratory in strength. Droughts of one group struck several divisions at once and are not independent.

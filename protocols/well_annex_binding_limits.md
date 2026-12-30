# RICD-Well: annex for tight and loose limits (H7)

Draft 3, December 30, 2026. Replaces draft 2. New: places whose limit or use is not known, and a limitation of the check. Not registered. It fixes the rules of H7 before any outcome is read, and it never changes the headline. Where it is more exact than the design, it governs. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. The question and the prediction

**Prediction (ruled December 24).** The gap between pumping and renewal shrinks where a limit binds, and stays open where the limit exists only on paper.

Whether a limit really holds anyone back cannot be seen directly. H7 therefore asks two things in turn. Does pumping fall more under tight limits than under loose ones? And does it end up pressed against the tight ones?

# 2. Tight and loose limits (ruled December 29, names and check December 30)

- **Tight limit:** the block's limit is at or below 110% of its recent use, the mean of the five calendar years before the order.
- **Loose limit:** the limit is above that.
- **Neither:** a place whose limit or recent use is not known, or is zero, is sorted as neither and counted. A limit for several years is compared by its yearly share.
- **The check.** The result may be called *compatible with limits doing the restraining* only if more than half of the tight-limit places end up using between 90 and 110% of their limit, on average over the five years from the order. The share above 110% is shown beside it. A tight-limit place whose later use is not known counts as not pressed, and the share among the known ones is shown as well. If not, only this is reported: pumping fell more under tight limits.

**Reason.** A limit close to past use does not show that it held anyone back. So places are called tight-limit or loose-limit, and the claim that limits did the restraining also requires pumping to end up pressed against them.

**Why an upper end as well.** A place that pumps far more than its limit is not held by it. Example with made-up figures: the limit is 100, a farm used to pump 180, and a pest cuts it to 130. That is above 90% of the limit, and the limit held nothing back.

**Limitations.** Nobody can observe what a farmer would have pumped without the limit. Use close to a limit is a strong clue and not proof, because some farmers want just what the limit allows. A change from outside can also land on the limit by itself: if new sprinklers bring use from 120 to 100 where the limit happens to be 100, the check is passed and the limit did nothing. Dated programmes and price changes that struck tight-limit places alone are therefore listed beside the result. Areas also chose their own orders, so the result may not hold elsewhere.

**Two examples with made-up figures.** With recent use of 100 and a limit of 105, a farmer who wants 100 is under a tight limit and gives up nothing. With recent use of 100 and a limit of 115, a farmer who wanted 140 is under a loose limit and gives up 25.

**Why not by the order's wording.** Ordinary Kansas rights already carry yearly reports and penalties for pumping above the authorized quantity (K.S.A. 82a-732 and 82a-737), so enforcement terms do not separate a control area from ordinary ground. The terms of each order are still coded and shown. H7 no longer asks whether meters or penalties matter in themselves.

# 3. The test

- **Where:** inside each control area with a dated order, so that both kinds of block share the order, the reports, the penalties, the weather and the prices. The limits come from the public orders, and H7 does not wait for past authorized quantities.
- **Like with like:** both kinds are compared within the same group of need.
- **Change:** the logarithm of mean pumping over the five years from the order's start, less that of the five years before.
- **Statistic:** the mean change of tight-limit blocks less that of loose-limit blocks, less the same difference in the control.
- **The control.** The same blocks and the same limits, as if the order had come ten years earlier, sorted again by the five years before that date. A block that happens to pump much one year is likelier to be sorted as tight, and tends to fall back by itself. The control removes that. It needs pumping from 15 years before the order.
- **The gap, three ways (as designed):** pumping, renewal, and their difference, with a second run that holds renewal at its value before the order. The verdict rests on pumping with renewal held.
- **Counted only** where the block stood above the floor at the start, so that running dry is not read as restraint. Blocks that later reach the floor, stop pumping altogether or leave the record are listed by kind, with a second run without them (technical). A block with no pumping in a period has no logarithm and is listed, never given a small stand-in figure.
- **Least evidence:** 20 tight-limit and 20 loose-limit blocks in one area, at the order and at the control date, counted after every exclusion.

| **95% interval of the difference** | **Verdict** |
|---|---|
| Wholly below zero, and a fall of 10% is not excluded | Supported |
| Wholly below zero, and a fall of 10% or more is excluded | Supported in direction; a fall of 10% or more is excluded |
| Reaches zero, and a fall of 10% or more is excluded | Counts against a fall of 10% or more; direction not shown |
| Anything else | Not yet known |

Draft 1 let an interval such as −0.08 to −0.01 be supported and count against at once. A fall of 10% is −0.105 in logarithms, and it is excluded only if the lower end lies above that.

Areas are read one by one and then together, each area weighing the same. The interval resamples whole groups of neighbouring blocks, with the same draw for the order and the control. The verdict speaks for the areas read, and is never described as causal proof.

# 4. Trials on invented areas

The comparison alone. Supported, in %. *Quiet* and *restless* are blocks whose pumping wanders little or much from year to year.

| **Blocks in the area** | **Limits bind (quiet, restless)** | **The order changes nothing, or all blocks cut alike (quiet, restless)** |
|---|---|---|
| 20 | 79, 53 | 7, 7 |
| 40 | 95, 74 | 7, 6 |
| 100 | 100, 96 | 3, 4 |

Without a control, a false yes came in 10 to 71% of trials. Comparing areas with an order against areas without one gave a yes in 66 to 100% of worlds in which any order worked, enforced or not, so it cannot answer the question. It is shown beside the test.

With the check, 100 blocks in an area, 300 worlds in each row (`data/simulation/protocol_trials/tight_limits_pressed.txt`):

| **World** | **Pumping fell more under tight limits** | **And more than half at 90% of the limit or above** | **And more than half between 90 and 110%** |
|---|---|---|---|
| Limits hold | 100% | 100% | 100% |
| The order changes nothing | 4% | 4% | 0% |
| All blocks cut alike | 4% | 4% | 0% |
| Tight places struck by a shock that has nothing to do with the order | 100% | 61% | 0% |
| Tight places move to a crop that needs little water | 100% | 0% | 0% |
| Wells give out in the tight places | 100% | 0% | 0% |
| Limits ignored, and a mild shock | 8% | 8% | 0% |
| Limits hold, and a shock as well | 100% | 0% | 0% |

The upper end removes the false claims that the lower one lets through, and costs nothing where limits hold. A lower end of 80 or 85% would let more through, and one of 95% would miss the true case in more than half of the trials. The last row shows its price: where limits hold and a shock lowers pumping further, the check cannot see the restraint.

# 5. Competing explanations

Wet years, crop prices, and rules or subsidies that reward pumping. A shock that strikes tight-limit places after the order, from crops, energy or failing wells, is not removed by the control, which only covers what was already different ten years before.

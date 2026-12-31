# RICD-Well: annex for divergence and lasting cuts (H9)

Draft 4, December 30, 2026. Replaces draft 3. New, after the fifth technical review: when a corrected mean is read as zero, years without any difference in rainfall, and two rankings compared on the same blocks alone. Not registered. It fixes the rules of H9 before any outcome is read, and it never changes the headline. Where it is more exact than the design, it governs. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. The questions (ruled December 29)

H9 asks two questions, each with its own verdict. This replaces the design's rule that H9 is supported if its forecast scores above the other three. On invented aquifers in which limits made no difference, that rule still gave support in 24% of trials with 100 forecasts and in 84% with 3,000, because caution alone raises the score.

1. **Do cuts that no limit holds rebound more often than cuts that a limit holds?**
2. **Does reading the limit improve the forecast beyond plain caution?**

The definitions of a changing site, a paper cut, a bound cut, an unbound cut, flex accounts and unknown limits stand as in the design's section 5.

# 2. Do unheld cuts rebound more often?

- **Cases:** every unbound and every bound cut, at the first forecast year at which the block qualifies. Each site counts once, by its first cut (technical).
- **Rebound (technical):** mean reported pumping in the third to fifth years after the cutoff, corrected for rainfall by the block's own response in the reported years before the cut, at least eight of them, is at least halfway back from the recent to the earlier level.
- **Blocks lost from view (technical).** A block that reaches the floor, stops pumping or lacks reports in those years cannot show whether it would have rebounded. Such blocks are listed by kind. They are counted both ways. **Against the prediction:** a lost unheld cut as lasting, a lost held cut as rebounding. Support rests on this. **For the prediction:** the reverse. Only this can rule out a difference of 10 points. The survivors alone are shown beside both.
- **Why.** If the held cuts that would have rebounded are the ones that run dry, survivors alone show a difference where there is none. On invented blocks with one in five lost that way, survivors alone gave false support in 40 to 90% of worlds, and this rule in at most 4%. Its price is power: with one block in ten lost at random, a true difference of 40 points is still found in 87% of worlds with 80 cuts of each kind, and one of 20 points in 12% (`data/simulation/protocol_trials/rebound_lost_blocks.txt`).
- **Why both ways (December 30).** Example with made-up figures: of 100 cuts of each kind, 14 rebounded, 56 lasted and 30 vanished. The survivors show no difference, but the true one may be anywhere from −30 to +30 points. On invented blocks with a true difference of 20 points and one block in five lost, held cuts that lasted and unheld ones that rebounded, the survivors wrongly ruled out 10 points in 53% of worlds with 80 cuts of each kind, and this rule in none.
- **Correction for rainfall (technical).** For each block, reported pumping in the known years before the cut is set against the year's rainfall less its mean over the same years, by a straight line. Each later year is brought to that mean rainfall by the block's own slope, whatever its sign. The three years are then averaged; at least two must be reported. If the mean lies below zero it is read as zero, once, after averaging and not year by year. Example with made-up figures: corrected years of −0.04 and +0.02 average −0.01 and are read as 0, not as 0.01. Leaving such a block out would drop blocks with little use, and so tilt the comparison. A zero reached in this way is no sign that the block stopped pumping: blocks that ran dry, stopped or vanished are found by the rule for lost blocks, from the reports themselves. The means before the correction, and the number of blocks read as zero in each group, are shown. If the years before the cut had no difference in rainfall, the block has no slope, and is left out and counted. A block with fewer than eight known years before the cut is left out and counted. The uncorrected result is shown beside it.
- **Statistic:** the share of unbound cuts that rebound less that of bound cuts, within groups of need, with the interval from whole squares.
- **Least evidence:** 20 cuts of each kind in 20 occupied squares.

L is the lower end of the interval with lost blocks counted against the prediction, U the upper end with them counted for it, each the widest over the four grids, from the same resamples. Without lost blocks both come from one interval.

| **L** | **U** | **Verdict** |
|---|---|---|
| Above zero | 10 points or more | Supported |
| Above zero | Below 10 points | Supported in direction; 10 points or more excluded |
| Zero or below | Below 10 points | Counts against a difference of 10 points or more; direction not shown |
| Zero or below | 10 points or more | Not yet known |
| The least evidence is not met | | Described |


| **Share rebounding: unheld, held** | **20 of each** | **40** | **80** | **160** |
|---|---|---|---|---|
| 10%, 10% | 3% | 4% | 4% | 4% |
| 30%, 30% | 7% | 4% | 4% | 3% |
| 30%, 10% | 30% | 44% | 68% | 94% |
| 50%, 10% | 72% | 91% | 100% | 100% |

# 3. Does the limit improve the forecast?

- **Against the dummy,** a version that distrusts every cut without reading the official account.
- **Statistic:** the chance that a block that collapses is ranked above one that does not, H9 less the dummy, on identical block-years. Being more cautious earns nothing by this measure. A tie counts one half. Only blocks with a known outcome and a score from both forecasts take part, in the comparison and in every resample of it (draft 4): ranked each on its own blocks, two scores that agree wherever both exist would seem to differ (`ranked_gain` in `src/secondary_rules.py`).
- **The score that is ranked (technical):** danger, which is less the median, over the draws, of the lowest projected margin above the site's floor, taken with the same draws for both. Example: a lowest margin of −2 feet scores 2, and one of +3 feet scores −3, so the first ranks higher. A draw with a gap in its path counts for nothing, and with fewer than half of the draws left there is no score. A block without a score or a known outcome takes no part. No other score replaces it.
- **A hidden flex account** that gives the same yes-or-no warning under every reading can still give different margins. Such cases are left out here and counted.
- **Supported:** the lower end of the interval is above zero. **Not yet known:** anything else. No verdict of failure is given, because the trials show that a real but moderate gain is often missed.
- **Least evidence:** ten sites that collapse among changing sites, and 20 occupied squares in every grid. Whole site histories are kept together.
- **What a gain means.** Limits can also mark risky ground. A gain shows that the limit carries information beyond the water record, and is no proof that divergence is the cause.
- **Shown beside it:** the scores of R7, R7L, the tracker, H9 and the dummy.

| **Unheld cuts that rebound** | **300 forecasts** | **1,000** | **3,000** |
|---|---|---|---|
| None | 4% | 6% | 5% |
| A quarter | 11% | 21% | 42% |
| Half | 22% | 41% | 79% |
| All | 46% | 86% | 100% |

The trials were run again on December 30 with ties counted one half, and no figure changed. They resample forecasts singly, so with real, clustered blocks the figures will be somewhat lower. They are run again with the registered code before stage 3.

# 4. Reading the two together

If only the first is supported, the relation between the official and operational accounts does tell lasting cuts from passing ones, and its use in forecasting stays not yet known. If the first counts against H9, a gain in the second is not credited to divergence.

# 5. Two versions

- **If past authorized quantities can be had:** every changing site with a known limit.
- **If they cannot:** only areas with dated public orders, where most cuts will be bound. If fewer than 20 unbound cuts remain, H9 is described.

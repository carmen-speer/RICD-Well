# RICD-Well: annex for the reciprocal comparison group

Draft 3, December 30, 2026. Replaces draft 2. New: every lost pair is counted, whatever their number, and squares are counted where pairs are. Not registered. It fixes the rules of the group before any outcome is read, and it never changes the headline. Where it is more exact than the design's section 5, it governs. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. The question and the prediction

Some blocks pump while their own level and their neighbours' levels hold steady. Does steadiness shared with neighbours last longer than steadiness beside neighbours that are falling?

**Prediction, registered before any outcome (ruled December 29).** Healthy wells in healthy groups are more likely to stay healthy than healthy wells in groups that mix healthy and unhealthy ones. Wells of one area are touched by many of the same variables, whoever pumps them, so a falling neighbour is *sometimes* an early warning of regional trouble. At other times the harm belongs to that well alone.

# 2. Who is in the group

- **Looks.** Five: January of 1998, 2003, 2008, 2013 and 2018. Each look classifies from the eight years up to it and is judged only on the years after it. (Technical. It widens the design's single early window, because an early warning can come in any year.)
- **Healthy.** The median slope of the nine Januaries up to the look, at least seven of them known, is no lower than −0.25 feet a year: a loss of at most 2 feet in eight years. A rising level is healthy.
- **Pumping.** Reported pumping is above zero in every known year of the eight, at least six of them known. Only its presence is read.
- **Neighbours.** Every other network well within 10 miles whose slope can be read, at least three of them. Sites with fewer are counted and left out.
- **Healthy group:** at least three quarters of the neighbours are healthy. **Mixed group:** fewer than that.
- **Never read for membership:** the tracker's coverage, resource debt or flags, the size of pumping, or any later year (ruled December 24).
- **Label.** Members are described as *compatible with reciprocity over the years read*, since water could still be drawn from beyond the neighbours observed.

# 3. The test

- **Like with like (directed December 29).** Pairs are formed only between blocks of the same use group: the same kind of use and, for irrigation, the same group of need, fixed from the first years on record (ruled December 29, `well_annex_groups_by_need.md`) and known by the look. Whether the area watered is on record is still to be confirmed.
- **Pairs (ruled December 29).** At one look and in one climate division, each healthy well in a healthy group is paired with each healthy well in a mixed group whose own slope lies within 0.05 feet a year of its own.
- **Later course.** The median slope of the Januaries from the year after the look to the ninth after it, at least five known, with slopes over the calendar years between them. The last January that each look may read is written down at registration. If the ninth is not final by then, the look uses those that are, and this is stated. In the trials the look of 2018 had eight. The January of the look is left out, so that one reading's error cannot enter both sides.
- **Statistic.** The share of pairs in which the well of the healthy group had the higher later slope, a tie counting one half, over all looks.
- **Interval.** Whole squares by the protocol's section 4.6, with a site's whole history kept together and pairs rebuilt in each resample.
- **Least evidence.** 20 distinct wells on each side among the pairs actually compared, three looks holding such pairs, and 20 squares in every grid that hold a well of such a pair. Below that the group is described and never tested.
- **Repeated looks** give more pairs, not more places or separate stretches of time. The interval keeps a well's whole history in one square, and the verdict speaks for these five dates. Shown beside it: each look given equal weight, each look left out in turn, and each climate division left out in turn.
- **Wells that leave the record (technical).** They are counted by side and look. Pairs are formed, and weighted, before any later year is read. Support needs the interval to stay above 0.5 with every lost pair counted against the prediction, however few they are (changed December 30; draft 2 asked it only above one pair in ten). If the wells still on record alone reach that line, the result is *supported among wells still on record*, and speaks for no others. Example with made-up figures: of 1,000 pairs, 500 favour each side, and 80 of the unfavourable ones vanish. The 920 left show 54%, with an interval above one half, and there is no effect. On invented aquifers without any link, with one pair in five lost in the way that most favours the prediction, survivors alone gave false support in 7 to 12% of worlds, and this rule in none. With 6% lost it was at most 2% either way. The price is power: with 6% of pairs lost at random and a true effect, the strict rule supported it in 28% of worlds and the wells still on record alone in 65% (`data/simulation/protocol_trials/reciprocal_ties_and_losses.txt`).

| **Verdict** | **When** |
|---|---|
| Supported | The least evidence is met, and the lower end of the interval is above 0.5 with every lost pair counted against the prediction |
| Supported among wells still on record | The same is true only without the lost pairs |
| Not yet known | Anything else |
| Described | The least evidence is not met |

**Why no verdict of failure.** The prediction says *sometimes*. Where 3 wells in 10 sank for reasons of their own, regional trouble was real and the test still saw it in only 15% of trials, and in 1 to 8% where most decline had other causes. A share clearly below one half is reported as opposite to the prediction, with this caution: where neighbours were unrelated, luck shared in the early years alone produced it in up to 50% of trials.

**Why pairs, and not the other blocks (ruled December 29).** The design compared the group with all other blocks. Most of those were already falling, and a well that has held steady for eight years is likelier to stay steady than one already sinking. On invented aquifers in which neighbours had no effect, that comparison still supported the hypothesis in 99% of trials. It is shown beside the test and decides nothing.

# 4. What support would mean

Three explanations fit a supported result: regional trouble that has not yet arrived, water drawn away by the neighbours, and places that are simply alike. The test does not tell them apart, and the wording is "compatible with". Two readings are shown beside it, without a verdict: the same test among pairs whose own pumping changed alike (within 10%), and whether the gap between the two kinds of well widens with the years.

# 5. Other readings of the group

- **The tracker's false alarms** among members, over forecasts whose outcome is known to be quiet, beside those of the mixed group and of R7L at the same forecasts. A forecast at the time of a look also reads the years that classified the well, so forecasts are listed by their year relative to the look, and those of the first five years after it are shown apart.
- **The three layers.** Where limits are known, the gap between limit and use, and whether the limit lies at or below the scientific advice, beside the mixed group. These wait on the records of H2 and H3.
- **How much is pumped,** by thirds of the network's depth of pumping. A well that barely pumps is steady for that reason alone.

# 6. Trials on invented aquifers

A thousand sites under the real rainfall of the five divisions; 100 worlds in each row.

| **World** | **Supported, one look** | **Supported, five looks** |
|---|---|---|
| Regional trouble is the main cause of decline | 45% | 74% |
| Water moves between neighbours | 29% | 87% |
| Regional trouble, and 3 wells in 10 sink for their own reasons | 5% | 15% |
| Trouble spreads, but most decline has other causes | 3 to 7% | 1 to 8% |
| The same trouble, with no link between neighbours | 0% | 0% |
| No link, neighbouring places alike | 0% | 0% |
| No link, neighbouring places very alike | 11% | 12% |

Run again on December 30 for a thousand sites with ties at one half, the least evidence applied and pairs formed within groups of need: 68 to 72% support where regional trouble was the main cause, and none in the two worlds without a link.

With 600 sites the first two rows are 44% and 66% at five looks. Records are complete in these trials and every site pumps. They are run again with the registered code before stage 3.

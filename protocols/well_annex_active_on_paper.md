# RICD-Well: annex for rights active on paper through sustained low use (H4)

Draft 4, December 30, 2026. Replaces draft 3. New, after the fifth technical review: each end of the interval of a share is drawn at 1.25% (section 4), and its assumptions are stated. Not registered. It fixes the rules of H4 before any outcome is read, and it never changes the headline. Where it is more exact than the design, it governs. Each rule is **ruled** or **technical**.

# 1. The question and the prediction

Where pumping has stayed very low for years, does the official record still list the water rights as active?

**Prediction (ruled December 18 for every sector expected to carry high entropy, and applied here).** A sizeable share of containers labelled open have collapsed in operation. The number given to it on December 29 is more than half.

**The unit classified is the management body,** never the aquifer or a farmer.

# 2. The two counts (ruled December 30)

Low use is not the same as an ended operation. A farm that switches to a crop needing 15% of the water falls below a quarter although it is running and its right is properly active. That error pushes the share toward the prediction, so a second count is added in which a farm still using some water cannot occur.

1. **Places with sustained low use.** The block's reported pumping stays below one quarter of its own earlier level for five years in a row (ruled December 29). Below one half for five years is shown beside it and decides nothing.
2. **Single rights without use.** An individual water right that pumped before and then reported zero for five years in a row.

| | **Catches** | **Misses or mistakes** |
|---|---|---|
| Places | Failing wells that still trickle | Takes a farm that chose to use little for one that is over |
| Rights | Rights nobody uses, whatever the crop | Failing wells that still trickle |

**Why the second count is by right and not by place.** One well still running keeps a whole place out of it, and too few places would qualify.

**Rights that share a well with one still in use** are left out of the second count and counted, since the zero may only show which right the water was reported under.

# 3. How each count is made (technical)

- **Earlier level of a place:** the mean of its five highest known years before the run began, from at least ten. It is fixed at the start of the run and does not move with later years. Read again each year, it would follow the falling use down: with early years of 100, 100, 100, 1 and 1 it is 60.4, and a year of 14 would raise the mark.
- **Which run counts:** the first.
- **Missing reports** are never read as no use. Five years in a row means five reported years. A figure below zero is no report.
- **Left out and counted apart:** rights retired, rested or enrolled under a dated conservation programme; shares moved to another point of diversion; rights in a flex account.
- **When the status is read (ruled December 29).** Five years after the five years are complete. Read at once, every right would still be active, even where officials act promptly. Nothing later is read. If only today's status can be had, cases with other delays are described and never put into the test.
- **A place is still active** if at least half of the rights active when the run began are still listed as active. Example: of six rights, three still listed make it active.
- **A status that is not known** is neither active nor ended. A place counts only if the answer is the same whichever way its unknown rights are read. Example: of six rights, two active, two ended and two unknown can come out either way, so the place is left out and counted. The share with all such places read as ended, and as active, is shown beside the result.
- **Pumping that comes back** in the second five years, a quarter or more at a place or any use of a single right, is a group of its own, reported by number. It says nothing about whether officials close a right that is no longer used. Cases whose later use is not fully reported are a second such group.
- **Two groups by law (ruled December 29).** The verdict comes from places where the law lets non-use count. Where it is excused automatically, as in areas closed to new rights (K.S.A. 82a-718(e)), rights stay active whatever officials do and the test cannot fail. Those are described apart, as a record so built that it cannot show collapse.

# 4. What the shares mean (ruled December 29 and 30)

| **Share still active** | **Compatible with** |
|---|---|
| More than half | High entropy |
| A quarter to a half | Medium entropy |
| Below a quarter | The low-entropy baseline |

The least evidence is judged first, for each count. If either lacks it, the whole is described, and the other count is reported by itself.

| **Verdict** | **When** |
|---|---|
| Supported | Both intervals lie wholly above one half |
| Counts against | Either interval lies wholly below one half |
| Not yet known | Anything else |
| Described | Either count lacks the least evidence |

- **Naming a band (technical).** For each count, a band is named only if the whole 95% interval lies inside it. Otherwise every band it touches is named: 0.20 to 0.70 touches all three.
- **The interval (technical).** Resampling whole squares gives an interval of no width when every case agrees, and held the true share in only 76 to 92% of trials with ten squares. In its place stands the interval for a share, taken for a number of independent cases and widened for the few squares. That number is what the scatter between squares shows, and never more than the sizes of the squares allow: n² / Σn², with n the cases of each square (changed December 30). Example: one square with 100 cases and 19 squares with one each are worth 1.4 cases, however little they scatter. Without that ceiling the large square pulls the share to itself, and a true share of one half was called a majority in 47% of made-up worlds; now in none. The interval is approximate. The fifth review found a world the first search had missed, in which a few large squares are left to chance while the small ones are settled, some always yes and some never: with each end drawn at 2.5%, a true half passed as a majority in 4.05% of draws there, and in up to 4.8% in the worst world our own search then found. Each end is therefore drawn at 1.25%. The worst world found under this rule gives 2.2% (`data/simulation/protocol_trials/unequal_units.txt`). The search is wide but no proof. The squares are taken as independent of one another; if all followed one and the same decision, twenty could agree by chance, which is why blocks settled by one decision count as one unit. It held the truth in 99 to 100% of trials with 10 to 80 squares (`data/simulation/protocol_trials/share_intervals.txt`; `share_interval` in `src/secondary_rules.py`). It is taken on the four grids of the protocol's section 4.6, and the widest ends count.
- **Its price.** Fewer verdicts. With 40 squares of about two cases, a true share of 70% is called a majority in 42% of trials (57% under draft 3), and one of 80% in 90% (94%). A bound that holds under any assumption was tried as well; it finds the first in 17%.
- **One decision for many places.** Places or rights whose status was settled by the same decision count as one unit, wherever they lie.
- **Least evidence:** for each count, 20 cases in 20 units on every grid, as in the protocol. Draft 1 asked for 10 squares.
- **What the counts show.** They measure whether rights stay listed after years of very low use, and after years of reported zero use. Neither proves that an operation has ended. Example with made-up figures: a farm that lawfully holds a spare right for a dry year reports zero for ten years, and its right is properly active. Where dated records tell reserve use, lawful rest or a confirmed ending apart, the shares are also shown for confirmed endings alone, without a verdict.
- **One reading among several.** The regime is read from all registered hypotheses together by the interpretation key. No single share classifies a management body, and the wording is "compatible with".

# 5. Trials on invented places

Three hundred blocks of six rights, 120 worlds in each row (`data/simulation/protocol_trials/low_use_two_counts.txt`).

| **Behind the low use** | **Officials end an unused right** | **Supported by places alone** | **Supported by both counts** | **Counts against** |
|---|---|---|---|---|
| Farms that stopped or failed | Never | 100% | 100% | 0% |
| The same | 1 in 10 a year | 100% | 1% | 0% |
| The same | 1 in 4 a year | 0% | 0% | 100% |
| Mostly farms that changed crops | Never | 100% | 100% | 0% |
| The same | 1 in 4 a year | 100% | 0% | 85% |
| The same | 1 in 2 a year | 100% | 0% | 100% |

In the second row 59% of the single rights are still active, too close to one half for a verdict with this many squares. The last two rows are the reason for the ruling: officials acted, and the first count alone would have said they had not. With 120 blocks, about 1 world in 4 of the crop rows falls short of the least evidence.

Why a quarter, and five years:

| **Invented blocks marked, %** | **Below a quarter, 2 years** | **Below a quarter, 5 years** | **Below half, 5 years** |
|---|---|---|---|
| Steady | 0 | 0 | 0 |
| Cut by 20 to 40%, by choice | 0 | 0 | 16 |
| Rested 2 to 4 years | 100 | 0 | 3 |
| Half lost | 9 | 0 | 86 |
| Failing slowly | 100 | 96 | 100 |
| Stopped | 100 | 100 | 100 |

Five successive years without use is also when Kansas law first allows a right to be declared abandoned (K.S.A. 82a-718), so officials then have a reason to act.

# 6. What the records must show

| **Need** | **Standing on December 30** |
|---|---|
| Pumping for each right and year | Expected |
| Status of each right | Categories documented; whether each change is dated is unknown (kind 1) |
| A zero told apart from a missing report | Unknown (kind 1). Both counts rest on it; if they cannot be told apart, H4 is not run |
| Which rights share a well | Expected from the points of diversion; to confirm |
| Rights retired or rested, by date | Not found (kind 1) |
| Dates of closure to new rights | To request |

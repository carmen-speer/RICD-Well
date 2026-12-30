# RICD-Well: annex for grouping sites by need

Draft 2, December 29, 2026. Adds what happens when a group's floor is not supported (section 3a) and the figures of the simulation with groups (section 4a). Not registered. It changes the main test: whose full job is lost when a site is counted as collapsed. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. Why

Collapse means losing the ability to do the full job, at whatever level that happens for the individual container (ruled December 27). The design holds every site to one job, a full circle of 125 acres at 590 gallons a minute. A well that waters 60 acres and still does so would be counted as collapsed.

# 2. The rule (ruled December 29)

- **Sites are grouped by need.** Irrigation sites are grouped by the area they water, and each group has its own standard and floor.
- **Need is fixed from the first years on record and never lowered.** A farmer whose failing well forces him from 125 acres to 60 has lost the full job. Reading the need again each year would move the goalpost down with the well.
- **Towns, livestock and industry** form separate groups. They are reported beside the main result, unless a sound standard can be set for them.

# 3. The standard and the floor (technical)

- **Standard:** Y(a) = 590 · a / 125 gallons a minute for a acres, the same rate for each acre as the ruled standard. A block served by several wells is judged by the acres of each well, the block's acres divided by its wells in the first years.
- **First years:** the first five years from 1990 on in which the site has any entry of its area. Of these, the first three with some land watered are used, and the largest area counts. A year that watered nothing shows no need. The block's area is divided by its wells year by year, before the largest is taken. No later year is read, so the need is known before any forecast rests on it. A site without a need by this rule is unscored and counted.
- **Groups:** up to 90 acres, 90 to 180, and above 180, judged at 60, 125 and 250 acres. An area of exactly 90 or 180 acres belongs to the smaller group. The limits are open for review.
- **Floor of each group:** the design's method, with Y(a) in place of 590, on the same drillers' wells. No record is split, because a yield can be held against any standard. Individual floors take Y(a) in the same way.
- **Everything else** in the main test stands. Sites of all irrigation groups are scored together, each against its own floor. The ten collapses are counted over all groups.

# 3a. When a group's floor is not supported

The gates of the design's ruling 2 apply to each group. On made-up wells the two smaller groups always passed. The group above 180 acres never did where 15% of the drillers' wells were built for so large a need, and passed in 8 to 96% of sets where 30% were (`data/simulation/protocol_trials/need_group_floor_support.txt`). The usual reason is the first gate: few farmers install a well of 1,180 gallons a minute, so fewer than 20 in 100 reach that standard even over thick aquifer.

1. **First, a second source (technical).** If the State records the acres of each right, drillers' reports that carry a right's number are linked to it, and the floor is found from the wells built for that group alone, with the same gates. This is tried only for a group whose first floor is not supported, and is fixed before any yield is read.
2. **If the floor is still not supported (ruled December 29),** sites above 180 acres are left out of the headline, and their number is reported with the reason. Collapse has to mean the same thing, on a floor that can be trusted, at every site that decides the verdict.
3. **Beside the result (ruled December 29),** those sites are scored on a calculated floor. It is labelled as calculated and never changes the verdict.
4. **If the floor passes the gates,** the sites stay in the headline and none of this applies.

**The calculated floor (technical).** A curve H(a) = c·a^β is drawn through the floors of the two smaller groups:

> β = ln(H₁₂₅/H₆₀) / ln(125/60), and H₂₅₀ = H₁₂₅·2^β.

Example with made-up figures: floors of 35 and 50 feet give β = 0.49 and a calculated floor of 70 feet. If H₆₀ is not below H₁₂₅, there is no calculated floor. Its interval comes from resampling whole townships, both floors from the same draw. On made-up wells it averaged 73 feet where the truth was 71, and its interval held the truth in 93% of 30 sets.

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

# 5. What the records must show

The kinds of use are documented. Whether the acres watered are recorded for each well and year could not be confirmed on a public page (December 29; kind 1), and Kansas is to be asked. If they are not, another measure of need comes back for ruling.

**In the secondary tests,** wells are compared only within the same group of need.

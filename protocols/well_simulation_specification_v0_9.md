# RICD-Well: simulation specification, version 0.9

Version 0.9, December 29, 2026. Repeats the simulation of version 0.8 on new invented aquifers, with sites grouped by need. Version 0.8 stands with its results. No Kansas record is read. The decisions in section 4 were written before this run.

**What changes (ruled December 29).** Each site is held to the floor of its own group of need (`well_annex_groups_by_need.md`). The tracker, both trend rivals, the risk set and the outcome all read that floor.

# 1. Questions

- **F1.** How large may the error of filled-in pumping reports be before filling in costs false alarms or missed collapses?
- **F2.** With sites grouped by need, does the tracker still score above both trend rivals?
- **F3.** How often would a set of sites like the one planned for Kansas give a win?

# 2. The records

As in version 0.8, section 2, with these additions.

| Group | Judged at | Share of sites | Floor, for illustration |
|---|---|---|---|
| Up to 90 acres | 60 acres | 20% | 20.8 feet |
| 90 to 180 acres | 125 acres | 65% | 30 feet |
| Above 180 acres | 250 acres | 15% | 42.4 feet |

- **Floors.** The middle group keeps the 30 feet of the earlier versions. The others follow from a yield that grows with the square of the soaked depth, so the floor grows with the square root of the acres. These figures are invented; the real floors are measured.
- **Shares** are those of the trials in the annex.
- **Need is drawn apart from the ground.** A site's starting level does not depend on its need, so a large user may start close to its floor, or below it, and is then outside the risk set.
- **Failing wells** (A18) lose pumping below 1.2 times their own floor, and sites that drop out (A14) do so more often at or below their own floor.

# 3. Runs

All aquifers are new: repeats 300 onward, where earlier runs used 0 to 239. F1, F2 and F3 are otherwise those of version 0.8. F2 is also reported for each group, and for all sites outside the largest group. F3 is repeated without the largest group, because the design's own gates may leave that group without a supported floor (`data/simulation/protocol_trials/need_group_floor_support.txt`).

# 4. Decisions, fixed before the first run

- **F1.** The limit is found by the rule of version 0.8. The registered limit becomes the lower of the new figure and the present 38%. If no case qualifies, nothing is filled in.
- **F2.** Reported whatever it shows. If the tracker does not score above both rivals pooled over all worlds, registration waits and the reason is sought. The figures for single groups are reported and do not decide.
- **F3, the go-ahead.** The rule of version 0.8: the table of version 0.6 stands if the chance of scoring above both rivals is at least 80% at 1,000 sites and 80 collapses. If not, the requirement at 1,000 sites rises to the smaller of 160 and 320 that reaches it. If neither does, registration waits. The requirement is never lowered on this result.
- **With or without the largest group.** Both sets are reported. The one that decides is the one that matches the ruling on sites whose group has no supported floor. That ruling is made before these results are read.

# 5. Details the code fixes (technical, for the second reviewer)

- The first years of a site are the first five from 1990 on in which it has any entry of the area watered. Of these, the first three with some land watered are used, and the largest counts. A year that watered nothing shows no need. Later years are never used, so a need is known before the first forecast that rests on it.
- The area of a block is divided by its wells year by year, before the largest is taken.
- An area of exactly 90 or 180 acres belongs to the smaller group.
- The floor of each group is found on all the drillers' wells, against that group's standard, with the gates of the design applied to each group. The secondary standard is half the job of each group.

# 6. Code

`src/final_rules.py` and `src/measured_floor.py`, Python 3 with numpy, on the functions of `src/well_model.py` and `src/well_worlds.py`. `src/need_groups_checks.py` holds the checks and the known errors, each of which must be caught. The run starts only if they pass.

# 7. Added after the run

**Results and ruling (December 29).** The ruling was made before the results were read: sites above 180 acres are left out of the headline if their floor is not supported. Both sets reached 80% at 80 collapses (86% with the largest group, 83% without it), so the go-ahead table stands. The limit F1 came to 40%, and 38% stays.

# Well

*Well* (n.): a shaft sunk to reach water underground. (adj.): in good health.

## What this repository is

Well is a tracker of collapse risk in groundwater, built on the theory Recursive Information-Container Dynamics (RICD). It starts with the High Plains aquifer in Kansas, where water levels are measured by tape every January and each water right's pumping is reported every year.

Well carries RICD's main prediction test: can the theory's point of no return foresee, up to five years ahead, which parts of the aquifer will run too low for their wells to do their full job? Behind it lies a second question: what separates the wells that survive a drought from the wells that do not?

## Results so far

**In the full simulation, the tracker foresaw collapse better than both of its rivals.** It caught 86 of every 100 collapses within the next five years and raised a false alarm in 2 of every 100 quiet cases. The aquifers were invented, so that the right answer was known in every one.

| Forecaster | Collapses caught | False alarms | Score (caught minus false alarms) |
|---|---|---|---|
| **Tracker** | **86%** | **2%** | **0.84** |
| Straight line: the water keeps falling by the same number of feet | 83% | 3% | 0.80 |
| Percentage trend: the water keeps falling by the same percentage | 75% | 2% | 0.73 |

- **It led across very different aquifers.** It scored above the percentage trend in all 25 kinds and above the straight line in 23.
- **It held up under harder conditions.** Pooled over all kinds, it led both rivals in each of 13 settings, including noisier levels, stronger swings in rainfall and poorer knowledge of the ground.
- **It holds up when records have gaps.** With missing pumping reports, missing Januaries, late starts and few early drilling logs, on new invented aquifers, the tracker scored 0.84, the straight line 0.81 and the percentage trend 0.74.
- **It leads for small, usual and large wells alike.** With each well judged by its own full job, on new aquifers with gaps in the records, the tracker scored 0.83, the straight line 0.81 and the percentage trend 0.73, and it led in all three groups of need ([results](data/simulation/final_rules_v0_9.json)).
- **It led most where good luck hides a problem.** When extra water flowed in for a few years and then stopped, the tracker scored 0.84 and the straight line 0.68. A trend sees the level holding. The tracker also sees how much is being pumped.
- **The straight line led in two kinds:** where inflow drops for good, and where a growing share of pumping goes unreported.

**What this means.** Weighing what is taken against what flows back gives a truer warning than following the water level alone. The Kansas test asks whether that holds in a real aquifer.

Output: [`data/simulation/`](data/simulation/). Earlier, smaller trials: [`reports/first_simulation_trials.md`](reports/first_simulation_trials.md).

## Where the project stands

**Status (January 1, 2027):** every hypothesis has its rules, written before any outcome is read. The registration protocol is in its eleventh draft, which holds the repairs of six technical reviews ([`protocols/well_registration_protocol_draft_11.md`](protocols/well_registration_protocol_draft_11.md)). A seventh review has arrived, and its findings go into the twelfth. No water level, pumping amount or well yield has been seen by anyone deciding the design.

- **Design:** the 27th draft, with the reason for every choice ([`protocols/well_design_draft_27.md`](protocols/well_design_draft_27.md)).
- **Rules tested before use:** the ways of choosing the size of a site, of handling missing reports and of measuring error were tried on made-up wells first ([`data/simulation/protocol_trials/`](data/simulation/protocol_trials/)).
- **Settings from measurement:** the scripts that turn real measurements into the test's settings are written, and they find the true answers on made-up files ([`src/calibration.py`](src/calibration.py)). Each correction from the third, fourth and fifth reviews has a check that fails when the old error is put back ([`src/floor_repairs_checks.py`](src/floor_repairs_checks.py), [`src/secondary_rules_checks.py`](src/secondary_rules_checks.py)).
- **The scoring script:** it runs from water rights and January levels to a verdict, and is tried on made-up places where the theory holds and where it does not ([`src/scoring.py`](src/scoring.py)). Counting and scoring are sealed off from each other, so the counts are fixed before any score is seen. Each correction from the fifth review has a check that fails when the old error is put back ([`src/scoring_checks.py`](src/scoring_checks.py)).
- **Two checks of pumping corrections:** the state sometimes corrects a pumping report years later. The tracker must keep its lead when the corrections are undone, and again when any lean of the corrections toward the future is turned round. On 57 made-up places where the theory holds and the tracker led, the two checks together agreed with the true first reports at 53, and they caught 45 of 46 leads that a hint had handed to the tracker ([results](data/simulation/protocol_trials/corrections_two_checks.txt)).
- **Built since the last draft:** each of these is tried on made-up places first, and the last three are reported beside the verdict.
  - The inputs, settings and code behind a verdict are held under one seal, so that the counts and the scores are known to come from the same ones ([`src/scoring.py`](src/scoring.py)).
  - The amount of water each kind of ground releases is drawn once for all sites that hold it, since an error in the published table would reach every one of them ([`src/materials.py`](src/materials.py)).
  - The reports beside the verdict show where the tracker leads and by how much: by drought, by period, by group of need and with one rule changed at a time ([`src/beside.py`](src/beside.py)).
  - A climate run lets inflow and pumping follow the rainfall of each division ([`src/climate.py`](src/climate.py)).
  - A satellite check compares reported pumping with the land seen to be irrigated, and finds sites whose reports drift away from their neighbours' ([`src/watered_land.py`](src/watered_land.py)).
- **The measurement error of each January:** every water level carries the error of its own accuracy grade, so a rough reading weighs less than a careful one.
- **What counts as collapse:** a site has collapsed when its water stays, two Januaries in a row, at or below the depth its well needs to do its full job. For the usual Kansas well, that job is to water a full circle of about 125 acres. The script that measures this depth from drillers' reports, for each group of need, is built and tested on made-up wells ([`src/measured_floor.py`](src/measured_floor.py)). Every floor is confirmed by townships that had no part in choosing it.
- **Wells judged by their own job:** wells are grouped by how much water they need, fixed from their first years on record, so a well that waters 60 acres is judged by 60 acres and one that waters 125 by 125. On made-up farms of three sizes, this cut the errors for small wells from 13% to 4% and for large ones from 20% to 10%. On farms of every size it cut the errors overall from 10% to 7% ([`protocols/well_annex_groups_by_need.md`](protocols/well_annex_groups_by_need.md)).
- **How much evidence is needed:** about 80 collapses from at least 20 separate events, across about 1,000 sites. That gives at least an 80% chance of scoring above the stronger rival, with the tracker's lead set cautiously below the one the simulation found, and about a 1 in 6 chance that the lead also clears its margin of error ([specification](protocols/well_simulation_specification_v0_6.md)).
- **The records:** the network has 1,386 wells, and 1,128 of them have ten or more winters in a row.
- **Droughts:** found from rainfall alone, by a rule fixed before any figure was read ([`data/rainfall/`](data/rainfall/)).
- **Drought survival:** the rules for asking what separates the wells that survive a drought are in their third draft, tried on made-up wells where the hypothesis is true and where it is false ([`protocols/well_annex_drought_survival.md`](protocols/well_annex_drought_survival.md)).
- **The other hypotheses:** each asks a question by rules of its own. All but the description of scientific advice were tried on made-up wells first, in worlds where the idea is true and worlds where it is false, and sharpened wherever a false idea could have slipped through:
  - do healthy wells among healthy neighbours stay healthy longer than healthy wells in mixed company? ([rules](protocols/well_annex_reciprocal_group.md))
  - does the legal limit respond when a site loses water ([rules](protocols/well_annex_limit_response.md)), and does the response weaken near the floor ([rules](protocols/well_annex_near_the_floor.md))?
  - do rights stay active on paper through years of very low use? Places and single rights are counted apart. ([rules](protocols/well_annex_active_on_paper.md))
  - does pumping fall more under tight limits than under loose ones, and end up near them ([rules](protocols/well_annex_binding_limits.md)), and does a limit tell a lasting cut from a passing one ([rules](protocols/well_annex_lasting_cuts.md))?
  - how do legal limits compare with the scientific advice? This one is described, from the few dated editions there are. ([rules](protocols/well_annex_advice_and_limits.md))
  - do forecasts frozen before the new limits of 2028 come true by 2033, in the areas with new limits and across the whole Kansas aquifer? ([rules](protocols/well_annex_forward_test.md))

**What runs next:** the repairs of the seventh review go into the scripts and the protocol, and the trials they touch are repeated; the two checks of corrections and the check of the bedrock map are run at full size on made-up places; the protocol is registered; then a script measures the floor and the other settings the rules call for; then the sites, collapses and separate events are counted; then the forecasts are scored, once.

## How Well relates to RICD

RICD is a theory. It explains how any system holds together and how it falls apart.

A collapse-causal tracker (C-CT) is a measuring tool built from that theory. It compares three readings: what a system says about itself, what it actually does, and what its messengers report. When those readings drift apart, the system is closing. A closed system has stopped correcting itself from feedback. It then runs up resource debt and slides toward its point of no return.

Well is that same tool, used on an aquifer:

- **What the system says about itself** is the amount of water each right allows, and the limits set by local orders.
- **What it actually does** is the water pumped and the level measured each January.
- **What its messengers report** is the advice of state scientists, the positions of local groundwater boards and the pumpers' own conservation plans.

**Resource debt** builds when more water is pumped than flows back in. **The point of no return** comes when that resource debt has used up the water above the floor, the level below which a well can no longer do its full job.

**An anchor** is outside help that holds a system up while it recovers, such as a payment that lets a farmer rest a field through a drought. When an anchor holds a weakened system upright, the tracker's collapse reading shows as distress.

## Related trackers

- [Tell](https://github.com/carmen-speer/RICD-Tell): the C-CT on U.S. colleges.
- [Sound](https://github.com/carmen-speer/RICD-Sound): the C-CT on fish stocks, paused while Well is built. The [general computation](https://github.com/carmen-speer/RICD-Sound/blob/main/protocols/c_ct_computation_specification_v0_3.md) both use is kept there.
- Trust: the C-CT on nonprofits, not yet built.

The theory has its own repository: [Recursive Information-Container Dynamics](https://github.com/carmen-speer/Recursive-Information-Container-Dynamics).

## What is in each folder

| Folder or file | What it holds |
|---|---|
| `protocols/` | The registration protocol, the design, the rules of each hypothesis (`well_annex_...`), the simulation specification and the code notes |
| `reports/` | Results, in plain language |
| `data/simulation/` | Output of the full simulation, the code checks, the first trials and the trials of each rule |
| `data/rainfall/` | The rainfall record and the droughts found in it |
| `data/drillers_reports/` | The layout and fingerprints of the state's drillers' files, without any measurement |
| `data/specific_yield_by_material.csv` | How much water each kind of ground releases, with its source |
| `src/` | The simulation code, the floor scripts, the rules of the other hypotheses as code, the drought script, their checks, the first trials and the trials of each rule |
| `exposure_record.md` | Who has seen what, before registration |
| `CLAUDE.md` | The blindness rules every AI session follows |

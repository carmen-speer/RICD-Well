# Well

*Well* (n.): a shaft sunk to reach water underground. (adj.): in good health.

## What this repository is

Well is a tracker of collapse risk in groundwater, built on the theory Recursive Information-Container Dynamics (RICD). It starts with the High Plains aquifer in Kansas, where water levels are measured by tape every January and each water right's pumping is reported every year.

Well carries RICD's main prediction test: can the theory's point of no return foresee, up to five years ahead, which parts of the aquifer will run too low to water a full field? Behind it lies a second question: what separates the wells that survive a drought from the wells that do not?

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
- **It led most where good luck hides a problem.** When extra water flowed in for a few years and then stopped, the tracker scored 0.84 and the straight line 0.68. A trend sees the level holding. The tracker also sees how much is being pumped.
- **The straight line led in two kinds:** where inflow drops for good, and where a growing share of pumping goes unreported.

**What this means.** Weighing what is taken against what flows back gives a truer warning than following the water level alone. The Kansas test asks whether that holds in a real aquifer.

Output: [`data/simulation/`](data/simulation/). Earlier, smaller trials: [`reports/first_simulation_trials.md`](reports/first_simulation_trials.md).

## Where the project stands

**Status (December 29, 2026):** the design and the simulation are done, and the registration protocol, which fixes every rule before any outcome is read, is in its fifth draft after two technical reviews and a last simulation ([`protocols/well_registration_protocol_draft_5.md`](protocols/well_registration_protocol_draft_5.md)). No water level, pumping amount or well yield has been seen by anyone deciding the design.

- **Design:** the 23rd draft, with the reason for every choice ([`protocols/well_design_draft_23.md`](protocols/well_design_draft_23.md)).
- **Rules tested before use:** the ways of choosing the size of a site, of handling missing reports and of measuring error were tried on made-up wells first ([`data/simulation/protocol_trials/`](data/simulation/protocol_trials/)).
- **Settings from measurement:** the scripts that turn real measurements into the test's settings are written, and they find the true answers on made-up files ([`src/calibration.py`](src/calibration.py)).
- **What counts as collapse:** a site has collapsed when its water stays, two Januaries in a row, at or below the depth a well needs to water a full circle of crops. The script that measures that depth from drillers' reports is built and tested on made-up wells.
- **How much evidence is needed:** about 80 collapses from at least 20 separate events, across about 1,000 sites. That gives at least an 80% chance of scoring above the stronger rival, with the tracker's lead set cautiously below the one the simulation found, and about a 1 in 6 chance that the lead also clears its margin of error ([specification](protocols/well_simulation_specification_v0_6.md)).
- **The records:** the network has 1,386 wells, and 1,128 of them have ten or more winters in a row.
- **Droughts:** found from rainfall alone, by a rule fixed before any figure was read ([`data/rainfall/`](data/rainfall/)).
- **Drought survival:** the rules for asking what separates the wells that survive a drought are in their third draft, tried on made-up wells where the hypothesis is true and where it is false ([`protocols/well_annex_drought_survival.md`](protocols/well_annex_drought_survival.md)).

**What runs next:** the protocol is registered; then a script measures the floor and the other settings the rules call for; then the sites, collapses and separate events are counted; then the forecasts are scored, once.

## How Well relates to RICD

RICD is a theory. It explains how any system holds together and how it falls apart.

A collapse-causal tracker (C-CT) is a measuring tool built from that theory. It compares three readings: what a system says about itself, what it actually does, and what its messengers report. When those readings drift apart, the system is closing. A closed system has stopped correcting itself from feedback. It then runs up resource debt and slides toward its point of no return.

Well is that same tool, used on an aquifer:

- **What the system says about itself** is the amount of water each right allows, and the limits set by local orders.
- **What it actually does** is the water pumped and the level measured each January.
- **What its messengers report** is the advice of state scientists, the positions of local groundwater boards and the pumpers' own conservation plans.

**Resource debt** builds when more water is pumped than flows back in. **The point of no return** comes when that resource debt has used up the water above the floor, the level below which a well can no longer water a full circle of crops.

**An anchor** is outside help that holds a system up while it recovers, such as a payment that lets a farmer rest a field through a drought. When an anchor holds a weakened system upright, the tracker's collapse reading shows as distress.

## Related trackers

- [Tell](https://github.com/carmen-speer/RICD-Tell): the C-CT on U.S. colleges.
- [Sound](https://github.com/carmen-speer/RICD-Sound): the C-CT on fish stocks, paused while Well is built. The [general computation](https://github.com/carmen-speer/RICD-Sound/blob/main/protocols/c_ct_computation_specification_v0_3.md) both use is kept there.
- Trust: the C-CT on nonprofits, not yet built.

The theory has its own repository: [Recursive Information-Container Dynamics](https://github.com/carmen-speer/Recursive-Information-Container-Dynamics).

## What is in each folder

| Folder or file | What it holds |
|---|---|
| `protocols/` | The registration protocol, the design, the simulation specification and the code notes |
| `reports/` | Results, in plain language |
| `data/simulation/` | Output of the full simulation, the code checks and the first trials |
| `data/rainfall/` | The rainfall record and the droughts found in it |
| `data/drillers_reports/` | The layout and fingerprints of the state's drillers' files, without any measurement |
| `data/specific_yield_by_material.csv` | How much water each kind of ground releases, with its source |
| `src/` | The simulation code, the floor scripts, the drought script, their checks and the first trials |
| `exposure_record.md` | Who has seen what, before registration |
| `CLAUDE.md` | The blindness rules every AI session follows |

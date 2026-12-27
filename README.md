# Well

*Well* (n.): a shaft sunk to reach water hidden underground. (adj.): in good health.

## What this repository is

Well is a tracker of collapse risk in groundwater, built on the theory Recursive Information-Container Dynamics (RICD). It starts with the High Plains aquifer in Kansas, where water levels are measured by tape every January and each water right's pumping is reported every year.

Well carries RICD's main prediction test: using only what was known at the time, can the theory's point of no return foresee which parts of the aquifer will run too low to pump within five years?

**Status (December 24, 2026):** design stage. No well data has been read. Done so far:

- **Design:** the container, the floor, what counts as collapse, how renewal is read, the messengers and the comparison tests are set out in [`protocols/well_design_draft_19.md`](protocols/well_design_draft_19.md).
- **Blind checks of the records:** how Kansas organizes its water levels, pumping reports and drillers' reports, read for structure alone.
- **First trials on invented aquifers:** the tracker scored above both trend rivals, 0.83 against 0.80 for a straight line and 0.73 for a percentage trend, and led in 11 of 12 kinds of aquifer. These trials are exploratory and shaped the design ([`reports/first_simulation_trials.md`](reports/first_simulation_trials.md)).
- **Droughts:** found from rainfall alone, by a rule fixed before any figure was read ([`data/rainfall/`](data/rainfall/)).

**What runs next:** the measured floor, from drillers' reports, now that a check of the state's files has counted 6,942 irrigation wells whose logs show the aquifer's full thickness ([`data/drillers_reports/`](data/drillers_reports/)); then the counts of sites, collapses and separate events, set against the requirement the simulation gives ([specification](protocols/well_simulation_specification_v0_6.md), [results](data/simulation/)); then the registration protocol; then the data.

## How Well relates to RICD

RICD is a theory. It explains how any system holds together and how it falls apart.

A collapse-causal tracker (C-CT) is a measuring tool built from that theory. It compares three readings: what a system says about itself, what it actually does, and what its messengers report. When those readings drift apart, the system is closing. A closed system has stopped correcting itself from feedback. It then runs up resource debt and slides toward its point of no return.

Well is that same tool, used on an aquifer:

- **What the system says about itself** is the amount of water each right allows, and the limits set by local orders.
- **What it actually does** is the water pumped and the level measured each January.
- **What its messengers report** is the advice of state scientists, the positions of local groundwater boards and the pumpers' own conservation plans.

**Resource debt** builds when more water is pumped than flows back in. **The point of no return** comes when that resource debt has used up the water above the floor, the level at which large wells give out.

**An anchor** is outside help that holds a system up while it recovers, such as a payment that lets a farmer rest a field through a drought. When an anchor holds a weakened system upright, the tracker's collapse reading shows as distress.

## Related trackers

- [Tell](https://github.com/carmen-speer/RICD-Tell): the C-CT on U.S. colleges.
- [Sound](https://github.com/carmen-speer/RICD-Sound): the C-CT on fish stocks, paused while Well is built. The [general computation](https://github.com/carmen-speer/RICD-Sound/blob/main/protocols/c_ct_computation_specification_v0_3.md) both use is kept there.
- Trust: the C-CT on nonprofits, not yet built.

The theory has its own repository: [Recursive Information-Container Dynamics](https://github.com/carmen-speer/Recursive-Information-Container-Dynamics).

## What is in each folder

| Folder or file | What it holds |
|---|---|
| `protocols/` | The design, the simulation specification and the code notes |
| `reports/` | Results, in plain language |
| `data/simulation/` | Output of the code checks and first trials |
| `data/rainfall/` | The rainfall record and the droughts found in it |
| `src/` | The simulation code, its checks, the drought script and the first trials |
| `exposure_record.md` | Who has seen what, before registration |
| `CLAUDE.md` | The blindness rules every AI session follows |

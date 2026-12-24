# Instructions for any Claude session working on RICD-Well

Read this before touching any file in this repository.

## Blindness to measurement values (hard rule)

Well's tests are registered before any outcome is looked up, so the people and agents who make design decisions (container, floor, eligibility, thresholds, sources, channels) must not see a water level, saturated thickness, pumping amount, authorized quantity, allocation or yield for any well, right or area.

1. **No web search for source checks.** Never use a search engine to check a well, a water right, a management area or any other source for this repository. Why: results return raw snippets that cannot be filtered, and a search during Sound's design exposed values for 11 stocks mid-review.
2. **Page fetches only, through a separate agent.** The agent is told to return structure alone (fields, dates, rules, arrangements), in a fixed format, under a hard page cap, with no data query and no terms page accepted. Why: even a careful fetch can leak a number through a summary, and the decision-maker has to stay blind.
3. **Exposure excludes the reviewer.** Anyone, human or AI, who sees a value for a well, right or area is excluded from design decisions on it until independent adjudication. Every exposure is entered in `exposure_record.md` (page, kind of value, geographic level; never the value) and never deleted. Why: a decision made after exposure cannot be presented as blind.
4. **Metadata only for screening.** Labels, years, counts and presence flags. Counts are produced by scripts that never print a measured value.
5. **Calibration exception.** Before registration a script may read measurement values only when its outputs are pooled statistics, it reads no outcome data, and no person or agent sees a unit-level value. Every such run is listed in the design. Planned: the measured floor from drillers' reports, the distance over which wells move together, and the size of pumping corrections. Why: a threshold drawn from the domain's own records is more accurate than a round number, and declaring the exception first keeps it open to inspection.
6. **Replies from agencies** are passed unopened to a separate agent, which extracts the structural answer.
7. **Personal details.** Well owners' names in drillers' reports are dropped on reading and never committed.

Rainfall is open: it is read at climate-division level to define droughts before any well is looked at.

## Data limitations

Every data gap is classified as one of three kinds, carried beside its reason code: (1) reported, but not through the channel used; (2) not reported when it should be, accidentally or deliberately; (3) impossible to measure. Never force a channel to work where the data does not support it; report plainly which kind is responsible. Why: the three kinds look identical in the mathematics but have different remedies.

## Changes to this repository

Confirm the specific plan before any edit to a public file (README, design, protocols). Never wait on a running workflow with sleep, polling or timers; schedule checks instead. Why: waiting blocks the conversation and spends paid usage.

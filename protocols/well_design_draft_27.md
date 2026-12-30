# RICD-Well: design, Kansas High Plains aquifer

Draft 27, December 30, 2026. Replaces draft 26. Changes after the fourth technical review: a floor is confirmed by townships that had no part in choosing it (ruling 2), and what would count against H7 and H9 (section 5). The registration protocol (`well_registration_protocol_draft_9.md`) makes these rules exact and governs where it is more precise. Includes the December 24 rulings, the blind check of the Kansas records and two technical reviews folded in. Maps Kansas groundwater onto the general C-CT computation specification v0.3. Nothing here is registered, and no unit-level value was read in writing it.

# 1. What Well tests

Throughout, resource debt means water pumped beyond net inflow. No channel measures money; crop prices and support payments appear only as competing explanations and recorded anchors.

Well is the groundwater adapter of the general collapse tracker (the C-CT). It is the same C-CT as Tell and Sound, applied to an aquifer: it reads the container’s official, operational and meta layers, the resource debt the container accumulates, and the point past which its margin is exhausted. Well carries the C-CT’s main prediction test, because Kansas measures the reserve directly each January with a tape and a date, where fisheries only model theirs.

**Headline question.** Using only information available at each prediction year, does the point-of-no-return reading foresee the collapse of a stretch of aquifer within five years, scoring above every registered comparator, a tie counting as failure?

**Sources of the facts below.** Facts marked (checked) come from the blind, structure-only checks of December 19 and 24. Facts marked (to check) are general knowledge that a blind, structure-only check must confirm before registration.

# 2. The mapping at a glance

| **General term** | **In Well**                                                                                                          | **Standing**                                                                                   |
|------------------|----------------------------------------------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------|
| Container        | A block of aquifer centred on one measured well                                                                      | Ruling 1                                                                                       |
| Reserve R        | Water stored above the floor: January saturated thickness less the floor, times block area and specific yield        | Measured level (checked); a per-well bedrock field exists, completeness to check               |
| Work W           | Reported pumping of every water right within the block, calendar year                                                | Annual, per right, required since the mid-1980s, quality-checked from data year 1990 (checked) |
| Renewal E        | Net inflow to the block, fitted from its own pumping and level record                                                | Ruling 4                                                                                       |
| Floor F          | H\*, the saturated thickness below which large irrigation wells stop being possible, measured from drillers’ reports | Ruling 2                                                                                       |
| Collapse         | Two consecutive Januaries at or below the floor                                                                      | Ruling 3                                                                                       |
| U, L, P_prod     | Zero: no unfunded draw, no borrowing, no separate production term                                                    | Settled in section 4                                                                           |
| Anchors          | Zero in the headline; allocations act through reduced pumping and are never counted again                            | As in Sound                                                                                    |
| Reading time     | January level = start-of-year reserve; pumping and renewal = flows over the year                                     | Matches the specification’s time basis exactly                                                 |

# 3. Rulings that belong to the theory (December 24)

Each option marked (ruled) is adopted. The alternatives are kept as the record of what was weighed.

## Ruling 1. The container

- **A. Well-centred block (ruled).** A circle of registered radius around one measured well. The reserve and the outcome are both measured at the centre; pumping is summed over the circle.

- **B. Legal section** (one square mile). Tens of thousands exist, but only about 1,380 wells are measured (checked), so most sections would carry a level interpolated from elsewhere: a modelled operational layer, and the same measurement counted many times.

- **C. Township** (36 square miles) or **D. management area.** Boundaries are clean, but an average can sit above the floor while part of the area is dry, and management areas are too few to test.

**General rule, for every tracker.** Each individual container is measured wherever possible. An aggregate container is used only where individual measurement is not possible, and the reason is stated.

## Ruling 2. The floor

**Ruled: a measured floor, H\*, from drillers’ reports, with the official 30 feet as a registered secondary run.** The first ruling adopted 30 feet on the understanding that the figure was physical. The blind check showed otherwise. The earliest document found (Kansas Geological Survey atlas, 2000) attributes it jointly to the Kansas Water Office, the Division of Water Resources and the Survey, as a deliberately low policy figure, and a Survey report of about 2002 argues that it is too low for large-volume wells. It is therefore an official-layer line, which specification section 2.1 keeps out of the headline.

- **Source.** Drillers’ completion reports since 1975 carry static water depth, completed depth, estimated yield, use and location as data fields (checked). Counted on the files of December 2026: 13,348 irrigation wells give a water level and a yield, and 6,942 of them also have a log that ends in rock below the water level. The counts are statewide, before the aquifer boundary is applied.

- **Definition (ruled December 27, replacing the error-minimizing line of draft 17).** A well is able if its reported yield reaches the standard Y\*. Let p(T) be the share of irrigation wells able at full saturated thickness T, fitted as a curve that never falls as T rises (isotonic regression). Let P be the share able among the quarter of the sample with the greatest thickness. Then

  > H\* = the smallest T with p(T) ≥ P/2.

  Example with made-up figures: 80 of 100 wells reach the standard at 150 feet, 70 at 60 feet, 40 at 40 feet and 5 at 20 feet. P is 0.80, half of it is 0.40, and H\* is 40 feet.

- **Why groups of wells (ruled).** The earlier rule counted a weak well only where the aquifer, and not its pump, was shown to be the limit. The state’s files have no pumping-test column, so that cannot be shown well by well (gap of kind 1: such results are thought to be on the scanned forms only). Over thick aquifer, water is not the limit, so the share of weak wells there measures how common small pumps are. Weakness beyond that share, over thinner aquifer, is the aquifer’s doing. The principle is kept: small pumps do not set the floor.

- **Assumption, and its check.** Small pumps are taken to be about as common at every thickness. Casing diameter, where it is filled in, is compared across thicknesses as a pooled check. On made-up wells the method finds the true floor whatever the share of small pumps, if that share is even; if small pumps are twice as common below 100 feet, it reads about 6 feet too high (`src/measured_floor_checks.py`).

- **Half is a chosen line,** fixed before any yield is read. The results at one-third and two-thirds of P are reported beside it. H\* carries a 95% interval from resampling whole townships.

- **Yield standard Y\* (ruled, before any yield was read): 590 gallons a minute, a full circle.** The usual Kansas unit is a centre pivot of about 125 acres. Kansas State’s corn production handbook (C560) puts the capacity corn needs on deep western Kansas soils at about 0.25 inch a day, which is 589 gallons a minute on 125 acres, day and night. Sandy or shallow soils need more, 0.30 to 0.32 inch. These figures were confirmed on the printed pages (31 to 33) on December 27. Nebraska Extension’s guide G1851 gives about 0.245 inch a day for silt loam in the drier part of that state, as water reaching the crop. With losses in the sprinkler of 5 to 15%, that means pumping roughly 610 to 680 gallons a minute, so 590 is the lower of the two. The standard rests on the Kansas figure.

- **Why the full job, and not half of it (ruled).** Losing the ability to do the full job is a specific condition: the site is no longer up to its function, so it has at least partially collapsed, at whatever level that happens. Half the job is an arbitrary figure that would still serve some wells and fail others. Collapse here therefore means loss of full function, which can come before a site is dry. The floor at 295 gallons a minute, half a circle, is reported beside it and does not decide.

- **Stated openly:** the higher standard probably sets a higher floor, which makes collapses more numerous and the test easier to run. That played no part in the choice.

- **Two measurement gates.** (1) Full thickness: a report counts only where bedrock depth is independently established, for example where the driller’s log shows the well reaching it. Completed depth alone gives a lower bound and is never treated as aquifer thickness. The bottom layer of the log must be named as rock, with its top below the water level. (2) Capability: read from groups of wells, by the definition above.

- **When H\* is not supported.** If P is below 0.20, if p(T) never falls below P/2 within the sample, or if the 95% interval is wider than 20 feet, the choice of floor returns for ruling. The same holds if the wells come from too few townships, or if townships that had no part in choosing the floor do not show the fall (protocol, section 4.1). For the group above 180 acres the ruling is already made (December 29): its sites are left out of the headline and counted, and are scored beside it on a floor calculated from the two smaller groups, which never changes the verdict. Why: collapse has to rest on a trusted floor at every site that decides. Rules: `well_annex_groups_by_need.md`, section 3a.

- **First prediction year: 1998.** It follows from two rules already fixed: years before data year 1990 are kept out of the headline, and the shortest record that passed in the full simulation is eight yearly balances (1990 to 1997). The ten of section 4.1 was provisional and gives way to it.

- **Sample.** Irrigation wells, constructed or reconstructed, completed before 1998, inside the published boundary of the High Plains aquifer, and more than half a mile from every January network well, since the drillers’ files carry no link to the network and many of their locations are approximate. Both lists are still to obtain.

- **Timing.** Only wells completed before the first prediction year are used, so one floor is knowable at every prediction date and shared by the tracker, R5, R7 and the outcome.

- **Sites are grouped by need (ruled December 29).** The full job is not the same for every well. Irrigation sites are grouped by the area they water in their first years on record, and each group has its own standard, at the same rate for each acre as Y\*, and its own floor. The need is never lowered later, since a failing well forces a farmer to water less and the goalpost would move down with the well. Towns, livestock and industry form separate groups, reported beside the main result unless a sound standard can be set for them. The figure of 590 and the single H\* in this document are those of the full-circle group. Rules and trials: `well_annex_groups_by_need.md`. Whether the area watered is recorded for each well and year is still to be confirmed (kind 1).

- **Individual floors, reported either way (ruled December 27).** The thickness at which full function is lost depends on the individual well: a site on coarse gravel may still water its full circle at 45 feet, and one on silty sand may lose it at 75 (made-up figures). A floor for each site is therefore closer to what collapse means here. No one measured when each site lost its full function, so such a floor has to be calculated, from the rock layers at the site. It leads only if it proves itself by the switching rule below; the results under individual floors are reported beside the headline whatever that rule decides.

- **How an individual floor is calculated (ruled December 27).** The Geological Survey has sorted drillers’ descriptions into five grades, from clay (1) to gravel (5). Let z_c(h) be the feet of grade c in the lowest h soaked feet above the rock. What the ground can give a well there is

  > C(h) = h·Σ_c k_c·z_c(h), with 0 ≤ k₁ ≤ k₂ ≤ … ≤ k₅.

  The sum is how easily the soaked layers pass water; the factor h is there because the level in a well can be drawn down only by a share of the soaked depth. A well over T soaked feet reaches Y\* with probability P·C(T)^b / (1 + C(T)^b), where P leaves room for small pumps. The site’s floor is the smallest h with C(h) ≥ 1, where that probability is P/2, the same line as for H\*.

- **The k values are learned from the drillers’ wells (ruled).** Published values for how fast water moves through one material differ by a hundredfold or more, and an error of four times halves or doubles the floor. The wells themselves show the difference: over equal thickness, more of those on gravel reach the standard than of those on silty sand.

- **Two separate sets of wells.** Drillers’ wells, measured once when drilled, set the floors. The January network wells, where collapses are counted, take no part in the learning, so it costs the test no site and no collapse.

- **Layers needed.** At least 80% of the soaked depth must have a grade; the rest is filled in the same proportions, and material recorded as unknown counts as missing. Statewide, 1,622 wells completed before 1998 qualify, before the aquifer boundary is applied.

- **Switching rule (ruled), held once for each group of need** by its own standard; only a group that wins its own contest switches. A calculated floor for each site replaces H\* if, among wells whose saturated thickness is within 15 feet of the shared floor learned in the same round, it makes at least 10 percentage points fewer errors and the 95% interval of the difference excludes zero. The contest runs in ten rounds: both methods learn from nine tenths of the townships and judge the wells of the tenth, until every well has been judged once by a rule that never saw it or its neighbours in the township. The same wells are classified by both and the difference is paired, with its interval from resampling whole townships. On made-up wells over varied ground the individual floors took the lead in 60 to 95% of trials with 300 to 1,000 wells, and in none where every site had the same ground (`src/individual_floors_checks.py`). An error here is a well placed on the wrong side of the standard. Small pumps add errors to both methods, though not necessarily equally. If neither method errs less than calling every well in the band able, or every one unable, the choice returns for ruling. The band was 20 to 50 feet in earlier drafts, set around the official 30 feet; it keeps its width and now follows the measured floor, where the two methods can differ.

- **Sensitivity.** H\* less 10 feet and H\* plus 10 feet.

- **Limits.** Drillers avoid poor ground, so the thinnest aquifer is under-represented. Yields are estimates at completion, and a low one may reflect a small pump. The floor describes the wells that were drilled, not every possible site. Network wells used in the test are excluded. Owners’ names in the files are dropped on reading.

**The official line as a finding.** The difference between H\* and 30 feet is reported as a reading of the official layer. The stated expectation is H\* above 30 feet: a collapse threshold set lower than the point where wells give out. It was made knowing that the Survey’s own report argues the figure is too low, so it is stated as an expectation with prior support, not as a blind prediction.

## Ruling 3. What counts as collapse

- **Primary (ruled): physical.** Two consecutive January readings at or below the floor, dated to the first.

- **Secondary (ruled): sustained low use.** Reported pumping stays below a quarter of the block’s own earlier level for five years while the water rights remain in force (December 29, in place of two years), read together with a count of single rights that pumped nothing for five years (December 30). Low use alone does not show that operation has ended: a farm may have changed to a crop that needs little water. Rules: `well_annex_active_on_paper.md`. Rights retired or rested under a dated conservation programme are identified and separated.

Predictor and outcome read the same quantity at different times, so R7 (trend to floor) remains the binding guard against circularity, as in Sound.

## Ruling 4. Renewal

- **A. One net inflow per block, fitted from the block’s own record (ruled).** Wet and dry years appear as surprises around it.

- **B. Net inflow that follows rainfall.** Proposed as a registered secondary run. It would need its own rule for projecting rainfall.

- **C. Published recharge maps.** Modelled, and usually limited to water arriving from above, without water arriving sideways.

**Sideways inflow, and why it is counted as renewal.** Some of the water entering a block is drawn from beneath its neighbours, so a block can look partly renewed by displacing its deficit onto them. The headline counts that water as inflow because a tape in one well records only that the level changed, never which direction the water came from. Separating the two needs a model of flow between blocks, built on modelled permeability, and the operational layer is measured wherever it can be. The gap is of kind 3: the split cannot be measured directly at the block. Two effects follow. A block’s coverage can look healthier than its own rainfall supports, and the water it takes appears as decline in its neighbours’ own records. Every presentation of the results states this.

## Ruling 5. Channels, messengers and the expected regime

| **Dimension**  | **Official**                                                                            | **Operational**                         | **Meta (candidates)** |
|----------------|-----------------------------------------------------------------------------------------|-----------------------------------------|-----------------------|
| Pumping (main) | Authorized quantity; the dated LEMA or IGUCA allocation where one is in force (checked) | Reported annual use per right (checked) | M1, M3 and M4 below   |
| Water level    | Dated management goals and control-area findings (to check)                             | January measured levels (checked)       | M2 below              |

**Two kinds of limit (ruled).** A limit is recorded either as a yearly maximum or as a total over several years, and is read on its own terms. Which kind each Kansas instrument uses is to check at the source.

- **Yearly maximum:** read as the share of the ceiling used, W/L. Use below the ceiling is never divergence by itself, and use near it is never restraint.

- **Multi-year total:** read as running use against pace over the whole period. A single high year inside the total is not a breach.

- **What divergence looks like under a maximum:** a ceiling that stays put while the aquifer falls. Where the aquifer can bear 150 and the limit is 500, pumping of 400 is legal, and the gap lies between the rule and the water. The symmetric yearly distance used in Sound is therefore not applied to maximum limits.

**Labels follow the regime.** A label such as “official-aligned” already presupposes where the entropy lies. What is registered for each messenger is therefore the value it serves, and its alignment under each regime follows from that.

|     | **Messenger**                                                                        | **Value served (hypothesis)**   | **If Type C**       | **If medium entropy** |
|-----|--------------------------------------------------------------------------------------|---------------------------------|---------------------|-----------------------|
| M1  | Geological Survey estimates of the pumping level that would hold water levels steady | Conserving the aquifer          | Official-aligned    | Operational-aligned   |
| M2  | Geological Survey usable-lifetime editions (2000, 2005, 2007)                        | Conserving the aquifer          | Official-aligned    | Operational-aligned   |
| M3  | Groundwater management district boards                                               | Swing vote; read board by board | By its commitments  | By its commitments    |
| M4  | Voluntary conservation plans written by pumpers                                      | Read plan by plan               | By its commitments  | By its commitments    |
| M5  | Voices that put continued pumping ahead of the aquifer                               | Money ahead of reality          | Operational-aligned | Official-aligned      |

**Allegiance rule (ruled, for every tracker).** A messenger that puts money ahead of reality when the two conflict is aligned with whichever layer carries the entropy. A financial stake alone decides nothing: business can be sustainable and reciprocal. The stake marks who needs a closer look, and the value served is read from dated commitments made before any outcome is opened. Example: two boards of pumpers are told that 150 units is sustainable while 400 are pumped; the one that proposes a binding cut to 200 and the one that keeps 400 receive different labels.

**What the labels cannot show.** Scientists and money-first voices swap sides together between the two regimes, so the two sets of labels are mirror images and alignment alone cannot separate Type C from medium entropy. The discriminating reading is which layer moves toward the scientific advice first, counted only while water remained to be pumped.

**Standing of the messengers.** M1 exists in dated reports (2018 and 2023), mostly as plots for whole districts, and is computed from the same January levels and reported pumping the tracker uses (checked). It is a messenger, not independent confirmation. M2 is maps only; three older editions are posted, and their publication dates are to be confirmed. M3’s older programmes are posted for district 5 alone; board minutes reach back to 2012 in district 3 and 2016 in district 2; the rest is a gap of kind 1; its voters are larger landowners and groundwater users (checked). M4 is dated and legally filed since 2015, though a numerical quantity is not always required (checked). M5 is known but unmeasured for now, kind 1. All candidates are tested, alone and together, as far as the records allow (ruled December 27).

**Regime prediction (stated in advance).** The management system is predicted to be compatible with Type C, with a largely frozen official layer. The unit classified is the management body, never the aquifer.

- **Compatible with Type C:** rights stay fixed while the aquifer falls; operational collapse sits behind active rights; official language grows vaguer near the floor; cutbacks come late, partial and described as success.

- **Compatible with medium entropy:** the decline is acknowledged, the response lag shortens, and pumping actually falls.

- **Against the prediction:** prompt and effective cuts, with candour increasing near the floor.

A successful collapse forecast is not evidence for either regime, since both can exhaust an aquifer.

The headline reads only pumping and measured levels, so it does not wait on the meta layer or on either Kansas inquiry. The divergence tests do.

## Ruling 6. The officially healthy check (R6)

R6 asks whether the tracker finds danger where the official system reports health. Sound left its general definition to the next tracker. General rule for every tracker (ruled):

- **Three categories:** distress officially acknowledged; health officially stated; no statement. Silence is never read as a statement of health.

- **In Well:** a block inside a control area (LEMA or IGUCA) counts as acknowledged from the order’s date. No positive official statement of health was found in a limited check, so R6 is expected to run on the no-statement blocks, named for what it is: danger where the official record is silent.

- **Fire rule:** R6 fires if the lower bound of J’s 95% interval in that subset is 0 or below. With fewer than ten collapses in the subset, R6 is unevaluable and the verdict is reported as incomplete, never as a pass.

# 4. Technical design

Revised after two technical reviews of draft 2. Section 8 lists what changed. The simulation is specified separately (version 0.3).

## 4.1 The renewal fit

Block area A is in acres, January saturated thickness h in feet, reported pumping Q and net inflow E in acre-feet a year. Specific yield S is dimensionless and constant within each posterior draw. For each annual balance interval:

> h(y+1) − h(y) = (E − Q(y))/(S·A) + e(y), with a = E/(S·A) and b = 1/(S·A)

For each draw of S, the model is fitted in a, with b derived. E may be zero or negative. There are no yearly latent states.

- **Errors.** With January measurement error of variance σ²(y) and genuine yearly variation in inflow of variance τ² (both in feet), Var e(y) = τ² + σ²(y) + σ²(y+1), and Cov(e(y), e(y+1)) = −σ²(y+1), the error of the January the two years share. The likelihood is multivariate normal with this covariance. A generic negative autoregression would not reproduce it. Runs of wet or dry years can add positive correlation, which the simulation tests.

- **Specific yield comes from independent evidence (ruled).** S is taken for each site from evidence other than its pumping record, such as drillers’ rock logs or published maps (existence and coverage to check), with its stated error. It is never updated by the pumping record. Reason: more is pumped in dry years, when less flows in, so a fit that learns S from pumping blames pumping for the drought. On invented aquifers its 90% intervals for renewal held the truth in only 26 to 77% of cases, and a longer record made them worse.

- **Source of specific yield (ruled December 27).** Main reading: the layers recorded when wells and test holes were drilled. Each layer’s material is given a published specific yield, and the layers are averaged over the saturated thickness at the site, with the error stated. The best record available is used, in this order:

  - logs of test holes described by geologists, and geophysical logs, where they lie close enough to the site (existence and coverage to check);

  - drillers’ logs from the well itself, then from its neighbours.

  Reason: the layers describe the spot itself and use neither water levels nor pumping. Drillers describe material loosely, so an expert description comes first wherever one exists. **Table of values (ruled):** the averages compiled by A. I. Johnson (US Geological Survey Water-Supply Paper 1662-D, 1967), for example clay 2%, silt 8%, fine sand 21%, coarse sand 27%, gravels 22 to 25%, with their lowest and highest values carried as the uncertainty. The table was confirmed on the printed pages (D1 and D70) on December 27. Mixtures the paper does not list are set midway between their two materials, with the full range of both. `data/specific_yield_by_material.csv` gives the value and its basis for each of the Survey’s 71 materials. Caliche and cemented ground have no value in that table, but California studies quoted in the paper assign 5 and 10% to caliche and 5 to 18% to cemented sand and gravel. Their averages, 7.5% and 10.5%, are used with those ranges. Topsoil, marl and rock have no value and are filled in from the known layers. A 1957 California report quoted in the paper (page D45) names drillers’ descriptions as the largest source of error in estimates of storage, which the stated error must cover. A forecast uses only logs of wells drilled before it (ruled December 27). S is averaged over the interval soaked at the site’s first eligible January and keeps that value, since the balance assumes one S. The greatest distance for a neighbour is chosen by the protocol’s section 4.4.

- **Side comparison:** the federal map of 1984 (Open-File Report 98-414), as a second run that does not decide. It is coarse, drawn at 1:1,000,000 for the whole aquifer, and how its values were derived is unconfirmed. If water levels or pumping entered it, a test built on it would be partly circular.

- **Under-reported pumping.** A constant proportion under-reported admits an equivalent balance with a unchanged and S and E reduced alike, which preserves coverage. The bounded prior on S can prevent that adjustment, so the invariance is tested, never assumed. A constant amount shifts a. A changing share can distort both. Each is simulated separately.

- **Centre well for the block.** The level is measured at one point and taken to represent storage across the block. This is an observation assumption that follows from Ruling 1 and is tested in the simulation.

- **Minimum record.** Eight complete annual balance intervals, the shortest that passed in the full simulation (rule fixed in the simulation specification, section 5). Eight consecutive intervals need nine Januaries. Eligibility for the fit and for the ledger are assessed separately: the regression can skip a missing year, the ledger cannot. A missing pumping report may be filled in for the fit, the ledger and the projection, by the protocol’s section 3 (ruled December 27).

## 4.2 Inputs to the specification

For each posterior draw k, the reserve is signed storage above the floor, R(k) = (h − H\*)·A·S(k), with F = 0. Pumping W = Q is common to all draws, and E(k) = a(k)·S(k)·A. One draw of S serves the whole reserve history, the terminal reserve and renewal. Negative values are kept, never set to zero. The residual passed to the identity check is ε(k) = A·S(k)·e(k), and the identity of specification section 5.3 then holds exactly in every draw. It validates the bookkeeping, not the accuracy of the fitted renewal.

**Projection (ruled, for Well).** Pumping is projected at its mean over the last five calendar years, at least three of them known, and renewal at its fitted level, kept separate as before. This replaces the five-year trend of specification section 6 in this adapter. Reason: that trend reads a single cut as a continuing slide and ordinary swings as direction. With pumping of 400, 400, 400, 200, 200 it predicts about 73 in five years; the mean gives 320, cautious at first and exact once five years have passed. The window was chosen on one batch of invented aquifers by a rule written beforehand and confirmed on another (section 8). A renewed climb in pumping is met slowly, and this cost is reported.

**Comparators use the physical level.** Subtracting the floor is harmless to the ledger but not to a logarithmic trend: a positive amount shrinking at a steady rate toward zero never reaches it, so a trend comparator run on R could never forecast a crossing. R7 and R7b are both computed on saturated thickness h with floor H\*.

## 4.3 What the ledger can and cannot add

**Left-censored crossings.** Many blocks are expected to have passed break-even before their records begin. The specification’s crossing rule is kept: with positive renewal, the running mean first exists in the second year, so the earliest crossing is dated to year two and confirmed in year three. Such crossings are labelled as possibly earlier than the record.

**Proposition.** Under unweighted least squares with a freely fitted intercept, and with the ledger covering exactly the fitted intervals, the residuals sum to zero and the point-of-no-return distance equals the current margin above the floor. If the ledger starts one interval later, the distance equals the current margin plus A·S·e(first interval).

**How far this carries over.** The posterior does not satisfy it draw by draw. With independent errors of equal standard deviation σ, a flat prior on the intercept and σ given, the residual sum over all n fitted intervals has posterior standard deviation σ√n: for σ = 0.6 feet and 25 years, 3 feet. Under the covariance Σ of section 4.1, with the slope and Σ given, it is n/√(1ᵀΣ⁻¹1), which for yearly variation of 0.6 feet and January error of 0.3 feet is again about 3 feet, because errors shared by neighbouring years cancel in the sum. An informative intercept prior, uncertain Σ, or a ledger covering only part of the record changes the figure. Near the floor, a few feet is enough to move the reached reading in individual draws. The best-fitting line is a different matter: in a made-up test of 4,000 records it left an accumulated residual with a spread of only about 0.2 feet.

**Reading.** Where an episode is active and the accumulated residual is small, the reached reading adds little to the current level, and the tracker differs from R7 mainly by projecting pumping and renewal separately. The episode rules and the spread across draws can also separate them. The simulation measures each contribution.

**What the residual contains.** Summed since the crossing, it holds unexpected inflow, the measurement errors of the first and last Januaries, and any misreported pumping. The windfall diagnostic is run on the full common sample, as specification section 9.3 requires, stratified by possible left-censoring and by the size and sign of the residual. It is never read as physical inflow alone.

## 4.4 Where the tracker and R7 part (calculated on made-up records)

Fifteen years of pumping and inflow in feet a year, floor set at 30 feet for illustration, renewal read at the value shown, all under the crossing, resource debt and projection rules of the specification. Point values, without posterior draws.

| **Record**                                                                                                                 | **Level now** | **R7: level in five years** | **R7** | **Tracker: distance now, then in five years** |
|----------------------------------------------------------------------------------------------------------------------------|---------------|-----------------------------|--------|-----------------------------------------------|
| **Steady.** Start 90; pumping 3; inflow 1; renewal read at 1                                                               | 60.0          | 51.4                        | Quiet  | 30.0, then 20.0. **Quiet**                    |
| **Pumping cut.** Start 62; pumping 3.4 for ten years, then 3.2, 2.8, 2.2, 1.7, 1.4; inflow 1; renewal read at 1            | 31.7          | 26.9                        | Flags  | 1.7, then −4.6. **Flags**                     |
| **Wet run.** Start 54; pumping 2.4 rising to 3.4; inflow 1 for eleven years, then 2.6, 2.7, 2.8, 2.6; renewal read at 1.45 | 33.7          | 31.7                        | Quiet  | 3.3, then −5.5. **Flags**                     |
| **Lasting gain, refitted.** Start 50; pumping 2.2; inflow 1 for nine years, then 1.9; renewal read at 1.36                 | 37.4          | 36.0                        | Quiet  | 7.0, then 2.8. **Quiet**                      |
| **Lasting gain, not refitted.** The same record; renewal read at 1                                                         | 37.4          | 36.0                        | Quiet  | 2.0, then −4.0. **Flags**                     |

The straight-line rival of section 4.7 gives 50.0, 26.2, 31.5 and 35.9 feet in five years for the four records, and the same flags as R7 on each.

In the pumping cut, the five-year mean still remembers the higher pumping, so the tracker warns along with both rivals; it turns quiet as those years drop out. In the wet run it separates from both, because the level looks steadier than the pumping beneath it.

Pumping in the wet run: 2.4, 2.4, 2.5, 2.5, 2.6, 2.6, 2.7, 2.7, 2.8, 2.8, 3.0, 3.1, 3.2, 3.3, 3.4. If the gain persists and pumping stays at 2.2, the last row is a false alarm that refitting avoids; whether refitting is always fast enough is tested. The validation cases state what happens next. These records become validation cases.

## 4.5 Simulation, in two separate parts

**Part A, mechanism.** Invented aquifers follow a physical water balance, with measurement, reporting, publication and missing-data processes laid on top. Both predictors see only what was available at the cutoff. Outcomes come from the simulated levels under the two-January rule, with the true underlying level reported beside them.

- **Pumping worlds:** steady; nearly constant; rising; cut by allocation; cut then rebounding; falling because the aquifer is failing.

- **Inflow worlds:** wet and dry runs of different lengths; lasting gain; lasting decline; zero or negative; moving with pumping, and against it.

- **Record worlds:** three kinds of under-reporting; corrected pumping figures; noise at the recorded accuracy classes; missing years; wells that vanish near the floor; a centre well unlike its block; S outside the prior or changing over time.

- **Structure worlds:** shared inflow between neighbours; brief dips below the floor and recoveries; repeated resource debt episodes; blocks overdrawn from the start.

- **Paired worlds:** identical records up to the prediction, then a gain that lasts or one that fades. Neither predictor can know which, so the pair shows what the windfall rule wins and loses.

Results are reported world by world, and for any mixture only as conditional on that mixture. Fixing the weights in advance prevents later tuning. It does not make them neutral.

- **Reported:** hit rate, false-alarm rate and J for each predictor; ΔJ and its paired interval; disagreements split by outcome; recovery of S, a and E, and separately of coverage, crossing, distance and flag; dependence on the prior; the accumulated residual against the margin; unscored block-years and reasons; interval coverage under spatial dependence.

- **Decomposition:** R7 and R7L; a margin-only version, projecting pumping and renewal from the current margin with no episode; the windfall-credit version of specification section 9.3, which keeps the episode; and the full tracker, so the ledger’s own contribution is visible. Secondary; R7 stays binding.

- **Benchmark:** the registered computation fed the true quantities. Where inflow varies, the version fed each year’s actual inflow and the version fed its long-run mean are kept apart.

**Part B, statistical power.** Flags are generated at the two registered operating points, hit rate 0.50 with false-alarm rate 0.20, and hit rate 0.60 with false-alarm rate 0.30, on the cohort’s structure and spatial dependence. Gates from Sound: at least 80% probability of ten or more collapses, and 80% power to clear R1. The joint probability of the event minimum, R1 and scoring above R7 is also reported, counting failed and unscorable runs. It is not the probability of passing the whole test.

**Gate for beating R7 (ruled).** Where a site keeps falling at a steady rate, a straight line is already right and the best the tracker can do is tie. The advantage is therefore defined at changing sites and the verdict is read on all sites.

- **Changing site:** one whose recent pumping has departed from its own earlier level, judged only from pumping known at the forecast. Section 4.10.

- **Smallest advantage designed for (ruled December 26):** ΔJ = 0.04 at changing sites, for example 4 more collapses caught per 100 with no more false alarms. The confirmed first trials showed a lead of about 4 in 100 at changing sites. Planning for 10 could approve a test too small to detect the lead actually seen, so that a working tracker could lose by chance. Planning for 4 makes a go-ahead mean that the test can detect it. The requirement at 0.10, the figure in draft 12, is reported beside it.

- **Lead counted at steady sites (ruled December 27):** ΔJ = 0.02, for example 2 more collapses caught per 100 with no more false alarms. Earlier drafts assumed a tie. The full simulation, run on the plan of draft 13, measured 0.034 at steady sites and 0.039 at changing ones, and about 90% of its forecasts were at steady sites, so a tie would ask for far more evidence than the tracker needs. About half the measured lead is counted, because real aquifers will be less regular than invented ones, which follow the same water balance as the tracker. The figure is fixed before any Kansas count is made. Requirements at a tie and at 0.034 are reported beside it.

- **Go-ahead (this gate alone decides; the two above are reported beside it):** at least an 80% chance that J_RICD exceeds the score of the stronger trend rival on all scored sites, a tie counting as failure. The chance that the paired interval lies wholly above zero is reported beside it.

- **Result of the simulation:** for each share of changing forecasts, the number of sites, collapses and separate events that the go-ahead needs, with never fewer than 20 separate events. A script then counts sites, collapses, events and the changing share in Kansas and reports the totals alone. The counts must meet the requirement at the run shares on both sides of the share found. If too few, the finding is that this place cannot tell the two apart, and Texas is added or the test moves.

## 4.6 Prediction timing

Each prediction year t has a cutoff, provisionally December 31 of year t, because reviewed pumping for t − 1 is generally released in the fall of year t (checked). The January t level is the accounting origin, not the issue date. The horizon is the five Januaries t + 1 to t + 5; from the issue date, that is a warning of a few weeks to about four years, and results say so.

- **Late pumping.** If the interval t − 1 is not complete by the cutoff, the block-year is unscored, unless a missing report can be filled in by the protocol’s section 3. Stepping back a year would end the projection at January t + 4 and break its match with the outcome.

- **Versions.** Every input, including locations, bedrock and accuracy codes, is used in the version available at the cutoff wherever a dated copy exists. Where only a later version of any input other than pumping exists, the forecast is kept out of the headline and reported as a separately labelled retrospective reconstruction. Exceptions, each with a label (ruled December 27): the bedrock surface, with a binding check; site locations and accuracy codes; and the Survey’s later translation of drillers’ words into materials.

- **Corrected pumping in the headline (ruled December 27).** The state corrects pumping reports over time and its database keeps only the latest figure. For years with a dated copy of the pumping data, that copy is used and the forecast is strictly historical. For other years the corrected figure is allowed in the headline, under three conditions:

  - **Label.** The result is stated as a test on corrected pumping, never as a forecast from what was known at the time. The two kinds of year are also scored separately.

  - **Safeguard, binding.** The size and frequency of corrections are estimated blind, as pooled statistics, by comparing dated copies of the pumping data with one another where they can be had, and otherwise against the frozen annual reports. The test is then rerun with pumping disturbed at random by twice that size. The tracker must still score above both R7 and R7L.

  - **No estimate, no headline.** If the size of corrections cannot be estimated, these years return to the separately labelled reconstruction.

- **Why corrected pumping is allowed.** (1) Without dated copies, the strict rule would leave no headline test on past years at all, for a reason that lies in how the records are kept. (2) The concern is hindsight: a report of 100 for 2010, corrected to 120 in 2012, tells a forecast dated 2010 something nobody then knew, and since R7 and R7L read only water levels, any such advantage would go to the tracker alone. In the full simulation that advantage did not appear: the tracker scored 0.855 on first figures and 0.853 on final ones, against 0.810 for R7L on the same aquifers. (3) That run assumed that one report in ten is corrected, by up to 30%, at random. Kansas may differ, so the safeguard uses the measured size of its corrections, doubled. (4) The outcome and the current state stay historical, because January water levels are measured and are not remodelled each year.

- **Kind of gap:** 1, reported but not through a usable channel. Earlier figures are said to survive in the state’s electronic files, outside the database.

- **Outcomes.** Positive: a confirmed collapse dated within the horizon, with January t + 6 used only to confirm one that begins at t + 5. Negative: enough readings to rule out every such collapse. Otherwise unknown.

- **Eras.** Years before the mid-1980s are not used. Years before data year 1990 enter only a sensitivity run. Metered and unmetered amounts are distinguished by the recorded codes.

- **Revisions.** Corrections overwrite the earlier figure in the database (Geological Survey, December 27). A member of the Survey has kept several dated downloads, going back perhaps 5 to 10 years, and has offered them (December 27). They would make the headline strictly historical for the years they cover, and would show the size of corrections directly.

## 4.7 Comparators, overlap and resampling

- **R1 to R7** and the ten-collapse minimum apply as in Sound. R4 runs on detrended pumping. R5 uses the five groundwater management districts and the area outside them, excluding the focal block, with the specification’s pooled rule for small regions. A secondary run also excludes overlapping neighbours. Its reference sites are every other site with a floor and a current January, including those already below the floor. If only sites open to scoring were counted, R5 could never flag.

- **R7L, the straight-line rival (ruled, binding).** R7 projects the level by a constant yearly percentage, which suits stocks that shrink in proportion. An aquifer pumped steadily falls by about the same number of feet each year, so R7 bends upward and warns late: at 39 feet, falling 2 feet a year toward a floor of 30, the level reaches 29 in five years while R7 gives 31. R7L fits the same five Januaries by the same median-slope method on the level itself, in feet, and flags when the current level or any of the five projected levels is at or below the floor. The tracker must score above both R7 and R7L, a tie with either counting as failure.

- **R7b equals R7** on identical records, because both read the measured level. The equality is a check on the code, not a second piece of evidence.

- **Resampling.** Whole block histories are resampled in squares of the map, with the same draws for every predictor, by the protocol’s section 4.6. Clusters built from an overlap map were considered first; a chain of overlaps can join the whole aquifer into one cluster.

- **What the score describes:** performance across eligible measured blocks, not equal areas of the aquifer.

- **Separate events (ruled).** Beside the ten-collapse minimum, collapses must come from a minimum number of separate events, set with Part B before any count is seen. Falling short means not enough evidence yet, never failure of the theory. Section 4.9 defines a separate event.

- **Radius.** Chosen by the protocol’s section 4.2: the circle whose pumping best explains the yearly change at its own centre before 1998. Never compared on scores against R7.

## 4.8 Risk set, recovery and dropped wells

- **First dip (ruled).** No forecast is scored in a year when the block’s current January is at or below the floor, because a collapse confirmed the next January is dated to the current one and a correct warning would be scored as a false alarm. The collapse itself still counts for every earlier forecast whose horizon holds it. A block observed back above the floor the next January never collapsed and returns to scoring at once, without the fresh record. If the next January is missing, its state is unresolved. Blocks already below at their first reading are outside the risk set.

- **Recovery** is dated to the first of two Januaries above the floor and known only at the second. Scoring resumes once a fresh minimum record has accrued from that first January, and never before confirmation. By the general rule of December 18 that record is five consecutive Januaries with pumping for the four intervals between them. No earlier forecast is admitted afterwards. This is a record requirement, distinct from the five-year horizon.

- **Two separate states.** Physical collapse and recovery govern the risk set. Break-even and full repayment govern the ledger. Neither resets the other, and recovery does not repair an unknown resource debt. The ledger is recomputed at every prediction year.

- **Flagged readings.** Readings the Survey marked as statistically anomalous stay in the headline and are dropped only in a sensitivity run, since a mark may be a real sudden change.

- **Dropped wells.** An outcome already established stands. Only windows left unresolved become unknown, counted by reason, last level and each predictor’s flag.

- **Vanished wells and the verdict (ruled).** The verdict is scored on known outcomes. Beside it, J and ΔJ are bounded by giving unresolved wells every admissible outcome, the same for both predictors. The word “robust” is used only if the verdict survives those bounds.

## 4.9 Separate events and shared causes (ruled)

**Weather is a legitimate signal.** Drought and wet years drive collapse and replenishment, so a warning that works by registering them is a success. Within one drought, telling the blocks that fail from the blocks that survive is real skill, and the false-alarm rate already measures it. What several events add is evidence that the skill holds under different conditions.

**Nearness is not a shared cause.** The protocol joins neighbours when it counts events, as a cautious way of counting that claims no cause. Two nearby collapses are never assumed to have the same cause, or different ones, without the diagnostic below.

- **Distance, measured first.** From years before the first prediction year, a script computes the yearly change in thickness at each well and, for pairs in registered distance bands, the correlation of those changes, before and after removing the change common to all wells that year. The first shows shared movement of every kind; the second separates local dependence from statewide shocks. The range is where correlation levels off, by a registered criterion, with its uncertainty. The variogram γ(d) = ½ · mean\[(Δh(i,y) − Δh(j,y))²\] is reported beside them as a measure of how differently wells move; it is unchanged by removing a common yearly shift, so it cannot make that separation. Pooled results only. If no range can be found, that is the result. All wells with usable records enter, near and far; distance never selects wells.

- **What the records can show.** A common rainfall deficit with decline among survivors too supports a shared drought. Shared rights show shared pumping. A block’s own rising pumping can be associated with its decline. A thin aquifer is recorded as susceptibility, never as the event. One well falling before another does not show drainage between them. Drainage, rules, prices and measurement error stay undetermined without independent evidence.

- **Three results:** shared event, separate events, or undetermined. The question is whether collapses belong to one disturbance, not whether their ultimate cause is proved. Shared and separate both need positive evidence registered beforehand, of a common disturbance or of distinct ones; closeness, simultaneity or a failure to find a link is not enough. Two wells depleted for decades share the condition of having been weakened, perhaps from different sources, and not necessarily an event.

- **Counting.** Collapses are grouped in every way consistent with the established links and separations, and the smallest and largest numbers of events are reported. An undetermined collapse never joins two that are established as separate. The minimum must be met by the count of the protocol’s section 6, which treats drought as trigger or as cause (ruled December 27); the strictest count is reported beside it. Distinct events are not assumed statistically independent.

- **Blind to the tracker.** The diagnostic runs without access to either predictor’s flags, so collapses cannot be grouped in its favour.

- **Reported by condition:** hit and false-alarm rates in dry, wet and ordinary periods, and for each kind of cause.

## 4.10 Changing sites

At forecast year t, let r be mean pumping in years t − 2 and t − 1 divided by mean pumping in years t − 7 to t − 3. A site is changing when r is at or below 0.80 or at or above 1.25, and steady otherwise. Both windows must be complete; otherwise the status is unknown. A positive recent mean after an earlier mean of zero is rising from zero. Two zero means are inactive, kept apart from steady sites.

**What a true change is (ruled).** A lasting change in how much is deliberately pumped. Swings that follow the weather, and pumping that falls because the aquifer can no longer deliver it, are not changes of this kind: counting the last as a cut would make a failing well look like conservation. All three can give the same ratio, so the cut-offs are settled on invented aquifers, where the reason is known, by how well they mark deliberate change, and never by outcomes or forecasting scores. How often the ratio confuses the three is reported.

Sites in an unusual run of wet or dry years, read from rainfall alone, are reported beside them.

# 5. Hypotheses and their separate data gates

| **Hypothesis**                              | **Needs**                                                                                                                  | **Standing**                                                        |
|---------------------------------------------|----------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------------|
| H1 Prediction (headline)                    | Levels as first measured; pumping per right with location; bedrock elevation at each well; both power gates                | Levels strong; pumping revisions and bedrock completeness to check  |
| H2 Pumping divergence                       | Dated authorized quantities or allocations against reported use                                                            | Limits: `well_annex_limit_response.md`; described only if past quantities cannot be had |
| H3 Scientific advice against limits         | M1 or M2 in dated, spatial form                                                                                            | Described, partial (ruled December 29): `well_annex_advice_and_limits.md`; a test if the map numbers arrive before registration |
| H4 Active on paper through sustained low use | Pumping per right, right status by date, conservation retirements                                                          | Two counts, by place and by right (ruled December 30): `well_annex_active_on_paper.md`; dates of status and the coding of zero use to ask |
| H5 Bending near the floor                   | Official response compared between blocks near the floor and well above it                                                 | Rules in `well_annex_near_the_floor.md`; needs the limits of H2 |
| H6 Prospective test: control areas with new limits in 2028 | Forecasts frozen before the 2028 to 2032 allocations take effect                                                           | Every control area whose new limits begin in 2028 (ruled December 29) and, as a second set, every eligible site in Kansas; no verdict below 20 separate events (ruled December 30): `well_annex_forward_test.md` |
| H7 Tight and loose limits                   | Dated orders with their enforcement terms; pumping per right before and after                                              | Tight against loose limits inside each area, with a check that pumping ends up near the limit (ruled December 29 and 30): `well_annex_binding_limits.md` |
| H8 Drought survival                         | Independent rainfall records; levels and pumping through several droughts, each predicted from earlier ones; dated anchors | Rainfall done: three droughts since 1990 in each western division   |
| H9 Divergence and whether a change lasts    | Dated limits with their kind and enforcement terms; pumping per right                                                      | Two questions, two verdicts (ruled December 29): `well_annex_lasting_cuts.md`; scope waits on past quantities |

**H7, binding cutbacks (ruled in, secondary).** An unpriced loss is invisible to a profit signal, so extraction is expected to diverge from what the aquifer can bear unless something overrides it. Prediction (ruled December 24): the gap between pumping and renewal shrinks where a limit binds, and stays open where it exists only on paper.

- **Comparison (replaced December 29, named December 30):** inside each area, blocks with a tight limit, at or below 110% of recent use, against blocks with a loose one, less the same comparison ten years earlier. A limit close to past use does not show that it held anyone back, so the result is called compatible with limits doing the restraining only if more than half of the tight-limit places end up using between 90 and 110% of their limit. The annex governs. Areas with an order against areas without one are shown beside it. Areas were not chosen at random, so the result is never described as causal proof.

- **Enforcement** is described and is no longer what separates the two groups. It is coded from the text of each order (metering, reporting per right, penalties) before any pumping figure is opened. That establishes formal enforcement. Enforcement in practice is claimed only where inspection, compliance or penalty records show it.

- **Measured three ways:** pumping, renewal and their gap, each reported separately, with a second run holding renewal at its value before the order, so that refitting cannot pass for restraint.

- **Counted only** where the block stood above the floor at the start of the interval, so that running dry is not read as restraint; later collapse or dropout is reported separately.

- **Against it:** an interval that reaches zero and excludes a fall of 10% or more. An interval wholly below zero that excludes such a fall supports the direction alone. The annex gives the whole table.

- **Competing explanations stated:** wet years, crop prices, and rules or subsidies that themselves reward pumping.

**H8, drought survival (ruled in, secondary).** A drought can be the trigger of a collapse, even a necessary one, without being its primary cause: the weakness came first. For a drought of n years, let M be the margin above the floor in the January it begins, g the yearly level change the block was already on course for (negative when sinking), and X the extra drain expected from the drought, lost inflow and added pumping together, all in feet. Predicted margin at the end of year j of the drought, with X(j) the extra drain accumulated by then:

> M(j) = M + j·g − X(j), j = 1, …, n

- **Predicted collapse** follows the registered definition: two successive Januaries with M(j) at or below zero. A positive margin at the end alone would miss a block that fell below the floor and came back.

- **What is known when.** A drought’s length and depth are known only afterwards. A forecast made before or during one uses only the rainfall already recorded, or a stated scenario. A result that uses the drought’s actual length and depth is labelled a conditional hindcast, as is the check that leaves out one drought at a time.

- **X is predicted, never read from the drought being tested.** Taken from that drought’s own levels, the rule would only restate the water balance and could not fail. X is estimated from the response of blocks to rainfall shortfall in earlier droughts, then frozen and tested on later ones.

- **Weakness first.** Among blocks with a similar margin, those already sinking before the drought collapse more often. Comparing at equal margin matters, since a thinner margin alone makes collapse likelier.

- **The weakened state, whatever caused it.** What blocks share going into a drought is the condition of having already been weakened, which can come from different sources: their own pumping, drawdown from neighbours, or an earlier drought never made up. Two things are recorded separately: how weakened the block was, and, where the records can show it, what weakened it. Prediction: at equal margin and path, blocks collapse at similar rates whatever weakened them. If one source stands out, the kind of weakening matters too. Sources that cannot be established are left undetermined.

- **Rival rule:** margin alone, with g set to zero. H8 adds something only if the path g improves on it.

- **Two kinds of collapse, reported separately:** a recovery cut short (g at or above zero before the drought) and a decline sped up (g below zero). What would have happened without the drought is estimated from the earlier path and labelled an estimate.

- **Reading for the tracker.** Warnings on sinking blocks before the drought are compatible with reading the weakness underneath. Warnings that appear only once a drought is under way are compatible with reading weather.

- **Anchors are recorded, not added to the margin:** imported or recharged water, substituted surface water, and support that lets pumping stop (rest payments, crop insurance). A block that survives with one is reported apart from a block that survives without. An anchor is a stabilizer through a transition; where decline resumes once it ends, or it must be renewed indefinitely, the pattern is reported as compatible with overanchoring.

- **Droughts** are defined from rainfall records alone, by a rule fixed on December 24 before any rainfall figure was read: a run of years each in the driest third of the climate division’s 1901 to 2000 record, with at least one in the driest fifth, ending with the first year above the driest third. Survivors and collapses are both included.

- **Several droughts.** Each is predicted only from earlier ones; a second check leaves out one at a time. Different severities trace how the drain grows as rain falls short. Few droughts exist, so the result is exploratory in strength.

**Droughts found (rainfall only, December 24).** Source: NOAA climate-division precipitation, calendar years 1901 to 2025, retrieved December 24, 2026 through a blind agent. The record and script are in data/rainfall and src/find_droughts.py. Shortfall is the yearly average against each division’s 1901 to 2000 mean.

| **Division**  | **Late 1980s and 1990s**  | **Early 2000s** | **Early 2010s** | **Early 2020s** |
|---------------|---------------------------|-----------------|-----------------|-----------------|
| Southwest     | None                      | 2002: 24%       | 2010–2012: 24%  | 2022: 42%       |
| West Central  | 1988: 21%                 | 2002–2003: 23%  | 2012: 38%       | 2022: 45%       |
| Northwest     | None                      | 2002–2003: 33%  | 2012–2013: 27%  | 2020–2022: 27%  |
| South Central | 1988: 29%                 | None            | 2011–2012: 27%  | 2022: 25%       |
| Central       | 1988–1989: 26%; 1994: 23% | None            | 2012: 31%       | None            |

- **Use.** Droughts of the 1980s fall before pumping was quality-checked and serve only as a side check. The main sequence estimates on the early 2000s, tests on the early 2010s, then estimates on both and tests on the early 2020s.

- **Contrast built into the record.** In 2011 the Southwest was about 36% short while West Central had normal rain, so the same calendar year supplies drought and non-drought blocks.

- **Near ties** within a quarter inch of a threshold are run both ways and the rule is left as fixed. Two matter: 2010 in the Southwest (inside by 0.01 inch) and 1994 in South Central (outside by 0.01 inch).

- **Frozen values.** NOAA revises its two most recent years monthly, so the series as retrieved is the one used.

- **Kept apart from the headline.** Nothing estimated here changes the tracker’s floor, flag or settings.

**H9, divergence and whether a change lasts (ruled in, secondary).** The headline forecast reads water, pumping and resource debt, and carries a change in pumping forward without asking what holds it. H9 asks whether the relation between the official and operational accounts tells lasting changes from passing ones. Example: two blocks 8 feet above the floor both take in 1 foot a year and cut pumping from 3 feet to 1.5. In one a binding order says 1.5; in the other the right still allows 4. Their water and pumping records are identical on the day of the forecast.

- **When it applies:** at changing sites. At steady sites the H9 forecast is the headline forecast. Everything below uses only limits, enforcement terms and reported use known at the cutoff.

- **Limit per year:** the ceiling itself for a yearly maximum; for a multi-year total, the amount still unused divided by the years left in the period.

- **Paper cut** (checked first): use in the last two known years broke the limit in force, a yearly maximum exceeded or a running total overspent. Pumping is carried forward as in the headline and the breach is recorded.

- **Bound cut:** r is at or below 0.80, no breach, and the limit per year is at or below 110% of mean pumping in the last two years. Pumping is carried forward as in the headline, within the limit.

- **Unbound cut:** r is at or below 0.80, no breach, and it is known that no such limit exists. Projected pumping returns to its earlier level over two years: Q(t − 1 + j) = Q_recent + min(j/2, 1)·(Q_earlier − Q_recent), j = 1 to 5, with the two means of section 4.10.

- **Rising pumping:** carried forward as in the headline, within any enforced limit.

- **Staying within a limit:** a yearly maximum caps each projected year. A multi-year total caps the sum: if the projection would overspend what is left, its remaining years in the period are scaled down by one common factor. When a period ends inside the horizon, a successor known at the cutoff is used; otherwise the same terms are assumed to continue, with a sensitivity run in which they lapse.

- **Flex account (ruled):** a Kansas option that replaces a right’s yearly limit, for up to five years, with one total and no cap on any single year; the yearly limit then returns. The total binds until the account ends. After that, use climbs back over two years towards its earlier level and never above the returning yearly limit. Reason: a squeeze in an account’s last years is temporary and should not pass for a lasting cut. Example: with a yearly limit of 100 and a total of 500, use of 160, 160, 60 and 60 leaves 60 for the last year; projected use is 60, then 92, then 100. A sensitivity run lets the cut persist, and both results are reported.

- **Flex account not visible (ruled):** where a right could hold an account and the records cannot show it, use above the yearly limit is never recorded as a breach. Reason: that use may have been lawful. To lose as few sites as possible, doubt is confined to where it matters:

  - It arises only if use passed the yearly limit, or is missing, in the last five years. Otherwise an account holding the full total could be no tighter than the yearly limit.

  - It does not arise before the 2001 law, or for rights shown to be ineligible, such as those under a conflicting control-area order.

  - The forecast is run under every possible reading: the yearly limit broken, the account finished, or an account opened in each of the last four years. Where all give the same warning the site stays in; where they differ it leaves the H9 comparison alone, never the headline test. The number left out is reported.

- **Unknown limit:** known absence of a limit is distinct from a missing record. Where the limit is unknown, H9 is not run.

- **Too few known years:** where fewer than three of the last five years are known, no projection is made and H9 is not run.

- **Nothing is fitted to outcomes.**

- **Comparison:** R7, R7L, the headline tracker and the tracker reading divergence, on identical changing block-years where all four and the outcome are available. These scores are reported and decide nothing (ruled December 29), since on invented aquifers caution alone met the earlier rule. The annex sets two questions, each with its own verdict.

- **Meta layer:** whether the limit is at or below the scientific advice is reported beside each case, at the scale the advice allows.

- **What would count against it:** an interval that reaches zero and excludes a difference of 10 points or more, with every block lost from view counted for the prediction (annex, section 2). If a dummy version that distrusts every cut, without reading the official account, does as well, the gain in forecasting stays not yet known, since the trials show that a real but moderate gain is often missed.

- **Why the dummy is needed.** Distrusting a cut raises the hit rate by caution alone. On invented aquifers the dummy scored slightly above H9 on the simple yes-or-no flag. With caution set aside, by comparing how well each version sorts sites that collapse from sites that do not, H9 did better once a quarter or more of unbound cuts rebounded, and the lead grew with that share. Both comparisons are therefore reported, and H9 is credited to divergence only on the second.

- **Standing:** secondary, whether or not earlier authorized quantities can be had. It never changes the headline.

**Reciprocal comparison group (ruled in).** Blocks that pump actively while their own level and their neighbours’ levels hold steady. Label: compatible with reciprocity over the early window, since inflow could still be drawn from beyond the neighbours observed. Every threshold is set in numbers before classification. Three rules keep it informative:

- **Membership is read from measured levels and the presence of pumping alone,** over a registered early window, and never from the tracker’s coverage. A block with pumping below fitted inflow cannot cross break-even, so choosing members that way would make the tracker quiet by construction.

- **Readings come only from later years:** the tracker’s false-alarm rate over windows known to be negative, whether members stay steady, and the divergence between official, operational and meta layers. The test pairs healthy blocks in healthy groups with healthy blocks in mixed groups (ruled December 29, `well_annex_reciprocal_group.md`).

- **Too few members:** the group is described, never tested. The minimum number is set with the simulation, before any count is seen.

No hypothesis rests on another’s adequacy. Authorized quantities may greatly exceed use. Use below a limit is recorded as direction, never as harmful extraction.

**Resource debt attribution (specification section 9.5).** M1 is derived from the same level-and-pumping balance as the tracker’s renewal (checked), so advice and renewal would nearly coincide and almost all resource debt would be assigned to “limit beyond the advice” by construction. The three-layer attribution is therefore not run with M1. It waits for a messenger with independent inputs; until then the two-channel form is used and labelled.

# 6. Blind checks: done and remaining

The check of December 24 used 40 page reads, no search engine and no data query, and reported no water level, pumping amount or legal quantity. That agent is excluded from design decisions. Still open:

- **Answered (Geological Survey, December 27, second reply):** corrections to pumping overwrite the first figure in the database. Several dated downloads, perhaps 5 to 10 years back, have been offered. They hold real pumping figures, so they are read only by script, after the rules that use them are fixed.

- **Answered (same reply):** the Survey keeps all its old maps and data, which supports dated editions for the meta layer. The bedrock map will not be fully updated from the airborne surveys for at least a couple of years.

- **Answered in part (same reply):** the database is believed to hold only today’s authorized quantities and rates; past ones probably survive in electronic files (kind 1). By inference, a flex account that has ended may not be visible either, so the rule for hidden accounts (section 5) stays needed. The Division of Water Resources was asked on December 19 whether past quantities can be obtained. If they cannot, H9 can run only where dated public orders set the limits; that choice is not made yet.

- **Answered (Geological Survey, December 27):** the network has 1,386 wells, of which 1,128 have ten or more consecutive winter readings. Most should have a bedrock depth, since a log has been required for wells drilled since the mid-1970s; the exact number is still to count. The bedrock surface comes mainly from drillers’ logs with geophysical logs and is being refined with airborne surveys, so one dated version is fixed and used throughout. New January readings are first posted as provisional.

- **Answered (Geological Survey, December 27):** flex accounts are term permits, coded “MF” in the water right qualifier field of the rights database. Still open: whether the code and dates stay on record after an account ends.

- What logs exist near each network well: geologists’ test holes, geophysical logs, drillers’ logs with usable layers? (Counts only.)

- How completely are yield, depth and use filled in on drillers’ reports? (Counts only.)

- How many cutback orders exist, with what enforcement terms, and are voluntary plans posted?

- Are conservation retirements dated by water right? The administrative history of each right is the likely source.

- Who sits on the regional advisory committees, a further swing-vote candidate?

- For each kind of right and order, is the limit a yearly maximum or a total over several years?

- How many changing sites are there? (One pooled count, after the cut-offs are fixed.)

# 7. Order of work

- Rulings 1 to 6, the switching rule, H7, H8, H9, the gate for beating R7 and the reciprocal comparison group: done.

- Technical reviews of draft 2: done, folded in (section 8). A confirming review of draft 6: done.

- The remaining checks of section 6; then the protocol is registered; then the floor H\* and the other calibrated figures are computed by scripts that report pooled results only; then the counts; then the scores.

- The repository RICD-Well opens with its blindness rules and exposure record, including the browser scout’s exclusion from decisions on the Pawnee Valley area.

- The simulation of section 4.5, to its own specification: done.

**Stopping rule.** If pumping records prove undated and unrecoverable within the project’s means, or a power gate fails, the finding is reported with its kind and the work moves to Texas, then reservoirs.

# 8. Corrections made after the technical reviews

- **Errors corrected:** the trend comparator on the shifted scale (4.2); the date of the earliest crossing (4.3); the claim that the residual sum stays near zero in every draw (4.3); the restriction of the windfall diagnostic (4.3); under-reporting said always to bias both coefficients (4.1); the one-year step back for late pumping (4.6); the claim that fixed weights make the simulation fair (4.5); the claim that clusters fully remove dependence (4.7).

- **Made precise:** units, error covariance, minimum record, signed reserve, outcome states, two simulation parts, separate physical and ledger states, treatment of dropped wells.

- **Not adopted as worded:** resuming predictions in the year recovery is confirmed. The general rule of December 18 also requires a fresh five-year record, which was not in the documents reviewed.

- **Shown:** the example records of section 4.4, now printed with their inputs and results.

- **After the confirming review of draft 6:** the floor’s two measurement gates and tie rule; historical and retrospective forecasts kept apart; the terms of the σ√n statement; formal against practised enforcement; the executable form of section 4.9. The review reproduced all five records of section 4.4.

- **After the first trial of the simulation code (exploratory, invented aquifers only):** specific yield taken from site evidence; pumping held at its five-year mean; a pumping step-up world; the dummy version for H9; resource debt named in full throughout.

- **After the review of the simulation specification:** the straight-line rival; the distance measure; edge cases of the changing-site ratio; survival through a drought against survival at its end; multi-year limits in H9.

- **After the second blind check:** flex accounts in H9 (ruled December 26). Their terms were read from the statute (K.S.A. 82a-736) by a separate agent; the rights database identifies them by a code (section 6).

- **After the full simulation (December 27, invented aquifers only):** a lead counted at steady sites (4.5). On central settings the tracker scored 0.836, the straight line 0.802 and the percentage trend 0.732. The margin-only version scored 0.840, as the proposition of section 4 leads one to expect: in an aquifer the ledger and the current margin carry nearly the same information, so Well tests the balance of work against renewal and does not test the ledger’s own contribution. The comparison that decides whether reading divergence helps was missing from that run and is run separately.

- **After the Geological Survey’s reply (December 27):** the source of specific yield (4.1) and the answers recorded in section 6.

- **After the Geological Survey’s second reply (December 27):** corrected pumping in the headline, with its safeguard (4.6).

- **After the check of the drillers’ files (December 27):** the floor found from groups of wells (ruling 2). Only column names, rock-type labels and counts were seen.

- **After the measured floor was specified (December 27):** individual floors reported either way; the switching band moved to the measured floor; dated copies of the pumping data.

- **After the question of how to learn the individual floors (December 27):** ten rounds in place of a single held-out half; the table of specific yields by material.

- **After the review of the registration protocol (December 27):** the comparison with the Nebraska guide; the remark attributed to Johnson; values for caliche and cemented ground; the effect of small pumps on the two floor methods; the band of the floor contest, now drawn in each round; the projection window in calendar years; reference sites of R5; resampling in squares; the count of separate events; the exceptions to the input-date rule, without which no forecast could have entered the headline.

- **After the secondary rules were tried on invented wells (December 29):** grouping by need; the reciprocal group compared by pairs and at five looks; five years in place of two for H4, read five years later; binding limits measured against use before the loss began; H7 compared inside each area with a control in time; H9 split into two questions; H6 widened. In each case the earlier wording could support a false hypothesis or judge a working well as collapsed.

- **After the third technical review (December 30):** the need of a site dated, so that no forecast reads a later year; stricter support for a floor; one contest for each group of need; logs that overlap, break off or repeat; neighbouring logs that must stay hidden in the test; H4 read by place and by right; H6 without a verdict below the headline’s bar, with all of Kansas as a second set and six projected years; H7’s names and its check; in H2 and H5, cuts held against the larger of early and recent use; in H9, blocks lost from view counted against the prediction; verdicts that cannot overlap; and intervals made for few squares.

- **For the general specification’s next revision:** a trend rival that suits how the reserve declines, a constant amount or a constant share, chosen for each adapter; comparators must receive the physical reserve when an adapter passes a shifted one, and section 9.3 should acknowledge that a measured reserve’s residual includes measurement error.

- **After the fourth technical review (December 30):** the test that a floor is real, now judged by townships that had no part in choosing it; the interval of shares from unequal units; the same list of sites for every step; the rules of H2, H5, H7, H9 and the reciprocal group where cases are lost or a yardstick decides the answer. The rulings are unchanged.

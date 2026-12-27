# RICD-Well: simulation specification, version 0.6

Version 0.6, December 27, 2026. Replaces version 0.5, with two changes: the go-ahead counts a lead at steady sites (Q2, sections 4.1, 4.3, 4.4 and 5), and the sorting comparison for H9 is defined and given its own program (section 3). Part A is unchanged, and the full run of December 26 stands. Implements sections 4.5, 4.7, 4.10 and H9 of the RICD-Well design, draft 15, on the C-CT computation specification v0.3. Every aquifer here is invented. No Kansas record is read, and no number below is an estimate for Kansas. H8 is outside this version.

# 1. Questions

- **Q1.** How often do the tracker and the trend rivals differ, in which kinds of aquifer, and which is right?

- **Q2.** Given enough collapses, how many changing sites and separate events give an 80% chance that the tracker scores above the stronger trend rival on all sites, when its true advantage is ΔJ = 0.04 at changing sites and 0.02 at steady ones? The same answer is given for 0.10, the figure planned for in version 0.3.

- **Q3.** From how many years does the fit give adequate intervals for renewal and the right above/below status? Crossing, distance and flag errors are reported beside it.

- **Q4.** When does reading divergence (H9) improve the forecast?

- **Q5.** Do intervals from the cluster resampling cover as they should, and how few separate events is too few?

# 2. Conventions

- **Units.** Levels, pumping and inflow are in feet of thickness a year at the block’s true starting specific yield, with unit block area. The fit receives pumping in volume (feet times true S) and never receives S.

- **Indexing.** 35 yearly flows, years 0 to 34; 36 Januaries, 0 to 35. A forecast at January t sees flows 0 to t − 1 and Januaries 0 to t. Its horizon is Januaries t + 1 to t + 5, with t + 6 only to confirm. Forecasts run at t = 12 to 29.

- **Terms.** Hit rate TPR, false-alarm rate FPR, J = TPR − FPR. The illustrative floor is 30 feet.

- **R7** is the logarithmic rival of the computation specification. **R7L** is the straight-line rival of the design’s section 4.7. Both are binding.

# 3. Part A: invented aquifers

## 3.1 The true process

> h(y+1) = h(y) + \[E(y) − Q(y)\]·S(0)/S(y), E(y) = Ē(y) + u(y)

S(y) = S(0) except in A17: a change in S alters how far the level moves for a given net flow, and the level itself is not restated. u(y) = τ·\[√ω·c(y) + √(1 − ω)·b(y)\], where c is shared by the cluster and b belongs to the block, both stationary first-order autoregressions with unit variance and correlation φ. Pumping is

> Q(y) = Q\*(y) · exp(−κ·u(y)/τ + v(y)), v normal, standard deviation 0.10

then capped where a limit is followed. Q\* is the deliberate path set by the world.

## 3.2 What is recorded

- **January level:** true level plus independent error of standard deviation σ_h.

- **Pumping:** true, unless the world alters it.

- **Limits:** kind, amount, start year and, for a multi-year total, the period. Every block starts with a yearly maximum of 1.1 to 2 times its starting pumping. New limits are, with equal chance, a yearly maximum or a total over successive five-year periods. Whether a limit will be followed later is a generating setting and is never passed to a predictor.

- **Rainfall index:** u(y)/τ plus independent normal noise of standard deviation 0.75, which gives a correlation of 0.8.

## 3.3 Ranges, drawn for each block, uniform unless stated

| **Quantity**        | **Range**                      | **Levels run as a grid** |
|---------------------|--------------------------------|--------------------------|
| Starting level      | 35 to 90 feet                  |                          |
| Mean inflow Ē       | 0.2 to 1.5 feet a year         | Zero and negative in A10 |
| Starting pumping    | 1 to 4 times Ē, at most 4 feet |                          |
| Yearly variation τ  |                                | 0.2, 0.5, 0.8 feet       |
| Correlation φ       |                                | 0, 0.4                   |
| Common share ω      |                                | 0, 0.5, 0.8              |
| Dry-year response κ |                                | 0, 0.10, 0.25            |
| Level error σ_h     |                                | 0.05, 0.2, 0.5 feet      |
| Specific yield S    | 0.05 to 0.25                   |                          |

Central case: τ = 0.5, φ = 0, ω = 0.5, κ = 0.10, σ_h = 0.2. Other levels are run one at a time around it.

**Site estimates of S (added December 24, 2026, before the full run).** The published map of specific yield is coarse, so three more conditions double the error of the site estimates from 0.25 to 0.5: once with the forecaster told the larger error; once with it still told 0.25; and once with it told, and with 80% of the error variance shared by neighbouring blocks, as on a coarse map. Every other draw is the same as in the central case.

## 3.4 Worlds

Changes begin in a year drawn from 8 to 24 unless stated, separately for each block.

|     | **World**                       | **What changes**                                                                                                                                                                                                        |
|-----|---------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| A1  | Steady                          | Nothing                                                                                                                                                                                                                 |
| A2  | Pumping rising                  | Q\* up 3% a year from the change year                                                                                                                                                                                   |
| A3  | Cut that holds                  | Q\* down 30 to 60% at once under a new limit equal to the new Q\* (yearly) or five times it (five-year total). Realized pumping is capped at the limit after weather and noise; for a total, at the amount still unused |
| A4  | Cut that rebounds               | The same cut, with no new limit. The return starts 2 to 5 years later and reaches the old Q\* over two years in equal steps                                                                                             |
| A5  | Unbound cut that lasts          | The same cut, with no new limit; it stays                                                                                                                                                                               |
| A6  | Paper cut                       | A new limit as in A3; Q\* unchanged and no cap                                                                                                                                                                          |
| A7  | Wet run, then dry               | Ē plus 1.5τ for 4 to 8 years from a year drawn from 8 to 20, then minus 1τ for as long, then back                                                                                                                       |
| A8  | Lasting gain; lasting decline   | Ē up by half; Ē down by half (two arms)                                                                                                                                                                                 |
| A9  | Paired futures                  | Ē up by half from year 14. In one member it lasts; in the other it returns to its old value from year 20. All other draws are shared. Scored only at the forecast t = 20                                                |
| A10 | Zero or negative net inflow     | Ē from −0.5 to 0. Pumping is drawn as in the central case from a separate inflow draw, so it stays positive                                                                                                             |
| A11 | Nearly constant pumping         | κ = 0 and v with standard deviation 0.02                                                                                                                                                                                |
| A12 | Misreported pumping             | Three arms: 0.8 of the true amount; true amount less 0.3 feet, never below zero; share falling in a straight line from 1.0 to 0.7                                                                                       |
| A13 | Corrected figures               | Each report has a 10% chance of a later correction by a factor from 0.7 to 1.3, published 1 to 3 years after. Three arms: first figures; the version available at each cutoff; final figures                            |
| A14 | Vanishing wells                 | Yearly chance of leaving 1%, or 25% after a January at or below the floor                                                                                                                                               |
| A15 | Missing records                 | 10% of pumping years and 5% of Januaries absent at random                                                                                                                                                               |
| A16 | Centre well unlike its block    | Recorded level carries an extra error: first-order autoregression, correlation 0.8, standard deviation 0.5 feet                                                                                                         |
| A17 | Wrong site estimate; S changing | Site estimates all 40% high; S falling in a straight line by 30% over the record (two arms)                                                                                                                             |
| A18 | Failing wells                   | Q is multiplied by max(0.2, (h − 18)/18) whenever h is below 36 feet                                                                                                                                                    |
| A19 | Pumping steps up                | Q\* up 30 to 60% at once. Needed because the 3% a year of A2 never moves pumping by 20% in five years, so A2 is not a true change under section 3.7                                                                     |

**Expected to tie or favour a rival:** A1, the lasting gain in A8, A16. **Expected to favour the tracker:** A2, A3, A5, A7. **Expected to hurt the headline tracker:** A4, where it trusts a cut that does not last. **Expected to hurt the H9 version:** A5, where it distrusts a cut that does. These are written down so that a contrary result is visible. No world is dropped or reweighted after a run.

## 3.5 Layout of a run

200 blocks in 25 clusters of 8. 200 repeats of each world in the central case, 100 at each other level. NumPy SeedSequence with seed 20261224 and PCG64, with identifiable spawned streams for world, repeat, cluster, block and purpose.

## 3.6 What runs on each forecast

- **Fit:** the design’s section 4.1. Each block has an independent site estimate of S, the truth times a log-normal error of 0.25, and 500 draws of S are taken around it with the same stated error. S is never updated by the pumping record. Given each S: τ on a grid of 20 points, uniform on 0.05 to 1.5 feet; σ_h known; a flat prior on a, integrated exactly. For a missing interval the matching rows and columns of the full covariance are removed. Ten complete intervals are required, except in 3.8. Site errors of 0.10 and 0.40, and estimates all 30% high or low, are run as sensitivity.

- **Projection:** pumping and renewal each held at their mean over the last five years with both known, at least three.

- **Tracker:** the full computation of the C-CT specification, sections 3 to 7, draw by draw.

- **R7, R7L** on recorded thickness.

- **H9 version:** the design’s rules for H9.

- **H9 dummy:** the same rules with every limit marked as absent, so all cuts are distrusted and the official account is never read. H9 shows the value of divergence only where it does better than this dummy.

- **Margin-only version:** pumping and renewal projected separately from the current margin, with no episode.

- **Windfall-credit version:** as in section 9.3 of the C-CT specification, with the episode kept.

- **Benchmarks:** the tracker given true yearly inflow through the cutoff; and the tracker given the generating mean inflow in force at the cutoff. Neither sees later inflow or a later change.

- **Outcome:** two Januaries at or below the floor, dated to the first, on recorded levels; on true levels as a second reading. The first-dip, recovery and dropout rules of the design apply.

## 3.7 Changing sites

**Observed:** the ratio r of the design’s section 4.10, at 0.90/1.11, 0.80/1.25 and 0.70/1.43. **True:** Q\* has moved by at least 20%, by decision, from its value five years earlier; this counts cuts, lasting rises and deliberate returns, and lapses once five years have passed. Weather swings (v, κ·u) and failing wells (A18) are labelled separately and never count as true change. For each pair of cut-offs the report gives TPR, FPR and J for marking true change, and how often weather or failure is marked as change.

## 3.8 Length of record

Minimum fits of 8, 10, 12, 15 and 20 intervals are compared at the same forecasts, t = 20 to 29, in worlds A1 to A6 of the central case only, which is all the decision in section 5 uses. Two arms: only the fit is shortened to the most recent intervals; or both the fit and the ledger are.

## 3.9 Reported for each world and level

- TPR, FPR and J for every version, on all sites, changing sites and steady sites; ΔJ against R7 and against R7L with paired intervals; the chance of scoring above both.

- Block-years where the flags differ, split by which was right.

- Error, 90% interval coverage and interval width for E. In worlds where mean inflow changes, recovery is given against the mean over the record and against the mean in force at the cutoff.

- Share of correct above/below status; error in crossing year and distance; agreement of the flag with each benchmark.

- Spread of the accumulated residual against the margin.

- For H9 and its dummy, at sites where pumping was cut: hit rate and false-alarm rate, and sorting ability, the chance that a site that collapses is ranked above one that does not. Sorting ability is unaffected by a version simply being more cautious.

- **How sorting is measured (src/well_divergence.py):** the forecasts are those of worlds A3, A4 and A5 in the central case, 200 repeats, at scored sites with r at or below 0.80. Each version is ranked by the lowest margin above the floor it projects over the five Januaries, in feet, as the median over draws. A3 (cuts held by a limit) is always included; A4 (unbound cuts that rebound) and A5 (unbound cuts that last) are mixed as the share that rebounds runs over 0, 0.1, …, 1. Results without A3 are shown beside it: with only unbound cuts the official account says the same thing at every site, so a tie with the dummy is expected there. H9 minus each other version is given with a 95% interval from 2,000 resamples of whole aquifers. **Rule, fixed before the run:** reading divergence is said to help at a given share only where the interval for H9 minus the dummy lies wholly above zero.

- For H9: ΔJ against the headline tracker, the dummy and both rivals as the share of unbound cuts that rebound runs over 0, 0.1, …, 1, mixing A4 and A5. Rates are computed from pooled counts, never by averaging J. All versions are scored on identical block-years.

- Unscored block-years by reason. Failed and unscorable runs stay in the denominator of every unconditional chance of success and count as not passing. TPR, FPR and coverage keep their own denominators, with unavailable results counted beside them.

# 4. Part B: how much evidence is needed

Part B draws flags directly, with the stronger trend rival as the comparator. Its results are conditional on the number of collapses. The chance of reaching that number is left until the blind counts exist and is never claimed here.

## 4.1 Cohort

- 200, 400 or 1,000 blocks (central 400) in clusters of 8, each with 18 yearly forecasts, t = 1 to 18.

- D collapsing blocks: 10, 20, 40, 80 or 160, never more than half the blocks. G separate events: 3, 5, 10 or 20, never more than D.

- **For the planned lead of 0.04:** 400, 1,000 or 2,000 blocks; D = 40, 80, 160, 320, 480, 640 or 960, never more than half the blocks; G = 5, 10, 20 or 40. A smaller lead takes more collapses to detect, so the range reaches further.

- **For the go-ahead:** 200, 400, 1,000 or 2,000 blocks; D = 20, 40, 80, 160 or 320; G = 5, 10, 20 or 40; the same limits.

- Event sizes equal, as nearly as whole numbers allow (central); or one event holding half of the collapses.

- Each event starts in a cluster drawn without replacement and spills into the next cluster with free blocks when its own is full. Clusters joined by one event form one resampling unit.

- Each event has a year drawn from 2 to 21, and each of its blocks collapses 0, 1 or 2 years later with equal chance. A forecast is positive if the collapse falls in its next five years. A block leaves the risk set in its collapse year and does not return.

## 4.2 Changing status

Drawn for each block from a hidden first-order autoregression with yearly correlation 0.8, cut at the level that gives the required share. The share among negative forecasts is 5, 10, 20, 30 or 50% (central 20). The share among positive forecasts is equal to it (central), half of it, or twice it up to 80%. The overall advantage is p₊·ΔTPR − p₋·ΔFPR over changing sites, and is reported for each case.

## 4.3 Flags

> x(k,i,t) = √ρ·c(k,g) + √(1 − ρ)·e(k,i,t), k = 1, 2, independent of each other
>
> z₁ = x(1), z₂ = r·x(1) + √(1 − r²)·x(2), flag when z \> Φ⁻¹(1 − p)

z₁ belongs to the rival and z₂ to the tracker. c is one normal draw per group g: the event for blocks that collapse in it, the cluster for all others, so survivors share effects too. e is a stationary first-order autoregression over years with unit variance and correlation 0.5. ρ = 0, 0.3 or 0.6 is a correlation of the hidden values, not of the flags. Both z are standard normal in every year, so each flag has exactly its stated rate p, which depends on the outcome and on changing status. For each combination of outcome and status, r is solved once by bisection so that the two flags agree with the stated probability q, and the r of the current combination is used in each year.

- **Possible values:** q must lie between \|1 − p₁ − p₂\| and 1 − \|p₁ − p₂\|. Combinations outside are left out and listed, never adjusted.

- **Steady sites:** rival at TPR 0.60 and FPR 0.20. Tracker at 0.62 and 0.20 for the go-ahead (ΔJ = 0.02); at 0.634 and 0.20 beside it (ΔJ = 0.034, the lead the full run measured); at the rival’s own rates in the cases of versions 0.3 to 0.5. q = 0.95.

- **Changing sites:** rival at TPR 0.50 and FPR 0.20. Tracker at 0.54 and 0.20 (planned lead, ΔJ = 0.04); at 0.52 and 0.18 (the same ΔJ); at 0.60 and 0.20 (central for the sensitivity cases, ΔJ = 0.10); at 0.55 and 0.15 (also 0.10); and at TPR 0.50, 0.70 and 0.80 with FPR 0.20 (ΔJ = 0, 0.20 and 0.30). q among positives 0.5, 0.7 (central) or 0.85; among negatives 0.7 (central) or 0.85.

- **Clearing R1:** a separate run on all sites at TPR 0.50 with FPR 0.20 and at TPR 0.60 with FPR 0.30.

## 4.4 Runs and results

Full crossing of D, G and the changing share, with everything else central; then one departure at a time at D = 40, G = 10 and share 20%. At the planned lead: full crossing of blocks, D, G and changing shares of 10, 20, 30 and 50%, then ρ = 0 and 0.6 and the second operating point at 1,000 blocks, D = 320, G = 20 and share 50%. For the go-ahead: full crossing of blocks, D, G and changing shares of 5, 10, 20, 30 and 50%, with ΔJ = 0.04 at changing and 0.02 at steady sites; then ρ = 0 and 0.6, unequal events, and q = 0.85 for each outcome, at 1,000 blocks, D = 80, G = 20 and share 10%; then ΔJ = 0.034 at steady sites on a smaller crossing. 2,000 repeats of each case. Paired resampling of the units with 1,000 resamples; the final test uses 10,000.

**Reported:** the chance that the tracker scores above the rival; that the interval lies wholly above zero; that R1 is cleared; their joint chance; the true coverage of the 95% interval for ΔJ; and the numbers of changing blocks, changing forecasts and collapsing changing blocks. At ΔJ = 0 the first figure shows how often luck alone produces a win.

# 5. Decisions the results feed

| **Decision**            | **Rule, fixed now**                                                                                                                                                                                                                                                                                                                       |
|-------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Go-ahead for Kansas | At ρ = 0.3, with ΔJ = 0.04 at changing and 0.02 at steady sites: for each changing share, the smallest combinations of blocks, collapses and events that reach an 80% chance of scoring above the rival. The blind counts must meet or pass one such combination at the run shares on both sides of the changing share found, and include the minimum number of separate events (20). A share above 50% is no go-ahead. Shares are kept apart because, once steady sites carry a lead, more changing sites no longer mean an easier test. Requirements at a steady-site tie and at 0.034, and results at ρ = 0 and 0.6, are shown beside it and do not decide. |
| Minimum separate events | The smallest number at which the 95% interval covers the true ΔJ at least 92% of the time in the central case. ρ = 0.6 and unequal events are shown as sensitivity.                                                                                                                                                                       |
| Minimum record          | The shortest record, with only the fit shortened, at which 90% intervals for E cover at least 85% of the time and the status is right in at least 80% of years, pooled over worlds A1 to A6 in the central case, where mean inflow is constant. It establishes adequate renewal and status and nothing further.                           |
| Changing-site cut-offs  | The pair with the highest J for marking true change.                                                                                                                                                                                                                                                                                      |
| Collapse minimum        | Ten, or the go-ahead figure if larger.                                                                                                                                                                                                                                                                                                    |

**Why 0.04 (ruled December 26, before the full run):** The confirmed first trials showed a lead of about 4 in 100 at changing sites. Planning for 10 could approve a test too small to detect the lead actually seen, so that a working tracker could lose by chance. Planning for 4 makes a go-ahead mean that the test can detect it. The figure stays fixed whatever lead the full run measures; the measured lead is reported beside it.

If no case reaches 80%, or the requirement is out of reach, the finding is that this design cannot tell the forecasters apart in such a place. It is not evidence about the theory.

# 6. Checks before any full run

- The five records of the design’s section 4.4 reproduce to 0.1 foot, for the tracker, R7 and R7L.

- The identity of section 5.3 of the C-CT specification holds to 10⁻⁹ of the reserve’s scale on every draw with a defined distance. A violation stops the program. Undefined distances are counted, never set to zero.

- No noise, constant inflow, S known: the posterior mean of renewal equals the truth to numerical tolerance. Single draws keep their spread.

- A1 without noise, S and E known, episode active: the tracker reproduces the exact straight-line balance; R7L gives the same projected levels and flag; R7 reproduces its own logarithmic trend, and its differences are listed as legitimate.

- The two members of an A9 pair receive identical flags at t = 20.

- Values dated after the cutoff are replaced with nonsense and no flag changes.

- A3: no recorded breach of a limit. A6: breaches occur.

- Part B: simulated rates and agreement match the stated ones within three standard errors; ΔJ = 0 with identical flags ties every time.

- **Fixed records,** each with a hand-worked answer: an isolated dip; a confirmed collapse; recovery and delayed return to scoring; an episode repaid and reopened; a missing year inside an episode; a block below the floor from the start; zero pumping with zero and with negative inflow; a five-year total overspent and one nearly spent; a flex account in its last year, visible and hidden. The report also says how often each arises in the worlds.

- **Second implementation:** written separately and plainly, without vectorizing. On 1,000 random records, the fixed records and saved draws, flags, coverage cases, crossings and episode boundaries agree exactly, and readings to 10⁻⁹ of scale.

- **Pilot:** 5 repeats a world, reporting the time taken and the time a full run would need.

# 7. Code

Python 3 with numpy and the standard library only. src/well_model.py (fit, tracker, rivals, H9, margin-only, windfall-credit, benchmarks); src/well_worlds.py (Part A); src/well_power.py (Part B); src/well_reference.py (the second implementation); src/well_checks.py (section 6); src/well_run.py (splits Part A by whole cells across machines and joins them, with the same result as an unsplit run). Settings sit at the top of each file. Posterior draws are reproduced from their seeds and saved only on request. Each run writes its settings, seed, versions and results to data/simulation as JSON and CSV. Production functions are vectorized over blocks and draws. Predictors are passed arrays already cut at the forecast date; outcomes and generating settings stay outside them.

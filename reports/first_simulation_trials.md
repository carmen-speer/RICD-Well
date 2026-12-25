# First trials on invented aquifers

**Exploratory. December 24, 2026.** Every aquifer here is invented and no Kansas record was read. These trials shaped the design, so they are leads; the full simulation, run to [specification 0.3](../protocols/well_simulation_specification_v0_3.md), is the test.

## Main result

The tracker scored above both trend rivals on aquifers it had never seen. The score is J, the hit rate minus the false-alarm rate, for collapses within five years.

| Forecaster | J |
|---|---|
| **Tracker (design draft 12)** | **0.83** |
| Straight line (R7L) | 0.80 |
| Percentage trend (R7) | 0.73 |

- It led in 11 of 12 kinds of aquifer, and pooled over all kinds under each of nine altered conditions (noisier levels, stronger response to dry years, better, worse or biased estimates of specific yield, and others).
- In 89% of single runs of 200 sites it scored above both rivals.
- At sites where pumping had changed it led the straight line by about 0.04.

## What made the difference

Two rules came out of these trials.

1. **Pumping is projected at its recent mean.** Extending the five-year trend turned a single cut into a continuing slide. The earlier rule scored 0.77 on the same aquifers, below the straight line.
2. **Specific yield comes from site evidence.** More is pumped in dry years, when less flows in. Learned from pumping, specific yield absorbed the drought: 90% intervals for renewal held the truth in 26 to 77% of cases, and in fewer as the record grew. With an independent site estimate they held it in about 89%.

## Resource debt and divergence

**Resource debt** is the water pumped beyond what flowed in. In an aquifer the January level already shows what past resource debt has used up, so adding up its history changed the score very little (0.831 with it and without it). The forecast works through the resource debt still to come.

**Divergence** adds what a level cannot show: whether anything official holds a change in pumping in place. At sites where pumping had been cut, the version that reads the official account sorted the sites that collapse from those that do not better than a dummy that distrusts every cut unread, once a quarter or more of unbound cuts rebounded.

| Share of unbound cuts that rebound | Best score, reading divergence | Best score, dummy |
|---|---|---|
| None | 0.905 | 0.900 |
| Half | 0.896 | 0.879 |
| All | 0.898 | 0.874 |

## Limits

- Where inflow drops for good, the straight line led (0.815 against 0.780), because the tracker keeps expecting the earlier inflow.
- The lead at changing sites is smaller than the 0.10 used in the go-ahead rule, so more sites are needed to show it.
- On simple yes-or-no flags the dummy scored slightly above the divergence version (0.87 against 0.85 when half of unbound cuts rebound), because caution alone raises the hit rate. The sorting comparison sets caution aside.
- The runs are small: 20 runs of 200 sites for each kind in the confirmation, 25 in the sorting comparison.

## How the confirmation was protected

The rule for choosing the averaging window was written before the first batch ([rule](../src/first_trials/rule_written_beforehand.txt)). Five and seven years tied within the stated margin, which selected five. The confirmation used new random seeds and nothing was changed after it. Full output: [`first_trials_confirmation.log`](../data/simulation/first_trials_confirmation.log). Scripts: [`src/first_trials/`](../src/first_trials/).

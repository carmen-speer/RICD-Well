# RICD-Well: annex for the forward test (H6)

Draft 1, December 29, 2026. Not registered. It fixes the rules of H6 before any outcome is read, and it never changes the headline. Where it is more exact than the design, it governs. Each rule is **ruled** or **technical** (for the second reviewer).

# 1. The question

Do forecasts frozen before a new period of limits begins come true? Nobody can know the answer when they are made.

# 2. The places (ruled December 29)

Every control area over the High Plains aquifer in Kansas whose new limits begin in 2028. The list closes when the forecasts are frozen, and an area whose order is not signed by then is left out. Known on December 29, 2026: the southwest Kansas control area named in the design, and two areas in northwest Kansas (Sheridan 6 and the district-wide area of district 4) that have requested terms for 2028 to 2032.

# 3. The freeze

- **Before January 1, 2028,** a public commit holds the forecasts, the code, the settings and a fingerprint (SHA-256) of every input.
- **What is forecast:** for every eligible block of those areas, whether it reaches the floor within the window. The tracker, R7, R7L and the version of H9 that reads the limit each give a forecast.
- **What may be read:** only what is known on the day of the freeze, with the protocol's rules on what counts as known. The new limits are read from the signed orders.
- **Window (technical, open for review).** The Januaries of 2029 to 2033, which close the years 2028 to 2032. The last January known at the freeze will be that of 2027, so the projection covers six years, one more than the headline's. The extra year uses the last known pumping.

# 4. Scoring

- **As in the headline:** Youden's J against R7 and R7L, a tie counting as failure, with the interval from whole squares.
- **Least evidence (technical, open for review):** ten collapses in at least five separate events, far below the 20 events the headline requires, so a verdict here is weaker than the headline's and is said to be. Below that, H6 is described: every forecast is listed beside what happened.
- **Also read:** H7's comparison for the same areas, and the first question of H9.
- **Nothing is refitted** after the freeze. An error found later is corrected in a second, labelled run, and the frozen one stays the result.
- **The result** can be read once the January 2033 levels are published.

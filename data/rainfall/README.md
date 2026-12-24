# Rainfall record

**Source.** NOAA National Centers for Environmental Information, Climate at a Glance, divisional time series: January to December precipitation in inches for five Kansas climate divisions (state code 14; divisions 1, 4, 5, 7 and 8), 1901 to 2025. Address pattern: `https://www.ncei.noaa.gov/access/monitoring/climate-at-a-glance/divisional/time-series/1407/pcp/12/12/1901-2025.csv`. Division names are the project's labels.

**Retrieved** December 24, 2026, by a separate blind agent through a page-reading tool, twice per division (CSV and JSON), then transcribed and checked for count and range. To be compared with NOAA's raw file before registration.

**Frozen.** NOAA refreshes its two most recent years monthly. The values here are the ones Well uses.

**Files.** `kansas_division_precipitation.csv` is the record. `droughts_found.csv` is written by [`src/find_droughts.py`](../../src/find_droughts.py), which states the rule. Years within a quarter inch of a threshold are listed as near ties and are run both ways.

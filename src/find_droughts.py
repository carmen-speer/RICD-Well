"""Find droughts from rainfall alone, by a rule fixed before any figure was read.

Rule (December 24, 2026): a drought is a run of calendar years in which every year
falls in the driest third of the climate division's own 1901-2000 record and at least
one falls in the driest fifth. It ends with the first year above the driest third.

Reads  data/rainfall/kansas_division_precipitation.csv
Writes data/rainfall/droughts_found.csv
"""
import csv
from pathlib import Path

import numpy as np

FOLDER = Path(__file__).resolve().parent.parent / "data" / "rainfall"
NEAR_TIE = 0.25  # inches; years this close to a threshold are run both ways


def load():
    series = {}
    with open(FOLDER / "kansas_division_precipitation.csv", newline="") as f:
        for row in csv.DictReader(f):
            key = (row["division_code"], row["division_name"])
            series.setdefault(key, {})[int(row["year"])] = float(row["precipitation_inches"])
    return series


def droughts(by_year):
    years = sorted(by_year)
    if years != list(range(years[0], years[-1] + 1)):
        raise ValueError("the rainfall record has a missing year")
    base = [by_year[y] for y in range(1901, 2001)]
    mean, third, fifth = np.mean(base), np.percentile(base, 100 / 3), np.percentile(base, 20)
    runs, run = [], []
    for y in years + [None]:
        if y is not None and by_year[y] <= third:
            run.append(y)
            continue
        if run and min(by_year[r] for r in run) <= fifth:
            runs.append(run)
        run = []
    return runs, mean, third, fifth


def main():
    with open(FOLDER / "droughts_found.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["division_code", "division_name", "first_year", "last_year", "years",
                      "mean_shortfall_inches", "mean_shortfall_percent", "near_tie_years"])
        for (code, name), by_year in load().items():
            runs, mean, third, fifth = droughts(by_year)
            for run in runs:
                short = mean - np.mean([by_year[y] for y in run])
                beside = [y for y in range(run[0] - 1, run[-1] + 2) if y in by_year]
                near = [y for y in beside
                        if min(abs(by_year[y] - third), abs(by_year[y] - fifth)) <= NEAR_TIE]
                out.writerow([code, name, run[0], run[-1], len(run), f"{short:.2f}",
                              f"{100 * short / mean:.0f}", " ".join(map(str, near))])


if __name__ == "__main__":
    main()

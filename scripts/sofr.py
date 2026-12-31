"""Export a realized two-level fit for the last contiguous SOFR window."""

import csv
import json
from datetime import date
from pathlib import Path

with Path("data/fred_h15_sofr_regimes.csv").open() as src:
    rows = [
        (date.fromisoformat(r["Date"]), float(r["SOFR"]) / 100)
        for r in csv.DictReader(src)
        if r["Date"].startswith("2026-12") and r["SOFR"]
    ]

base = rows[0][0]
change = date(2026, 12, 10)
book = {
    "market": {
        "grids": [{"knots": [0, (change - base).days / 365], "method": "MeetingSteps"}],
        "instruments": [],
    },
    "target": [],
    "initial": [0.04, 0.04],
}
for (a, rate), (b, _) in zip(rows, rows[1:]):
    period = {
        "start": (a - base).days / 365,
        "end": (b - base).days / 365,
        "accrual": (b - a).days / 360,
    }
    book["market"]["instruments"].append({"Deposit": {"curve": 0, "period": period}})
    book["target"].append(rate)

print(json.dumps(book, indent=2))

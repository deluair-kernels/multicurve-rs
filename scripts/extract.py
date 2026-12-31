"""Extract the 30-year era, retaining incomplete trading dates."""

import csv
import gzip
import sys

with gzip.open(sys.argv[1], "rt") as src, open("data/gsw.csv", "w", newline="") as dst:
    for _ in range(9):
        next(src)
    cols = ["Date"] + [f"SVENPY{i:02}" for i in range(1, 31)] + ["SVENY30"]
    writer = csv.DictWriter(dst, cols, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for row in csv.DictReader(src):
        if row["Date"] >= "1985-11-25":
            writer.writerow(row)

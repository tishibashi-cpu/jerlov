"""Transcribe Voss and Fry's (1984) Mueller matrix of ocean water.

Table VI of the paper (p. 4439), "Average Nonzero Matrix Elements and
Standard Deviations for the Ensemble of Samples": S12 = S21, S22 and
S33 = S44, each over S11, at 10 to 155 degrees in steps of 5, measured at
488 nm on samples from the Atlantic and Pacific Oceans and the Gulf of
Mexico. The standard deviations are the ensemble's (p. 4431).

No input file is needed: the table is a literal below, read from the
page image of the authors' scanned copy and checked against its text
layer, which gives 22 of the 30 rows whole; those agree digit for digit,
and the other 8 are the image's (DATA.md section 55, DECISIONS.md
section 151).

Voss, K. J. and Fry, E. S. (1984), "Measurement of the Mueller matrix for
ocean water", Appl. Opt. 23, 4427-4439, doi:10.1364/AO.23.004427; the
authors' copy is at
https://web3.physics.miami.edu/~voss/ken/RefPapers/002_V_a_F_A0_1984.pdf.
"""

import csv
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from _common import DATA_DIR, report

# angle, S12 and its standard deviation, S22 and its, S33 and its: as
# printed.
TABLE_VI = [
    ("10", "-0.02", "0.03", "0.98", "0.05", "0.97", "0.07"),
    ("15", "-0.03", "0.03", "0.97", "0.06", "0.97", "0.08"),
    ("20", "-0.05", "0.03", "0.96", "0.05", "0.96", "0.07"),
    ("25", "-0.08", "0.03", "0.95", "0.04", "0.96", "0.06"),
    ("30", "-0.11", "0.03", "0.94", "0.04", "0.92", "0.06"),
    ("35", "-0.16", "0.03", "0.93", "0.05", "0.90", "0.06"),
    ("40", "-0.20", "0.03", "0.92", "0.05", "0.89", "0.06"),
    ("45", "-0.25", "0.03", "0.91", "0.06", "0.84", "0.07"),
    ("50", "-0.31", "0.04", "0.89", "0.05", "0.80", "0.08"),
    ("55", "-0.37", "0.04", "0.86", "0.05", "0.75", "0.08"),
    ("60", "-0.43", "0.05", "0.85", "0.06", "0.68", "0.09"),
    ("65", "-0.49", "0.05", "0.82", "0.06", "0.60", "0.10"),
    ("70", "-0.55", "0.06", "0.78", "0.07", "0.51", "0.10"),
    ("75", "-0.60", "0.07", "0.76", "0.08", "0.41", "0.09"),
    ("80", "-0.62", "0.08", "0.72", "0.10", "0.30", "0.10"),
    ("85", "-0.65", "0.09", "0.70", "0.10", "0.18", "0.09"),
    ("90", "-0.66", "0.10", "0.69", "0.11", "0.07", "0.10"),
    ("95", "-0.66", "0.09", "0.68", "0.10", "-0.05", "0.09"),
    ("100", "-0.63", "0.09", "0.68", "0.10", "-0.17", "0.10"),
    ("105", "-0.59", "0.09", "0.67", "0.10", "-0.26", "0.11"),
    ("110", "-0.54", "0.08", "0.66", "0.11", "-0.36", "0.11"),
    ("115", "-0.48", "0.07", "0.66", "0.12", "-0.43", "0.13"),
    ("120", "-0.43", "0.06", "0.67", "0.11", "-0.51", "0.12"),
    ("125", "-0.37", "0.05", "0.69", "0.09", "-0.58", "0.12"),
    ("130", "-0.31", "0.04", "0.71", "0.09", "-0.63", "0.12"),
    ("135", "-0.26", "0.03", "0.72", "0.07", "-0.67", "0.13"),
    ("140", "-0.21", "0.03", "0.74", "0.06", "-0.70", "0.11"),
    ("145", "-0.16", "0.03", "0.75", "0.09", "-0.72", "0.12"),
    ("150", "-0.13", "0.03", "0.76", "0.08", "-0.75", "0.11"),
    ("155", "-0.11", "0.03", "0.77", "0.06", "-0.74", "0.09"),
]

angles = [int(r[0]) for r in TABLE_VI]
assert angles == list(range(10, 156, 5)), "10 to 155 every 5"
for row in TABLE_VI:
    s12, s22, s33 = float(row[1]), float(row[3]), float(row[5])
    assert all(float(row[i]) > 0 for i in (2, 4, 6)), row
    assert -1 <= s12 <= 0 and 0 < s22 <= 1 and -1 <= s33 <= 1, row
    assert s22 >= abs(s12), row

HEADER = ["angle_deg", "s12", "s12_std", "s22", "s22_std", "s33", "s33_std"]
path = DATA_DIR / "voss1984_mueller.csv"
with path.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(TABLE_VI)
report("voss1984_mueller.csv", len(TABLE_VI))

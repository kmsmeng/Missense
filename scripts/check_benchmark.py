"""Print how APOLLO currently scores against the experimental data.

Run this before and after any change to features.py, scoring.py or the
constants in either. The numbers it prints are the only evidence we have that
a change helped rather than merely moved things around.

    .mutenv/Scripts/python.exe scripts/check_benchmark.py

Needs data/validation/egfr_dms_resistance.csv; build it with
scripts/make_dms_reference.py (one 60 KB download, then offline).
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from analysis import benchmark   # noqa: E402

if __name__ == "__main__":
    metrics = benchmark.evaluate()
    print(benchmark.format_report(metrics))
    print()
    print("Reminder: n is in the tens. Treat a change of a few points as "
          "noise, and\nread the named misses rather than the summary number.")

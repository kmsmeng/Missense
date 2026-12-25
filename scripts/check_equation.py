# Check: the equation written out in docs/Findings.md is the equation the code
# actually computes.
#
# Run from the project root:  python scripts/check_equation.py
#
# Why this exists. The findings document spells out the whole score as one
# expression with every constant substituted in, because that is what a reader
# needs in order to argue with it. That expression is a TRANSCRIPTION, and a
# transcription rots: change AREA_FULL in analysis/scoring.py and the document
# keeps claiming 40 with nothing to notice.
#
# So this re-implements the documented equation from the documented numbers
# ONLY - no imports from analysis.scoring - and asserts it reproduces the real
# scorer on every substitution of every target/drug pair. If someone edits a
# constant in the code, this fails and names the document as the thing to fix.
#
# The literals below are deliberately hard-coded rather than imported. Importing
# them would make the test pass by construction and check nothing.

import os
import sys

sys.path.insert(0, os.getcwd())

from analysis import scoring, service
from analysis.property_change import CHARGE, HYDROPATHY, VOLUME
from analysis.structure import fetch_sequence, load_complex
from analysis.targets import TARGETS

# Derived, not listed: a target added to targets.py is checked without editing
# this file. A hand-written list silently stops covering the newest target,
# which is exactly what happened when RpoB was added.
PAIRS = tuple((name, drug)
              for name, t in TARGETS.items()
              for drug in t["drugs"])

TOLERANCE = 0.0015      # the code rounds its score to 3 decimals


def documented(d, part, a, r, dV, dH, dC, covalent, at_bond, C, V):
    """The equation exactly as docs/Findings.md prints it."""
    P = (0.5 * (abs(dV) / 167.7)
         + 0.3 * (abs(dH) / 9.0)
         + 0.2 * (abs(dC) / 2)) / 0.5745

    # the covalent exception: the top three lines are thrown away
    if at_bond:
        return (0.6 + 0.4 * P) * C * V

    if d <= 3.5:
        D = 1.0
    elif d >= 8.0:
        D = 0.0
    else:
        D = (8.0 - d) / 4.5

    B = 0.3 if part == "backbone" else 1.0
    area = 0.3 + 0.7 * min(1.0, a / 40.0)
    A = 0.5 if covalent else 1.0
    E = 1.0 - 0.6 * min(1.0, r / 0.30) if r is not None else 1.0

    return D * B * area * P * A * E * C * V


failures = []
total = 0

for target, drug in PAIRS:
    t = TARGETS[target]
    spec = t["drugs"][drug]
    cx = load_complex(spec["pdb"], spec["ligand"], fetch_sequence(t["uniprot"]))
    cov = spec.get("covalent_residue")

    worst = 0.0
    n = 0
    for row in service.scores(target, drug)["scored"]:
        v = scoring.vulnerability(cx, row["position"], row["to"], cov)
        c = v["contact"]
        if c["buried_area"] is None:
            continue
        got = documented(
            c["distance"], c["part"], c["buried_area"], c["rsa_holo"],
            VOLUME[row["to"]] - VOLUME[row["from"]],
            HYDROPATHY[row["to"]] - HYDROPATHY[row["from"]],
            CHARGE.get(row["to"], 0) - CHARGE.get(row["from"], 0),
            cov is not None,
            cov is not None and row["position"] == cov,
            row["reachability"]["codon_factor"],
            row["reachability"]["viability_factor"])
        n += 1
        total += 1
        gap = abs(got - row["risk"])
        worst = max(worst, gap)
        if gap > TOLERANCE:
            failures.append("%s %s: document %.4f, code %.4f"
                            % (row["name"], drug, got, row["risk"]))

    print("   %-5s %-12s %4d substitutions, largest gap %.5f"
          % (target, drug, n, worst))

print()
print("%d substitutions compared" % total)
if failures:
    print("FAIL - docs/Findings.md no longer matches analysis/scoring.py")
    for f in failures[:10]:
        print("   " + f)
    if len(failures) > 10:
        print("   ... and %d more" % (len(failures) - 10))
    sys.exit(1)

print("ok - the equation in docs/Findings.md is the one the code computes")

# Step 3 check: does the disruption score behave sensibly?
# Run from the project root:  python scripts/check_features.py
#

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.property_change import substitution_features, VOLUME

CASES = [
    ("T", "M", "T790M, the gatekeeper mutation: bulkier, greasier"),
    ("C", "S", "C797S: removes the cysteine osimertinib bonds to"),
    ("L", "I", "L->I: same size, both greasy, should be near zero"),
    ("L", "M", "L718M: a known resistance site"),
    ("G", "W", "G->W: the biggest size jump possible"),
    ("D", "K", "D->K: the biggest charge flip possible"),
    ("A", "V", "A->V: a small, conservative change"),
    ("T", "A", "T790A: smaller, loses the hydroxyl"),
]

print(f"{'swap':6} {'vol':>7} {'hyd':>6} {'chg':>4} {'disrupt':>8}  notes")
for ref, alt, label in CASES:
    f = substitution_features(ref, alt)
    print(f"{ref}->{alt:<4} {f['volume_change']:>7} {f['hydropathy_change']:>6} "
          f"{f['charge_change']:>4} {f['disruption']:>8}  {'; '.join(f['notes']) or '-'}")
    print(f"{'':6} {label}")

# sanity checks: identical swaps score 0, and the scale is symmetric
print("\nsanity:")
print("  L->L disruption:", substitution_features("L", "L")["disruption"], "(expect 0.0)")
a = substitution_features("G", "W")["disruption"]
b = substitution_features("W", "G")["disruption"]
print(f"  G->W {a} vs W->G {b} (expect equal: magnitude only)")

# the full range, so we know what a 'high' disruption actually is
allp = [substitution_features(r, a)["disruption"]
        for r in VOLUME for a in VOLUME if r != a]
allp.sort()
print(f"  all 380 swaps: min {allp[0]}, median {allp[190]:.3f}, max {allp[-1]}")

# Step 5 check: run the scoring on cases with a known published answer.
# Run from the project root:  python scripts/check_scoring.py
#
# The constants in analysis/scoring.py were set from structural reasoning
# BEFORE this was run. Whatever comes out is reported as-is.

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import load_complex, fetch_sequence
from analysis.scoring import rank_drugs, scan_drug, LABELS

# Expected outcomes from the literature.
# TODO: each still needs a citation before it goes in the pitch.
EXPECTED = {
    ("T790M", "erlotinib"):   "weakened",
    ("T790M", "gefitinib"):   "weakened",
    ("T790M", "osimertinib"): "holds_up",
    ("C797S", "osimertinib"): "weakened",
}

t = TARGETS["EGFR"]
seq = fetch_sequence(t["uniprot"])
complexes = {name: (load_complex(d["pdb"], d["ligand"], seq), d["covalent_residue"])
             for name, d in t["drugs"].items()}

for mutation in ("T790M", "C797S", "L718Q", "L844V"):
    pos, alt = int(mutation[1:-1]), mutation[-1]
    print(f"=== {mutation}")
    for r in rank_drugs(complexes, pos, alt):
        c, a = r["contact"], r["anchor"]
        expect = EXPECTED.get((mutation, r["drug"]))
        mark = "" if expect is None else ("  OK" if expect == r["label"] else "  <-- MISMATCH")
        print(f"  {r['order']}. {r['drug']:<12} {r['score']:>6}  {LABELS[r['label']]:<16}"
              f"{mark}")
        print(f"       {c['distance']:>5} A  "
              f"{'contact' if c['in_contact'] else 'no contact':<10} "
              f"{str(c['part'] or '-'):<11} weight {c['weight']}"
              f"   disruption {r['substitution']['disruption']}"
              f"   anchor {a['factor']}"
              + ("  COVALENT HIT" if a["direct_hit"] else ""))
    print()

# scan mode: the top resistance suspects for one drug
print("=== scan mode: top 10 suspects per drug\n")
for name, (cx, cov) in complexes.items():
    top = scan_drug(cx, cov)[:10]
    print(f"  {name}: " + ", ".join(
        f"{r['ref']}{r['pos']}{r['alt']}({r['score']})" for r in top))
    print()

# how many of the known cases did we get right?
print("=== scorecard (untuned)")
hits = 0
for (mutation, drug), expect in EXPECTED.items():
    pos, alt = int(mutation[1:-1]), mutation[-1]
    got = next(r for r in rank_drugs(complexes, pos, alt) if r["drug"] == drug)
    ok = got["label"] == expect
    hits += ok
    print(f"  {mutation:7} vs {drug:<12} expected {expect:<9} got {got['label']:<9}"
          f" {'OK' if ok else 'MISS'}")
print(f"\n  {hits} of {len(EXPECTED)} correct")

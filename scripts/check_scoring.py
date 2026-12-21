# Check: run the scoring on cases with a known published answer.
# Run from the project root:  python scripts/check_scoring.py
#
# The constants in analysis/scoring.py were set from structural reasoning
# BEFORE this was run. Whatever comes out is reported as-is.
#
# This works at the vulnerability() level, one substitution against one
# structure, so it tests the disruption axis on its own. The reachability axis
# and the full ranking are covered by check_ranking.py and check_viability.py.

import os
import sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import load_complex, fetch_sequence
from analysis.scoring import vulnerability, LABELS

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


def against(mutation):
    """Every drug scored against one substitution, least vulnerable first."""
    pos, alt = int(mutation[1:-1]), mutation[-1]
    out = []
    for drug, (cx, covalent) in complexes.items():
        v = vulnerability(cx, pos, alt, covalent)
        out.append({"drug": drug, **v})
    out.sort(key=lambda r: (r["score"] is None, r["score"] or 0))
    return out


for mutation in ("T790M", "C797S", "L718Q", "L844V"):
    print(f"=== {mutation}")
    for order, r in enumerate(against(mutation), 1):
        if r["score"] is None:
            print(f"  {order}. {r['drug']:<12} not modelled: {r['reason']}")
            continue
        c, a = r["contact"], r["anchor"]
        expect = EXPECTED.get((mutation, r["drug"]))
        mark = "" if expect is None else ("  OK" if expect == r["label"] else "  <-- MISMATCH")
        print(f"  {order}. {r['drug']:<12} {r['score']:>6}  {LABELS[r['label']]:<16}{mark}")
        print(f"       {c['distance']:>5} A  "
              f"{'contact' if c['in_contact'] else 'no contact':<10} "
              f"{str(c['part'] or '-'):<11} weight {c['weight']}"
              f"   disruption {r['substitution']['disruption']}"
              f"   anchor {a['factor']}"
              + ("  COVALENT HIT" if a["direct_hit"] else ""))
    print()

# Which component actually drives a score. Worth printing, because the weights
# say volume matters most and the measured answer disagrees: a greasy-to-charged
# swap maxes the hydropathy term even when the two residues are the same size.
print("=== what drives the property term\n")
from analysis.property_change import WEIGHTS, _norms
print(f"  {'swap':8} {'volume':>8} {'water':>8} {'charge':>8}   dominant")
for ref, alt in (("L", "R"), ("T", "M"), ("C", "S"), ("G", "W"), ("D", "V")):
    contrib = {k: WEIGHTS[k] * v for k, v in _norms(ref, alt).items()}
    dom = max(contrib, key=contrib.get)
    print(f"  {ref}->{alt:5} {contrib['volume']:>8.3f} {contrib['hydropathy']:>8.3f} "
          f"{contrib['charge']:>8.3f}   {dom}")

print("\n=== scorecard (untuned)")
hits = 0
for (mutation, drug), expect in EXPECTED.items():
    got = next(r for r in against(mutation) if r["drug"] == drug)
    ok = got["label"] == expect
    hits += ok
    print(f"  {mutation:7} vs {drug:<12} expected {expect:<9} got {got['label']:<9}"
          f" {'OK' if ok else 'MISS'}")
print(f"\n  {hits} of {len(EXPECTED)} correct")

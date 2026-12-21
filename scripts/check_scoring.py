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

# Expected outcomes from the literature, one citation per claim.
#
# Each entry below was checked against the cited paper's abstract, and the
# sentence that supports it is quoted. These are the four claims this project
# tests itself against, so a claim resting on "everybody knows" would be the
# weakest link in the whole repo.
#
#   [1] Kobayashi S, Boggon TJ, Dayaram T, et al. "EGFR mutation and resistance
#       of non-small-cell lung cancer to gefitinib." N Engl J Med
#       352(8):786-92, 2005.  doi:10.1056/NEJMoa044238   PMID 15728811
#       "a second point mutation, resulting in threonine-to-methionine amino
#        acid change at position 790 of EGFR. Structural modeling and
#        biochemical studies showed that this second mutation led to gefitinib
#        resistance."
#
#   [2] Pao W, Miller VA, Politi KA, et al. "Acquired resistance of lung
#       adenocarcinomas to gefitinib or erlotinib is associated with a second
#       mutation in the EGFR kinase domain." PLoS Med 2(3):e73, 2005.
#       doi:10.1371/journal.pmed.0020073   PMID 15737014   PMC549606
#       "the T790M mutation confers resistance to EGFR mutants usually
#        sensitive to either gefitinib or erlotinib."
#       This is the citation for the ERLOTINIB row specifically: [1] is a
#       gefitinib case report and does not establish the erlotinib claim.
#
#   [3] Cross DAE, Ashton SE, Ghiorghiu S, et al. "AZD9291, an irreversible
#       EGFR TKI, overcomes T790M-mediated resistance to EGFR inhibitors in
#       lung cancer." Cancer Discov 4(9):1046-61, 2014.
#       doi:10.1158/2159-8290.CD-14-0337   PMID 24893891   PMC4315625
#       "a novel oral, potent, and selective third-generation irreversible
#        inhibitor of both EGFRm(+) sensitizing and T790M resistance mutants".
#       AZD9291 is osimertinib. This is why T790M is expected to HOLD UP
#       against osimertinib while breaking the first-generation drugs - the
#       one case in this table where the same substitution has opposite
#       outcomes against different drugs, which is the behaviour the whole
#       per-drug scoring exists to reproduce.
#
#   [4] Thress KS, Paweletz CP, Felip E, et al. "Acquired EGFR C797S mutation
#       mediates resistance to AZD9291 in non-small cell lung cancer harboring
#       EGFR T790M." Nat Med 21(6):560-2, 2015.
#       doi:10.1038/nm.3854   PMID 25939061   PMC4771182
#       "expression of this mutant EGFR construct in a cell line rendered it
#        resistant to AZD9291... six cases acquired the C797S mutation."
EXPECTED = {
    ("T790M", "erlotinib"):   "weakened",     # [2]
    ("T790M", "gefitinib"):   "weakened",     # [1], [2]
    ("T790M", "osimertinib"): "holds_up",     # [3]
    ("C797S", "osimertinib"): "weakened",     # [4]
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

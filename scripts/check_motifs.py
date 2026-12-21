# Check: can the catalytic residues be detected from sequence alone, across
# kinases, without a hand-curated table per target?
# Run from the project root:  python scripts/check_motifs.py
#
# This is the test that decides whether APOLLO can meet a new target without a
# biologist writing a table entry first, so it is the most load-bearing check
# in the repo for the generalisation claim.
#
# Three things are tested, in order of how much they matter:
#
#   1. Detection reproduces the hand-checked EGFR answer exactly. If this
#      fails nothing else matters.
#   2. Detection gets the right answer on fourteen other kinases it was never
#      tuned against. Expected positions are from the literature.
#   3. Detection ABSTAINS rather than guessing when it should: on an alpha-C-out
#      structure, and on a protein that is not a kinase.
#
# Point 3 is the one that protects the tool. A detector that is usually right
# is useless if its wrong answers are silent, because a wrongly-named catalytic
# residue buries real clinical variants - which is the exact way the
# AlphaMissense attempt failed (scripts/check_tolerance.py).
#
# The sequences for the comparison kinases are fetched from UniProt and cached
# under data/cache/ like every other sequence this project uses.

import os
import sys
sys.path.insert(0, os.getcwd())

from analysis import motifs, viability
from analysis.structure import fetch_sequence, load_complex
from analysis.targets import TARGETS

failures = []


def check(ok, label):
    print("   %-4s %s" % ("ok" if ok else "FAIL", label))
    if not ok:
        failures.append(label)


print("=" * 74)
print("Can the catalytic residues be read off the sequence?")
print("=" * 74)

# ---------------------------------------------------------------- 1. EGFR
print("\n1. EGFR: detection against the hand-checked table\n")

seq = fetch_sequence("P00533")
complexes = []
for name, d in TARGETS["EGFR"]["drugs"].items():
    complexes.append(load_complex(d["pdb"], d["ligand"], seq))

det = motifs.detect(seq, complexes)
for note in det["notes"]:
    print("     - %s" % note)
print()

curated = viability.CURATED["EGFR"]
found = det["found"]
print("     curated : %s" % sorted(curated))
print("     detected: %s" % sorted(found))
check(sorted(found) == sorted(curated),
      "detected positions equal the curated positions")
for pos in sorted(curated):
    if pos in found:
        check(found[pos][0] == curated[pos][0],
              "position %d named '%s'" % (pos, curated[pos][0]))

res = viability.resolve("EGFR", seq, complexes)
print("\n     resolve() source: %s" % res["source"])
bad = [n for n in res["notes"] if "DISAGREEMENT" in n]
check(not bad, "resolve() reports no disagreement with curation")
for n in bad:
    print("       %s" % n)

# ------------------------------------------------------- 2. other kinases
print("\n2. Fourteen kinases the detector was never tuned against\n")
print("   Expected positions are from the literature. Two entries here were")
print("   corrected DURING this work, because the detector disagreed with the")
print("   numbers we first wrote down and the sequence proved it right:")
print("     SRC    - human P12931 has VAIK at 295-298, so the lysine is K298.")
print("              K295 is the CHICKEN Src numbering used in older papers.")
print("     PDGFRA - DFG is 836-838, so the aspartate is D836. D842 is DFG+6,")
print("              in the activation loop: it is the imatinib-resistance")
print("              mutation, which is the opposite of catalytically needed.")
print()

# uniprot: (gene, beta-3 lysine, HRD aspartate, DFG aspartate)
# None means the detector is expected to abstain on that residue.
KINASES = {
    "P00519": ("ABL1",   271,  363,  381),
    "P15056": ("BRAF",   483,  576,  594),
    "Q9UM73": ("ALK",   1150, 1249, 1270),
    "P04626": ("ERBB2",  753,  845,  863),
    "P11362": ("FGFR1",  514,  623,  641),
    "P36888": ("FLT3",   644,  811,  829),
    "P07949": ("RET",    758,  874,  892),
    "P10721": ("KIT",    623,  792,  810),
    "O60674": ("JAK2",   882,  976,  994),
    "P08581": ("MET",   1110, 1204, 1222),
    "P12931": ("SRC",    298,  389,  407),
    "P16234": ("PDGFRA", 627,  818,  836),
    "Q06187": ("BTK",    430,  521,  539),
    # MEK1 is the known partial: its beta-3 context is VMARK, an arginine
    # where the pattern wants a hydrophobic, so the lysine is not reported.
    # It must still get the other two, and must not invent a lysine.
    "Q02750": ("MEK1",  None,  190,  208),
}

print("   %-8s %-22s %s" % ("gene", "detected", "expected"))
for uniprot, (gene, b3, hrd, dfg) in KINASES.items():
    s = fetch_sequence(uniprot)
    d = motifs.detect(s)          # sequence only: no structures for these
    by_motif = {name: pos for pos, (name, _) in d["found"].items()}
    got = (by_motif.get("beta-3 lysine"),
           by_motif.get("HRD aspartate"),
           by_motif.get("DFG aspartate"))
    want = (b3, hrd, dfg)
    print("   %-8s %-22s %s" % (gene, got, want))
    check(got == want, "%s detected correctly" % gene)

# --------------------------------------------------------- 3. abstention
print("\n3. Does it abstain when it should?\n")

print("   3a. alpha-C-out structure: 6JXT has no K745-E762 salt bridge.")
print("       E746 is the NEAREST glutamate there, and it is the wrong answer.")
by_pdb = {cx["pdb"]: cx for cx in complexes}
votes = {}
for pdb, cx in sorted(by_pdb.items()):
    pos, note = motifs.alpha_c_glutamate(cx, 745)
    votes[pdb] = pos
    print("       %s -> %s" % (pdb, pos if pos else "abstains"))
    print("              %s" % note)
check(votes.get("6JXT") is None, "6JXT abstains instead of returning E746")
check(votes.get("1M17") == 762 and votes.get("4WKQ") == 762,
      "the two active-conformation structures both return E762")
check(762 in det["found"],
      "polling all three still yields E762 by consensus")

print("\n   3b. A protein that is not a kinase gets nothing, not a guess.")
# Serum albumin: no kinase domain anywhere in it.
albumin = fetch_sequence("P02768")
d = motifs.detect(albumin)
print("       albumin (P02768, %d aa) -> %s" % (len(albumin), d["found"] or "{}"))
for note in d["notes"]:
    print("         %s" % note)
check(not d["found"], "no catalytic residues claimed for albumin")

# -------------------------------------------------------------- verdict
print("\n" + "=" * 74)
if failures:
    print("FAILED %d check(s):" % len(failures))
    for f in failures:
        print("   - %s" % f)
    sys.exit(1)
print("All checks passed.")
print()
print("What this does and does not license:")
print("  It licenses dropping the per-target curated table for PROTEIN")
print("  KINASES, which is most of the targeted-therapy resistance problem.")
print("  It licenses nothing for a target that is not a protein kinase: there")
print("  the detector abstains, the viability axis returns 1.0 everywhere,")
print("  and that axis is simply absent rather than wrong. Said plainly in")
print("  docs/METHODS.md.")
print("=" * 74)

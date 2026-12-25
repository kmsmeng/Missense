# Check: the third target, M. tuberculosis RpoB against rifampicin.
#
# Run from the project root:  python scripts/check_rpob.py
#
# This is the first target that is neither human nor a kinase, so the point of
# this script is as much "does anything break" as "is the answer good".
#
# THE NUMBERING, because it is the whole trap on this target. Three rulers name
# the same residue:
#
#     S531L   E. coli rpoB numbering   (older papers)
#     S450L   H37Rv rpoB numbering     (WHO catalogue, every TB lab)
#     S456L   UniProt P9WGY9           (what APOLLO computes in)
#
# UniProt begins six residues before the H37Rv annotation because the gene has
# an alternative start codon. Everything below is written in H37Rv numbering -
# what a TB paper prints - and converted with LIT_OFFSET, so a reader can check
# these entries against the catalogue without doing arithmetic.
#
# The reference list is the high-confidence rifampicin set from the 2021 WHO
# catalogue of M. tuberculosis complex mutations associated with drug
# resistance (Walker et al., Lancet Microbe 2022;3(4):e265-e273,
# doi:10.1016/S2666-5247(21)00301-3), built from 38,215 isolates across 45
# countries. Transcribed by hand, so the script asserts every reference residue
# against the actual P9WGY9 sequence before using any of it.

import os
import sys

sys.path.insert(0, os.getcwd())

from analysis import service
from analysis.contacts import contact_map
from analysis.structure import fetch_sequence, load_complex
from analysis.targets import TARGETS

TARGET, DRUG = "RPOB", "rifampicin"
LIT_OFFSET = -6                     # UniProt position + this = H37Rv position
RRDR = (426, 452)                   # the rifampicin resistance determining
                                    # region, H37Rv numbering

# High-confidence rifampicin-resistance mutations, H37Rv numbering.
RESISTANT = """
L430P L430R Q432K Q432P Q432E D435V D435Y D435F D435G D435N
H445Y H445D H445R H445N H445L H445C H445P S450L S450W S450Q
L452P S441L S441Q I491F V170F
""".split()

failures = []


def check(ok, label):
    print("   %-4s %s" % ("ok" if ok else "FAIL", label))
    if not ok:
        failures.append(label)


def to_uniprot(m):
    return "%s%d%s" % (m[0], int(m[1:-1]) - LIT_OFFSET, m[-1])


print("1. the target loads, and the numbering lines up")
t = TARGETS[TARGET]
seq = fetch_sequence(t["uniprot"])
cx = load_complex(t["drugs"][DRUG]["pdb"], t["drugs"][DRUG]["ligand"], seq)
num = cx["numbering"]
print("   %s length %d, structure %s chain %s"
      % (t["uniprot"], len(seq), cx["pdb"], cx["chain"].id))
print("   alignment: %d of %d residues match, offset %d"
      % (num["matches"], num["checked"], cx["offset"]))
check(len(seq) == 1178, "P9WGY9 is 1178 residues")
check(not num["mismatches"], "every modelled residue matches the sequence")
check(cx["chain"].id == "C", "the chain nearest rifampicin is C (rpoB)")

print("\n2. the reference list is transcribed correctly")
bad_ref = [m for m in RESISTANT if seq[int(m[1:-1]) - LIT_OFFSET - 1] != m[0]]
check(not bad_ref, "every reference residue matches P9WGY9 at +6 (%s)"
      % ("none wrong" if not bad_ref else bad_ref))
check(len(set(RESISTANT)) == len(RESISTANT), "no duplicates in the list")
# S450L is the single most common rifampicin-resistance mutation, so if the
# offset were wrong anywhere it would be wrong here.
check(seq[456 - 1] == "S", "UniProt 456 is the serine the field calls S450")
check(seq[451 - 1] == "H", "UniProt 451 is the histidine the field calls H445")

print("\n3. the pocket covers the region the field says it should")
cm = contact_map(cx)
pocket_lit = sorted(p + LIT_OFFSET for p in cm)
in_rrdr = [p for p in pocket_lit if RRDR[0] <= p <= RRDR[1]]
print("   %d contact residues: %s" % (len(pocket_lit), pocket_lit))
print("   of those, %d are inside the RRDR %d-%d: %s"
      % (len(in_rrdr), RRDR[0], RRDR[1], in_rrdr))
check(450 in pocket_lit, "S450 is in the contact set")
check(445 in pocket_lit, "H445 is in the contact set")
check(435 in pocket_lit, "D435 is in the contact set")
check(len(in_rrdr) >= 8, "at least 8 contact residues fall inside the RRDR")

print("\n4. recall against the WHO high-confidence set")
res = service.triage(TARGET, DRUG)
ranked = {r["name"]: r for r in res["ranked"]}
scored = {r["name"]: r for r in service.scores(TARGET, DRUG)["scored"]}

rows, n_scored, n_flagged = [], 0, 0
for m in RESISTANT:
    u = to_uniprot(m)
    s, r = scored.get(u), ranked.get(u)
    n_scored += s is not None
    n_flagged += r is not None
    rows.append((m, u, s, r))

print("   %-9s %-9s %-8s %-10s %s" % ("H37Rv", "UniProt", "risk", "label", "rank"))
for m, u, s, r in rows:
    if s is None:
        print("   %-9s %-9s %s" % (m, u, "not in the contact set"))
    else:
        print("   %-9s %-9s %-8s %-10s %s"
              % (m, u, s["risk"], s["label"], r["rank"] if r else "-"))

print()
print("   %d of %d are close enough to score" % (n_scored, len(RESISTANT)))
print("   %d of %d flagged (recall %.2f)"
      % (n_flagged, len(RESISTANT), n_flagged / len(RESISTANT)))
if n_scored:
    print("   %d of %d flagged among those scored (conditional recall %.2f)"
          % (n_flagged, n_scored, n_flagged / n_scored))

# The claim being guarded is the one the write-up makes: rifampicin resistance
# is overwhelmingly a CONTACT mechanism, unlike imatinib's, so the contact set
# should cover most of the published list rather than a seventh of it.
check(n_scored / len(RESISTANT) > 0.80,
      "over 80% of the published set is inside the contact zone "
      "(imatinib/ABL1 reaches 15%)")
check(n_flagged >= 10, "at least 10 of the published set are flagged")

print("\n5. the two kinase-only features abstain rather than guess")
print("   viability discounted: %s" % res["discounted"]["count"])
check(res["discounted"]["count"] == 0,
      "no catalytic residues claimed on a non-kinase")
check("S456L" in scored, "UniProt-numbered mutations are what the API returns")
check(ranked.get("S456L", {}).get("literature_name") == "S450L"
      if "S456L" in ranked else True,
      "a ranked row also carries the H37Rv name the field uses")

print("\n6. codon padding: positions before the CDS report no reachability")
early = [r for r in service.scores(TARGET, DRUG)["scored"] if r["position"] <= 6]
check(not early, "no scored substitution sits in the unpadded region 1-6")

print()
if failures:
    print("FAILED: %d" % len(failures))
    for f in failures:
        print("   " + f)
    sys.exit(1)
print("all RpoB checks passed")

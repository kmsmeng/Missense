# Check the reachability axis: the genetic code table, the coding sequence,
# and the codon distance for mutations whose answer is already known.
# Run from the project root:  python scripts/check_reachability.py

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import fetch_sequence
from analysis.reachability import (GENETIC_CODE, CODONS_FOR, codon_at,
                                   codon_distance, fetch_cds, reachability,
                                   translate)

print("1. the genetic code table is built correctly")
# spot checks against codons anyone can verify, plus the shape of the table
KNOWN = {"ATG": "M", "TGG": "W", "TAA": "*", "TAG": "*", "TGA": "*",
         "ACG": "T", "TGC": "C", "CTG": "L", "GGG": "G", "TTT": "F",
         "AAA": "K", "GAG": "E", "CAG": "Q", "AGC": "S"}
bad = {c: GENETIC_CODE.get(c) for c, aa in KNOWN.items() if GENETIC_CODE.get(c) != aa}
print(f"   64 codons present: {len(GENETIC_CODE) == 64}")
print(f"   spot checks pass:  {not bad}" + (f"  WRONG: {bad}" if bad else ""))
print(f"   20 amino acids + stop encoded: {len(CODONS_FOR) == 21}")
print(f"   3 stop codons: {len(CODONS_FOR.get('*', [])) == 3}")
# every amino acid must be reachable from every other in at most 3 changes
worst = max(min(sum(a != b for a, b in zip(c1, c2)) for c2 in CODONS_FOR[aa2])
            for aa1 in CODONS_FOR for c1 in CODONS_FOR[aa1]
            for aa2 in CODONS_FOR)
print(f"   no distance above 3: {worst <= 3}")

print("\n2. the coding sequence matches the protein")
t = TARGETS["EGFR"]
seq = fetch_sequence(t["uniprot"])
cds = fetch_cds(t["transcript"], seq)       # raises if it does not translate
print(f"   {t['transcript']}: {len(cds)} nt = {len(cds) // 3} codons")
print(f"   translates to all {len(seq)} residues of {t['uniprot']}: "
      f"{translate(cds) == seq}")
print(f"   ends in a stop codon: {GENETIC_CODE.get(cds[-3:]) == '*'}")

print("\n3. codons at the residues the demo depends on")
for pos, expect in ((718, "L"), (790, "T"), (797, "C"), (793, "M"), (855, "D")):
    codon = codon_at(cds, pos)
    print(f"   {pos}: {codon} -> {GENETIC_CODE[codon]}  "
          f"(UniProt says {seq[pos - 1]}, expected {expect}) "
          f"{'ok' if GENETIC_CODE[codon] == seq[pos - 1] == expect else 'MISMATCH'}")

print("\n4. known resistance mutations should all need exactly one base change")
# Every one of these is a documented single-nucleotide resistance mutation.
# If any comes out above 1, the codon or the table is wrong.
for mut in ("T790M", "C797S", "L718Q", "G796S", "L792F", "G724S", "S768I", "V843I"):
    ref, pos, alt = mut[0], int(mut[1:-1]), mut[-1]
    r = reachability(cds, pos, ref, alt)
    flag = "" if r["codon_changes"] == 1 else "   <-- not single-base"
    print(f"   {mut:<7} {r['codon']} -> {alt}: {r['codon_changes']} nt "
          f"(factor {r['factor']}){flag}")

print("\n5. substitutions that need more than one base change")
# Worked out from the real codons, as the counter-examples to section 4.
# T790 is ACG: ACG->GAA/GAG (Glu) is 2, ACG->TGT/TGC (Cys) is 3.
# C797 is TGC: TGC->GCN (Ala) is 2, TGC->AAA/AAG (Lys) is 3.
# Beware the near misses: T790P (ACG->CCG) and C797W (TGC->TGG) ARE single
# changes, which is why every case here is computed and never assumed.
for mut, expect in (("T790E", 2), ("T790C", 3), ("C797A", 2), ("C797K", 3),
                    ("L718W", 2), ("L718D", 3)):
    ref, pos, alt = mut[0], int(mut[1:-1]), mut[-1]
    r = reachability(cds, pos, ref, alt)
    n = r["codon_changes"]
    print(f"   {mut:<7} {r['codon']} -> {alt}: {n} nt (factor {r['factor']})  "
          f"{'ok' if n == expect else 'UNEXPECTED, expected ' + str(expect)}")

print("\n6. how much of the pocket the filter actually removes")
# The point of the axis: most substitutions are NOT single-base, so this
# should cut the candidate list down substantially rather than pass everything.
from analysis.contacts import contact_map
from analysis.structure import load_complex

d = t["drugs"]["osimertinib"]
cx = load_complex(d["pdb"], d["ligand"], seq)
counts = {1: 0, 2: 0, 3: 0}
for pos in contact_map(cx):
    ref = seq[pos - 1]
    for alt in "ACDEFGHIKLMNPQRSTVWY":
        if alt == ref:
            continue
        r = reachability(cds, pos, ref, alt)
        counts[r["codon_changes"]] += 1
total = sum(counts.values())
print(f"   {total} substitutions at {len(contact_map(cx))} pocket residues")
for n in (1, 2, 3):
    print(f"     {n} nt: {counts[n]:>4}  ({counts[n] / total:.0%})")

print("\n7. the sanity check a judge might ask: is the distance symmetric?")
# A->B and B->A must need the same number of changes, for the same codon pair.
pairs = [("T790M", 790), ("C797S", 797)]
for mut, pos in pairs:
    ref, alt = mut[0], mut[-1]
    fwd = codon_distance(codon_at(cds, pos), alt)
    back = min(codon_distance(c, ref) for c in CODONS_FOR[alt])
    print(f"   {ref}->{alt} {fwd} nt, best {alt}->{ref} {back} nt: "
          f"{'symmetric' if fwd == back else 'differs (codon-dependent, expected)'}")

print("\ndone")

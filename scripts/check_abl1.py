# Check: does APOLLO work on a target that is not EGFR, and what does it find?
# Run from the project root:  python scripts/check_abl1.py
#
# This is the first target added after the tool was built, so it is the first
# real test of every generalisation claim in the project. It is deliberately a
# different drug class from the EGFR three: imatinib is not covalent, it binds
# the DFG-out INACTIVE conformation, and its resistance mutations are clinically
# characterised in a way EGFR's mostly are not.
#
# It is also the first check in this repo written expecting a NEGATIVE result,
# and it gets one. Read the recall figure at the bottom before using the tool
# on a new target: it is the honest statement of what APOLLO does and does not
# see, and it was invisible while there was only one target.
#
# ISOFORM WARNING. ABL1 has two first exons: isoform 1a (1130 aa, UniProt
# P00519 canonical) and isoform 1b, which is 19 residues longer. The clinical
# literature uses 1a numbering, where the gatekeeper is T315. A tool built on
# 1b would be off by 19 at every position and would still look plausible, so
# this script asserts the gatekeeper is a threonine before anything else.

import os
import sys
sys.path.insert(0, os.getcwd())

from analysis import motifs, service, viability
from analysis.contacts import contact_map, distance_to_drug
from analysis.structure import fetch_sequence, load_complex, residue_at
from analysis.targets import KNOWN_MISMATCHES, TARGETS

TARGET, DRUG = "ABL1", "imatinib"
PDB, LIGAND = "1IEP", "STI"

# Mutations poorly sensitive to imatinib, as published.
#
# PROVENANCE. This is Table 1, row 1 ("Mutations poorly sensitive to imatinib")
# of:
#
#     Soverini S, Abruzzese E, Bocchia M, et al. "Next-generation sequencing
#     for BCR-ABL1 kinase domain mutation testing in patients with chronic
#     myeloid leukemia: a position paper." Journal of Hematology & Oncology
#     12:131, 2019.  doi:10.1186/s13045-019-0815-5  PMID 31801582
#     Open access: PMC6894351
#
# The table is described there as "based on the integration of published
# studies (2001-2018) reporting the mutation status of TKI-resistant patients
# and experimental data", so it is a compiled resistance spectrum rather than
# one cohort's observations - which is what we want for a recall denominator.
#
# Transcribed from the open-access full text, not from memory. An earlier
# version of this script used a 21-mutation list assembled from general
# knowledge; 20 of those 21 appear here, and L387M did not - the table has
# L387F and L387V. That is why the list is now transcribed from a source.
#
# Two independent checks on the transcription, both asserted below:
#   - every reference residue matches P00519 (all 89 do)
#   - every position lies inside the kinase domain the paper defines as
#     "amino acids 235 through 498 of the ABL1 1a protein isoform"
# The second also CONFIRMS OUR ISOFORM CHOICE: the paper states 1a numbering
# explicitly, which is the convention this target entry assumes.
#
# Note this is the imatinib row only. The paper gives separate, much shorter
# rows for dasatinib, nilotinib, bosutinib and ponatinib. Mutations are listed
# without frequencies; the paper marks the most frequent ones in boldface,
# which does not survive text extraction, so no frequency ranking is used here.
KD_RANGE = (235, 498)        # the paper's own definition of the screened region

CLINICAL = """
M237V I242T M244V K247R L248V G250E G250R Q252R Q252H Y253F Y253H E255K
E255V E258D W261L L273M E275K E275Q D276G T277A E279K V280A V289I V289A E292Q
E292V I293V L298V F311L F311I T315I F317L F317V F317I F317C Y320C L324Q Y342H
M343T A344V A350V M351T E355D E355G E355A F359V F359I F359C F359L D363Y L364I
A365V A366G L370P V371A E373K V379I A380T F382L L384M L387F L387V M388L H396R
H396P H396A A397P S417F S417Y I418S I418V A433T S438C E450K E450G E450A E450V
E453G E453A E453K E453V E453Q E459K E459V E459G E459Q M472I P480L F486S
""".split()

failures = []


def check(ok, label):
    print("   %-4s %s" % ("ok" if ok else "FAIL", label))
    if not ok:
        failures.append(label)


print("=" * 74)
print("A second target: ABL1 / imatinib")
print("=" * 74)

seq = fetch_sequence(TARGETS[TARGET]["uniprot"])
cx = load_complex(PDB, LIGAND, seq)
cm = contact_map(cx)

# ------------------------------------------------------- 1. the numbering
print("\n1. Numbering, which is where a second target goes wrong silently\n")

check(len(seq) == 1130, "P00519 is 1130 aa, i.e. isoform 1a not 1b")
check(seq[314] == "T", "position 315 is a threonine (the imatinib gatekeeper)")

n = cx["numbering"]
print("   %s offset %+d: %d residues checked, %d match"
      % (PDB, cx["offset"], n["checked"], n["matches"]))
expected = KNOWN_MISMATCHES[PDB]
got = {int(m[1:-1]) for m in n["mismatches"]}
print("   mismatches: %s" % n["mismatches"])
for pos in sorted(got):
    print("     %-5d %s" % (pos, expected.get(pos, "*** UNEXPLAINED ***")))
check(got == set(expected),
      "every mismatch is a documented one (construct scar at 225-228, N336S)")
check(not (got & set(cm)),
      "no mismatched residue is a drug contact, so none reaches a score")

# ------------------------------------------------- 2. catalytic detection
print("\n2. Catalytic residues, with no curated table for this target\n")

check(TARGET not in viability.CURATED,
      "ABL1 has no entry in viability.CURATED - nothing was hand-written")

det = motifs.detect(seq, [cx])
for note in det["notes"]:
    print("     - %s" % note)
print()
for pos, (name, _) in sorted(det["found"].items()):
    print("   %s%-5d %-20s %s" % (seq[pos - 1], pos, name,
                                  "IN POCKET" if pos in cm else ""))
check(sorted(det["found"]) == [271, 286, 363, 381],
      "detected K271, E286, D363, D381 from the sequence and structure alone")

in_pocket = [p for p in det["found"] if p in cm]
print("\n   %d of the 4 are inside imatinib's pocket." % len(in_pocket))
print("   This is the first time the viability filter has mattered to an")
print("   output: in all three EGFR structures D837 and E762 are not drug")
print("   contacts, so the filter never reached a ranked row.")
check(len(in_pocket) >= 3, "the viability filter actually fires on this target")

# -------------------------------------------------------- 3. the ranking
print("\n3. The ranking\n")

r = service.triage(TARGET, DRUG)
f = r["funnel"]
print("   pocket %d residues, %d substitutions scored, %d flagged, %d discounted"
      % (f["pocket_residues"], f["in_pocket"], f["flagged"], f["discounted"]))
print("   viability source: %s" % r["discounted"]["source"])
print()
print("   %-5s %-8s %-8s %s" % ("rank", "mutation", "risk", "label"))
for x in r["ranked"][:10]:
    print("   %-5d %-8s %-8s %s" % (x["rank"], x["name"], x["risk"], x["label"]))

ranked = {x["name"]: x for x in r["ranked"]}
check("T315I" in ranked, "T315I, the canonical imatinib resistance mutation, is flagged")
if "T315I" in ranked:
    print("\n   T315I is rank %d of %d scored."
          % (ranked["T315I"]["rank"], f["in_pocket"]))

# F382 is the DFG phenylalanine and tops this list. It is NOT added to the
# viability filter, and that restraint is the same call as the glycine-rich
# loop in EGFR: F382L is itself a reported clinical resistance mutation, so
# the position is demonstrably viable. A filter built from "all conserved
# motifs" would bury it.
print("\n   Note on F382, which heads this ranking: it is the DFG")
print("   phenylalanine (D381-F382-G383), a regulatory-spine switch residue.")
print("   It is deliberately NOT in the viability filter, because F382L is a")
print("   reported clinical resistance mutation - so the position is viable.")
print("   Same call as the EGFR glycine-rich loop, reached independently.")
check(382 not in det["found"], "the DFG phenylalanine is not treated as essential")

# ------------------------------------------- 4. the clinical known-answer test
print("\n4. Against the published imatinib-resistance spectrum")
print("   Soverini et al., J Hematol Oncol 12:131 (2019), Table 1, row 1")
print("   doi:10.1186/s13045-019-0815-5 - %d mutations\n" % len(CLINICAL))

check(all(KD_RANGE[0] <= int(m[1:-1]) <= KD_RANGE[1] for m in CLINICAL),
      "every listed position is inside the paper's kinase domain (%d-%d)" % KD_RANGE)
check(len(set(CLINICAL)) == len(CLINICAL), "no duplicate entries in the transcription")

allsc = {x["name"]: x for x in service.scores(TARGET, DRUG)["scored"]}
wrong_ref, n_pocket, n_flagged = [], 0, 0
shown = []
for m in CLINICAL:
    ref, pos, alt = m[0], int(m[1:-1]), m[-1]
    if seq[pos - 1] != ref:
        wrong_ref.append(m)
    here = pos in cm
    res = residue_at(cx, pos)
    dist = cm[pos]["min_dist"] if here else (
        distance_to_drug(cx, res) if res is not None else None)
    sc = allsc.get(m)
    n_pocket += here
    n_flagged += m in ranked
    if here:                      # only the in-pocket ones are worth a row
        shown.append("   %-7s %-7s %-8s %-8s %s"
                     % (m, "yes" if seq[pos - 1] == ref else "NO",
                        ("%.2f" % dist) if dist is not None else "n/a",
                        sc["risk"] if sc else "-",
                        ("rank %d" % ranked[m]["rank"]) if m in ranked
                        else "not flagged"))

print("   The %d that are inside the 4.0 A contact set:\n" % n_pocket)
print("   %-7s %-7s %-8s %-8s %s" % ("mut", "ref ok", "dist A", "risk", "outcome"))
for line in shown:
    print(line)

check(not wrong_ref,
      "every listed mutation's reference residue matches P00519")

print("\n   in the 4.0 A contact set : %2d of %d" % (n_pocket, len(CLINICAL)))
print("   flagged by APOLLO        : %2d of %d  (recall %.2f)"
      % (n_flagged, len(CLINICAL), n_flagged / len(CLINICAL)))
print("   flagged, OF THE IN-POCKET: %2d of %d  (recall %.2f)  <- the informative one"
      % (n_flagged, n_pocket, n_flagged / n_pocket))

# This is the finding. It is not a bug to be fixed by tuning.
print("""
   WHERE THE MISSES COME FROM, WHICH IS THE POINT OF THIS CHECK

   %d of %d are outside the 4.0 A contact set entirely - several at 9 to 17 A.
   They are not weakly scored; they are unscoreable by this method. Imatinib
   binds the DFG-out INACTIVE conformation, and the dominant mechanism of
   imatinib resistance is a mutation that shifts the conformational
   equilibrium back toward the active state. Such a mutation confers
   resistance WITHOUT TOUCHING THE DRUG, so no contact-based score can reach
   it. APOLLO models steric and chemical disruption of a contact. It does not
   model conformational equilibrium, and this is where that boundary shows.

   READ THE CONDITIONAL FIGURE, NOT THE RAW RECALL. Raw recall mixes two
   different failures: substitutions this method cannot see in principle, and
   substitutions it can see and scores badly. Only the second is a scoring
   problem. Of the %d inside the pocket, %d are flagged, and the misses there
   are mostly conservative swaps - F317L 0.048, F317I 0.059, V289I 0.073,
   F317V 0.092 - which the direction-blind property term under-weights. That
   part IS fixable; the %d outside the pocket are not.

   EGFR FLATTERED THE METHOD. EGFR resistance is dominated by exactly what
   APOLLO models: a gatekeeper that sterically blocks the drug (T790M) and
   loss of a covalent anchor (C797S). One target made the approach look
   general. The second target shows its actual domain of validity.
""" % (len(CLINICAL) - n_pocket, len(CLINICAL),
       n_pocket, n_flagged, len(CLINICAL) - n_pocket))

# -------------------------------------------------------------- verdict
print("=" * 74)
if failures:
    print("FAILED %d check(s):" % len(failures))
    for x in failures:
        print("   - %s" % x)
    sys.exit(1)
print("All structural checks passed. The recall figure is a finding, not a")
print("failure: see docs/experiments/EXP-006-second-target-abl1.md.")
print("=" * 74)

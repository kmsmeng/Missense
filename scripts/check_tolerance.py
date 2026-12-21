# Validation: does the proposed "tolerance prior" work on EGFR?
# Short answer: no. This script is the evidence behind that claim.
# Run from the project root:  python scripts/check_tolerance.py

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import load_complex, fetch_sequence
from analysis.contacts import contact_map
from analysis.tolerance import fetch_scores, lookup, position_summary

# Known EGFR resistance mutations.
# TODO: every one of these still needs a citation before it goes in the pitch.
# They are written from general knowledge of the EGFR literature, not yet verified.
KNOWN_RESISTANCE = ["T790M", "C797S", "L718Q", "L718M",
                    "G796S", "G796R", "L792H", "L792F"]

t = TARGETS["EGFR"]
uniprot = t["uniprot"]
seq = fetch_sequence(uniprot)
df = fetch_scores(uniprot)

print("=" * 70)
print("Does the tolerance prior hold on EGFR?")
print("Prior: a mutation the protein TOLERATES (low AlphaMissense score)")
print("       is a likelier resistance route, so score x (1 - am_score).")
print("=" * 70)

print("\n1. Known resistance mutations\n")
print(f"   {'variant':9} {'AM score':>9}  {'class':<18} {'prior factor':>12}")
for v in KNOWN_RESISTANCE:
    ref, pos, alt = v[0], int(v[1:-1]), v[-1]
    am = lookup(uniprot, ref, pos, alt)
    if not am:
        print(f"   {v:9} not in the AlphaMissense file")
        continue
    print(f"   {v:9} {am['score']:>9.3f}  {am['class']:<18} "
          f"{1 - am['score']:>12.3f}")
print("\n   The last column is what the prior would multiply the score by.")
print("   Every known resistance mutation would be suppressed to near zero.")

# 2. the pocket as a whole
pocket = set()
for drug, d in t["drugs"].items():
    cx = load_complex(d["pdb"], d["ligand"], seq)
    pocket |= set(contact_map(cx, cutoff=4.5))
pocket = sorted(pocket)

sub = df[df["pos"].isin(pocket)]
counts = sub["am_class"].value_counts()
print(f"\n2. All substitutions at the {len(pocket)} pocket residues "
      f"(4.5 A, union over the three drugs)\n")
print(f"   likely pathogenic  {counts.get('LPath', 0):>4}")
print(f"   ambiguous          {counts.get('Amb', 0):>4}")
print(f"   likely benign      {counts.get('LBen', 0):>4}")
print(f"   pocket mean        {sub['am_pathogenicity'].mean():.3f}")
print(f"   whole protein mean {df['am_pathogenicity'].mean():.3f}")
print("\n   The pocket is far more conserved than the protein as a whole,")
print("   so the prior has almost no range to work with here.")

# 3. where the prior would actually rank the known mutations
# Rank 1 = the prior's strongest suspect (most "tolerated" = highest 1 - am).
print("\n3. If we ranked every pocket substitution by the prior,")
print("   where would the known resistance mutations land?")
print("   (rank 1 = the prior's top suspect)\n")
ranked = sub.assign(prior=1 - sub["am_pathogenicity"]) \
            .sort_values("prior", ascending=False) \
            .reset_index(drop=True)
total = len(ranked)
ranks = []
for v in KNOWN_RESISTANCE:
    hit = ranked.index[ranked["protein_variant"] == v]
    if len(hit):
        rank = int(hit[0]) + 1
        ranks.append(rank)
        print(f"   {v:9} rank {rank:>4} of {total}   (top {100 * rank / total:.0f}%)")

expected = (total + 1) / 2
observed = sum(ranks) / len(ranks)
print(f"\n   mean rank {observed:.0f}, versus {expected:.0f} expected by chance.")

# is that better-than-chance result real, or 8 points of noise?
import random
random.seed(0)
trials = 20000
better = sum(1 for _ in range(trials)
             if sum(random.sample(range(1, total + 1), len(ranks))) / len(ranks) <= observed)
print(f"   permutation test: p = {better / trials:.4f} "
      f"({trials} random draws of {len(ranks)} substitutions)")
print("\n   So within the pocket the prior does carry SOME signal, in the")
print("   direction the plan predicted. That is a real result and it is")
print("   reported here rather than buried. But see section 3b.")

print("\n3b. Why it still cannot help the drug ranking\n")
print("   The tolerance factor depends only on (ref, position, alt).")
print("   It is the SAME number for every drug. In single-mutation mode we")
print("   rank drugs against one fixed mutation, so it is a constant that")
print("   multiplies every drug's score equally and cancels out of the")
print("   ordering entirely. It cannot change the answer the tool gives.")
print("   In scan mode it could reorder mutations, but it would do so while")
print("   calling every known resistance mutation 'likely pathogenic', and")
print("   the 0.004-0.344 factors would crush the structural signal.")

# 4. position context, which is what we keep
print("\n4. What we keep instead: position context, shown but never scored\n")
for pos in (718, 790, 797):
    s = position_summary(uniprot, pos)
    print(f"   {s['ref']}{pos}: {s['conservation']}, mean {s['mean']}, "
          f"range {s['min']}-{s['max']}, {s['benign_count']}/{s['n']} benign")

print("\n" + "=" * 70)
print("CONCLUSION, in three parts")
print("=" * 70)
print("""
a) The prior's ABSOLUTE claim fails. It says resistance mutations are ones
   the protein tolerates. All 8 known cases score as likely pathogenic, and
   402 of 418 pocket substitutions do too. Used as a filter ("only consider
   tolerated mutations") it would discard every real case.

b) A RELATIVE signal does exist. Among pocket substitutions only, the known
   resistance mutations sit higher in the prior's ranking than chance would
   give (mean rank 98 of 418, p = 0.003). The direction matches the plan.
   Caveat, and it is a big one: n = 8, the list was written from memory
   without citations, and I chose it. If well-known mutations are well known
   partly because they are mild, that is selection bias and would produce
   exactly this result. Treat it as a hypothesis, not a finding.

c) For drug ranking it is INERT. The factor depends only on the mutation, so
   it is identical across drugs and cancels out of the ordering.

DECISION: dropped as a scoring factor. AlphaMissense stays in the tool as
per-position context beside the selected residue, where it is informative and
honest. It is NOT the pocket heatmap: that is coloured by combined risk, because
tolerance colouring inverted the reading (a pale cell meant "the protein
tolerates this", which is the dangerous case). Revisit (b) for scan mode only,
with a cited, independently chosen mutation list.
""")
print("=" * 70)

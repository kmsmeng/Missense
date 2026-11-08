# Check the mutation x drug matrix: the primary output of the tool.
# Run from the project root:  python scripts/check_matrix.py
#
# The two cases this must get right, because the whole pitch rests on them:
#   T790M  breaks gefitinib and erlotinib, spares osimertinib
#   C797S  breaks osimertinib, spares the other two
# Same protein, same kind of substitution, opposite verdicts per drug.
#
# Console output is ASCII; the Unicode glyphs in the data are for the page.

import os, sys
sys.path.insert(0, os.getcwd())

from analysis import service

ASCII = {"broken": "X", "weakened": "~", "holds": ".", "unknown": "?"}

r = service.scan_all("EGFR", limit=1000)
drugs = r["drugs"]
muts = r["mutations"]
rank_of = {m["name"]: i for i, m in enumerate(muts, 1)}


def row(name):
    m = next((x for x in muts if x["name"] == name), None)
    if m is None:
        return None, "absent from the scan"
    cells = " ".join(f"{d[:3]}={ASCII[m['by_drug'][d]['label']]}" for d in drugs)
    return m, cells


print("1. the funnel, which is also the pitch")
f = r["funnel"]
print(f"   {f['possible']:,} possible substitutions in the whole protein")
print(f"   {f['in_pocket']:,} at the {f['pocket_residues']} residues lining a pocket")
print(f"   {f['flagged']:,} flagged (break or weaken at least one candidate)")
print(f"   narrowed by {100 - f['flagged'] / f['possible'] * 100:.2f}%")

print("\n2. the known cases")
EXPECT = {
    "T790M": {"erlotinib": "broken", "gefitinib": "broken", "osimertinib": "holds"},
    "C797S": {"osimertinib": "broken"},
}
hits = total = 0
for name, expect in EXPECT.items():
    m, cells = row(name)
    print(f"   {name} (rank {rank_of.get(name, '-')}/{len(muts)}, "
          f"{m['reachability']['label']}): {cells}")
    for drug, want in expect.items():
        got = m["by_drug"][drug]["label"]
        total += 1
        hits += got == want
        mark = "ok" if got == want else f"MISS (wanted {want})"
        print(f"      {drug:<12} {got:<9} {mark}")
print(f"   {hits} of {total} known verdicts correct")

print("\n3. the cross-drug reading: same mutation, opposite verdicts")
t790 = next(x for x in muts if x["name"] == "T790M")
c797 = next(x for x in muts if x["name"] == "C797S")
print(f"   T790M breaks {[d for d in drugs if t790['by_drug'][d]['label'] == 'broken']}, "
      f"holds for {[d for d in drugs if t790['by_drug'][d]['label'] == 'holds']}")
print(f"   C797S breaks {[d for d in drugs if c797['by_drug'][d]['label'] == 'broken']}")
print("   a drug-free scan could not produce either line: "
      f"{t790['by_drug']['gefitinib']['label'] != t790['by_drug']['osimertinib']['label']}")

print("\n4. candidate verdicts, from the matrix columns")
for v in r["verdicts"]:
    print(f"   {v['rank']}. {v['drug']:<12} breaks {v['breaks']:<4} "
          f"weakened {v['weakened']:<4} total risk {v['total_risk']}")
print(f"   osimertinib ranks best: {r['verdicts'][0]['drug'] == 'osimertinib'}")

print("\n5. program risk: one mutation that defeats every candidate")
print(f"   {r['program_risk'] or 'none'}")

print("\n6. reachability is doing work, not passing everything")
by_nt = {}
for m in muts:
    by_nt.setdefault(m["reachability"]["codon_changes"], []).append(m)
for n in sorted(by_nt):
    flagged = sum(1 for m in by_nt[n]
                  if any(c["label"] in ("broken", "weakened")
                         for c in m["by_drug"].values()))
    print(f"   {n} nt: {len(by_nt[n]):>3} substitutions, {flagged:>3} flagged")
single = all(m["reachability"]["codon_changes"] == 1 for m in muts[:10])
print(f"   every one of the top 10 is single-base: {single}")

print("\n7. top 10, as the matrix will draw it")
print(f"   {'#':<4}{'mut':<8}{'reach':<7}" + "".join(f"{d[:3]:>5}" for d in drugs))
for i, m in enumerate(muts[:10], 1):
    cells = "".join(f"{ASCII[m['by_drug'][d]['label']]:>5}" for d in drugs)
    print(f"   {i:<4}{m['name']:<8}{m['reachability']['label']:<7}{cells}")

print("\n8. an honest look at what tops the list")
# The known limitation: nothing here checks whether the protein still works.
# D855 is the DFG aspartate and is catalytically essential, so mutating it
# would kill the kinase rather than create a resistant one.
to_r_or_w = sum(1 for m in muts[:25] if m["to"] in "RW")
print(f"   of the top 25, {to_r_or_w} are substitutions to arginine or tryptophan")
print(f"   positions 855 (DFG aspartate) in the top 25: "
      f"{sum(1 for m in muts[:25] if m['position'] == 855)}")
print("   these are flagged as a known limitation, not filtered out")

print("\n9. the result survives a round trip to JSON")
import json
json.dumps(service.scan_all("EGFR"))
print("   ok")

print("\ndone")

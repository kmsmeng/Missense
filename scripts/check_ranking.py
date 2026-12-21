# Check the ranked mutation list: the primary output of the tool.
# Run from the project root:  python scripts/check_ranking.py
#
# The two cases this must get right, because the whole claim rests on them:
#   T790M  flagged for gefitinib and erlotinib, NOT for osimertinib
#   C797S  top of the list for osimertinib
# Same protein, same kind of substitution, opposite verdicts per drug - which
# is why the ranking is per drug and cannot be shared across candidates.
#
# Console output is ASCII; the Unicode glyphs in the data are for the page.

import os
import sys
sys.path.insert(0, os.getcwd())

from analysis import service

ASCII = {"broken": "X", "weakened": "~", "holds": ".", "unknown": "?"}
DRUGS = list(service.drugs("EGFR"))

results = {d: service.triage("EGFR", d) for d in DRUGS}

print("=" * 74)
print("Each drug's own ranking, top 8")
print("=" * 74)
for drug, r in results.items():
    print(f"\n{drug.upper()}  ({r['pdb']})")
    print(f"  {r['summary']}")
    print(f"  {'#':>3}  {'mutation':9} {'':2} {'risk':>6}  {'reach':6} {'A':>5}  reason")
    for x in r["ranked"][:8]:
        print(f"  {x['rank']:>3}. {x['name']:9} {ASCII[x['label']]:2} "
              f"{x['risk']:>6}  {x['reachability']['label']:6} "
              f"{x['distance']:>5}  {x['reason'][:58]}")

print("\n" + "=" * 74)
print("The same substitution, opposite answers per drug")
print("=" * 74)
EXPECT = {
    "T790M": {"erlotinib": True, "gefitinib": True, "osimertinib": False},
    "C797S": {"erlotinib": False, "gefitinib": True, "osimertinib": True},
}
for name, per_drug in EXPECT.items():
    print(f"\n  {name}")
    for drug, want in per_drug.items():
        hit = next((x for x in results[drug]["ranked"] if x["name"] == name), None)
        got = hit is not None
        where = f"rank {hit['rank']:>3} of {len(results[drug]['ranked'])}" if hit else "not flagged"
        print(f"    {drug:<12} {where:<22} "
              f"{'ok' if got == want else 'MISS, wanted ' + ('flagged' if want else 'not flagged')}")

print("\n" + "=" * 74)
print("Invariants")
print("=" * 74)
for drug, r in results.items():
    ranked = r["ranked"]
    risks = [x["risk"] for x in ranked]
    f = r["funnel"]
    checks = {
        "sorted worst first": risks == sorted(risks, reverse=True),
        "ranks are 1..n": [x["rank"] for x in ranked] == list(range(1, len(ranked) + 1)),
        "every row flagged": all(x["label"] in ("broken", "weakened") for x in ranked),
        "every row has a reason": all(x["reason"] for x in ranked),
        "every row has a glyph": all(x["glyph"] for x in ranked),
        "funnel adds up": f["shown"] == len(ranked) <= f["flagged"] <= f["in_pocket"],
        "pocket arithmetic": f["in_pocket"] == f["pocket_residues"] * 19,
        "no discounted row": not any(
            x["position"] in r["discounted"]["positions"] for x in ranked),
    }
    bad = [k for k, v in checks.items() if not v]
    print(f"  {drug:<12} {'all ok' if not bad else 'FAILED: ' + ', '.join(bad)}")

print("\n" + "=" * 74)
print("The export carries every number behind a row")
print("=" * 74)
r = results["osimertinib"]
rows = service.export_rows(r)
print(f"  {len(rows)} rows, {len(service.EXPORT_COLUMNS)} columns")
print(f"  columns: {', '.join(service.EXPORT_COLUMNS)}")
missing = [c for c in service.EXPORT_COLUMNS if c not in rows[0]]
extra = [c for c in rows[0] if c not in service.EXPORT_COLUMNS]
print(f"  header matches the rows: {not missing and not extra}"
      + (f"  missing {missing} extra {extra}" if missing or extra else ""))
print(f"  filename: {service.export_filename(r)}")
print("\n  first row:")
for k, v in rows[0].items():
    print(f"    {k:18} {v}")

print("\ndone")

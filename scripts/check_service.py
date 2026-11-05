# Step 6 check: the whole pipeline through one function call.
# Run from the project root:  python scripts/check_service.py

import os, sys, json
sys.path.insert(0, os.getcwd())

from analysis import service
from analysis.service import ServiceError

print("targets:", service.targets())
print("drugs:  ", json.dumps(service.drugs("EGFR")))

print("\n" + "=" * 68)
r = service.rank("EGFR", "T790M")
print(r["summary"])
print("=" * 68)
for d in r["ranked"]:
    print(f"\n  {d['order']}. {d['drug']}  [{d['label_text']}]  score {d['score']}  ({d['pdb']})")
    print(f"     {d['explanation']}")
print(f"\n  position context: {r['tolerance']['position']['conservation']}, "
      f"variant score {r['tolerance']['variant']['score']}")
print(f"  heatmap window: {r['heatmap_window']['start']}-{r['heatmap_window']['end']}")
print(f"  warnings: {r['warnings'] or 'none'}")

print("\n" + "=" * 68)
r = service.rank("EGFR", "C797S", selected=["osimertinib", "gefitinib"])
print(r["summary"])
print("=" * 68)
for d in r["ranked"]:
    print(f"  {d['order']}. {d['drug']:<12} [{d['label_text']:<15}] {d['explanation']}")

# input validation: every one of these should give a clear message, not a crash
print("\n=== error handling")
BAD = [("EGFR", "T790X"), ("EGFR", "K790M"), ("EGFR", "T9999M"), ("EGFR", "T790del"),
       ("EGFR", "T790T"), ("EGFR", "nonsense"), ("BRAF", "V600E")]
for target, mut in BAD:
    try:
        service.rank(target, mut)
        print(f"  {target} {mut:<10} NO ERROR RAISED  <-- problem")
    except ServiceError as e:
        print(f"  {target} {mut:<10} {e}")

try:
    service.rank("EGFR", "T790M", selected=[])
except ServiceError as e:
    print(f"  {'no drugs picked':<17} {e}")

# the three input formats should agree
a = service.rank("EGFR", "T790M")["mutation"]
b = service.rank("EGFR", "p.T790M")["mutation"]
c = service.rank("EGFR", "Thr790Met")["mutation"]
print(f"\n  formats agree: {a == b == c}  ({a['text']})")

# scan mode
print("\n=== scan mode: osimertinib")
s = service.scan("EGFR", "osimertinib", limit=5)
print(f"  pocket residues ({len(s['pocket_residues'])}): {s['pocket_residues']}")
print(f"  {s['total']} substitutions scored, top 5:")
for r2 in s["ranked"]:
    am = r2["tolerance"]
    print(f"    {r2['text']:<8} {r2['score']:<6} {r2['label_text']:<16} "
          f"AlphaMissense {am['score'] if am else '-'}")
print(f"  note: {s['note']}")

# heatmap data
h = service.heatmap("EGFR", 785, 800)
print(f"\n=== heatmap window 785-800: matrix {h['matrix'].shape}, "
      f"contacts per drug { {k: len(v) for k, v in h['contacts'].items()} }")

# the result must survive a round trip to JSON, since the UI will serialise it
json.dumps(service.rank("EGFR", "T790M"))
print("\nrank() result is JSON-serialisable: OK")

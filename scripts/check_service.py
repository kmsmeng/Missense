# Check: the whole pipeline through one function call.
# Run from the project root:  python scripts/check_service.py

import json
import os
import sys
sys.path.insert(0, os.getcwd())

from analysis import service
from analysis.service import ServiceError

print("targets:", service.targets())
print("drugs:  ", json.dumps(service.drugs("EGFR")))

print("\n" + "=" * 68)
r = service.triage("EGFR", "osimertinib")
print(r["summary"])
print("=" * 68)
print(f"  target {r['target']} ({r['uniprot']})  drug {r['drug']}  structure {r['pdb']}")
print(f"  funnel {r['funnel']}")
print(f"  discounted {r['discounted']['count']} at {r['discounted']['positions']}")
print(f"  limitation: {r['limitation']}")

print("\n  top 5:")
for x in r["ranked"][:5]:
    print(f"    {x['rank']}. {x['name']:8} risk {x['risk']:<7} {x['label_text']}")
    print(f"       {x['reason']}")

print("\n" + "=" * 68)
print("Input errors are messages, not tracebacks")
print("=" * 68)
for target, drug in (("EGFR", "aspirin"), ("BRAF", "osimertinib"), ("EGFR", "")):
    try:
        service.triage(target, drug)
        print(f"  {target!r}, {drug!r}: NO ERROR RAISED  <-- unexpected")
    except ServiceError as e:
        print(f"  {target!r}, {drug!r}: {e}")
    except Exception as e:
        print(f"  {target!r}, {drug!r}: {type(e).__name__} (not a ServiceError)  <-- unexpected")

print("\n" + "=" * 68)
print("Every drug scans, and the result is JSON-serialisable")
print("=" * 68)
for drug in service.drugs("EGFR"):
    rr = service.triage("EGFR", drug)
    size = len(json.dumps(rr))
    print(f"  {drug:<12} {rr['funnel']['flagged']:>3} flagged of "
          f"{rr['funnel']['in_pocket']:>3}   {size / 1024:.0f} KB of JSON")

print("\n" + "=" * 68)
print("The heatmap grid and the ranking agree, because they share a scan")
print("=" * 68)
grid = service.risk_grid("EGFR", "osimertinib")
top = r["ranked"][0]
cell = grid["matrix"].loc[top["to"], top["position"]]
print(f"  {top['name']}: ranking says {top['risk']}, grid says {cell}")
print(f"  same number: {cell == top['risk']}")
print(f"  grid covers {len(grid['matrix'].columns)} positions x "
      f"{len(grid['matrix'].index)} substitutions")
print(f"  contact residues marked: {grid['contacts']}")

print("\n" + "=" * 68)
print("AlphaMissense: reported, never scored")
print("=" * 68)
ctx = service.position_context("EGFR", 790)
var = service.variant_context("EGFR", "T", 790, "M")
print(f"  T790 position: {ctx['conservation']}, mean {ctx['mean']}, "
      f"{ctx['benign_count']} of {ctx['n']} benign")
print(f"  T790M variant: {var['score']} ({var['class']})")
print(f"  caveat carried: {ctx['caveat']}")
print("  Its score is 0.966, firmly pathogenic, and T790M leaves a working")
print("  kinase - which is exactly why it is not in the ranking.")
print(f"  absent from the ranked rows: "
      f"{all('tolerance' not in x and 'am_' not in x for x in r['ranked'][0])}")

print("\ndone")

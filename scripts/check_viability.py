# Check: does the catalytic viability filter remove dead kinases without
# burying real resistance mutations?
# Run from the project root:  python scripts/check_viability.py
#
# This is the second attempt at the "would the protein still work" question.
# The first used AlphaMissense and failed (scripts/check_tolerance.py has the
# evidence). The difference this time is meant to be selectivity, so that is
# what this script tests: does it hit the four residues it names, and nothing
# else?

import os
import sys
sys.path.insert(0, os.getcwd())

from analysis import service, viability
from analysis.structure import fetch_sequence, load_complex
from analysis.targets import TARGETS

TARGET = "EGFR"
seq = fetch_sequence("P00533")

print("=" * 72)
print("Does the catalytic filter hit what it claims, and only that?")
print("=" * 72)

# The list is now DETECTED from the sequence and structures rather than read
# from a per-target table (analysis/motifs.py). resolve() is how the app gets
# it, so it is what this script tests. scripts/check_motifs.py tests the
# detection itself against fifteen kinases.
_complexes = [load_complex(d["pdb"], d["ligand"], seq)
              for d in TARGETS[TARGET]["drugs"].values()]
_resolved = viability.resolve(TARGET, seq, _complexes)
ESSENTIAL = _resolved["essential"]

print("\n1. The list names the residues it says it does\n")
print(f"   source: {_resolved['source']}")
print(f"   curated: {viability.curated_positions(TARGET)}   "
      f"resolved: {sorted(ESSENTIAL)}\n")
for pos in sorted(ESSENTIAL):
    factor, note = viability.factor(ESSENTIAL, pos)
    print(f"   {seq[pos - 1]}{pos}  factor {factor}  {note}")

print("\n2. An ordinary pocket residue is untouched\n")
for pos in (790, 797, 718, 719):
    factor, note = viability.factor(ESSENTIAL, pos)
    ok = "ok" if factor == 1.0 and note is None else "UNEXPECTED"
    print(f"   {seq[pos - 1]}{pos}  factor {factor}  note {note}  {ok}")
print("\n   G719 matters most here. It is conserved and catalytically")
print("   important, so a list built from 'conserved motifs' would include")
print("   it - but G719S/A/C are activating EGFR mutations seen in patients.")
print("   Damaging to catalysis is not the same claim as not viable.")

print("\n3. What it does to each drug's ranking\n")
KNOWN = {"T790M": "gatekeeper, resists gefitinib and erlotinib",
         "C797S": "removes the cysteine osimertinib bonds to",
         "L718Q": "known osimertinib resistance",
         "G719S": "activating, must NOT be buried"}
DEAD = ["D855V", "D855Y", "D855G", "K745T", "K745M"]

for drug in service.drugs(TARGET):
    r = service.triage(TARGET, drug)
    ranked = {x["name"]: x for x in r["ranked"]}
    print(f"   --- {drug} ---")
    print(f"   top 6: {[x['name'] for x in r['ranked'][:6]]}")
    print(f"   flagged {r['funnel']['flagged']} of {r['funnel']['in_pocket']}, "
          f"discounted {r['discounted']['count']} at {r['discounted']['positions']}")
    for name, why in KNOWN.items():
        hit = ranked.get(name)
        where = f"rank {hit['rank']} (risk {hit['risk']})" if hit else "not flagged"
        print(f"     {name:7} {where:<24} {why}")
    still = [d for d in DEAD if d in ranked]
    print(f"     dead-kinase substitutions still ranked: {still or 'none'}"
          f"  {'ok' if not still else 'PROBLEM'}")
    print()

print("4. A discounted substitution can never reach the flagged band\n")
# This is why the filter is reported as a count in the bar rather than as a
# marker on a row: the discount is heavy enough that no catalytic substitution
# survives to be a row at all. If that ever changes, the UI needs a per-row
# marker and this check should start failing.
out = service._matrix_for(TARGET, ["osimertinib"], 4.0)
worst = max((m["by_drug"]["osimertinib"]["risk"] for m in out["mutations"]
             if m["reachability"]["viability_factor"] < 1.0), default=0)
print(f"   highest risk any discounted substitution reaches: {worst}")
print(f"   weakened band starts at 0.15, so it stays invisible: {worst < 0.15}")

print("\n5. The two reachability components are recorded separately\n")
m = next(x for x in out["mutations"] if x["name"] == "D855V")
reach = m["reachability"]
print(f"   D855V codon {reach['codon']}: codon_factor {reach['codon_factor']}, "
      f"viability_factor {reach['viability_factor']}, combined {reach['factor']}")
print(f"   product is the combined factor: "
      f"{round(reach['codon_factor'] * reach['viability_factor'], 4) == reach['factor']}")
print("   Kept apart so the CSV can show which one did the discounting.")

print("\n" + "=" * 72)
print("""
WHAT THIS DOES NOT FIX

The filter clears the dead kinases out of the head of the list. It does not
make the property term good. For erlotinib and gefitinib the top is still
dominated by substitutions to arginine, because a greasy-to-charged swap maxes
the Kyte-Doolittle term wherever it lands, and that scale was built to find
membrane segments rather than to judge whether a side chain complements a drug.
T790M remains mid-list for both. A side-chain burial term is the next thing to
try, and until then the honest framing stays prioritisation, not prediction.
""")
print("=" * 72)

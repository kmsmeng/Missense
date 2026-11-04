# Step 2 check: the pocket residues each drug touches, at two cutoffs.
# Run from the project root:  python scripts/check_contacts.py

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import load_complex, fetch_sequence, residue_at
from analysis.contacts import contact_map, distance_to_drug

# residues with known roles: gatekeeper, hinge, covalent site, a resistance site
WATCH = {718: "L718 (resistance site)", 790: "T790 (gatekeeper)",
         793: "M793 (hinge)", 797: "C797 (covalent site)"}

t = TARGETS["EGFR"]
seq = fetch_sequence(t["uniprot"])

for drug, d in t["drugs"].items():
    cx = load_complex(d["pdb"], d["ligand"], seq)
    print(f"=== {drug} ({d['pdb']})")
    for cutoff in (4.0, 4.5):
        cm = contact_map(cx, cutoff)
        print(f"  {cutoff} A: {len(cm)} contacts: "
              + " ".join(f"{v['aa']}{p}" for p, v in cm.items()))

    cm = contact_map(cx, 4.0)
    print("  details at 4.0 A:")
    for p, v in cm.items():
        print(f"    {v['aa']}{p:<5} {v['min_dist']:>5} A  {v['atoms']:>2} atoms  {v['part']}")
    print("  watched residues:")
    for p, label in WATCH.items():
        res = residue_at(cx, p)
        status = "CONTACT" if p in cm else "no contact"
        print(f"    {label:24} {distance_to_drug(cx, res):>5} A  {status}")
    print()

# Phase 2 gate: every drug structure loads, the drug is found, and after the
# numbering shift residue 790 is T and residue 797 is C, as in UniProt.
# Run from the project root:  python scripts/check_structures.py

import os, sys
sys.path.insert(0, os.getcwd())

from analysis.targets import TARGETS
from analysis.structure import load_complex, fetch_sequence, residue_at

for target, t in TARGETS.items():
    seq = fetch_sequence(t["uniprot"])
    print(f"{target} ({t['uniprot']}), {len(seq)} residues. UniProt: 790={seq[789]}, 797={seq[796]}\n")

    for drug, d in t["drugs"].items():
        cx = load_complex(d["pdb"], d["ligand"], seq)
        n = cx["numbering"]

        def show(pos):
            res = residue_at(cx, pos)
            return f"{res.get_resname()}{res.id[1]}" if res else "not modelled"

        print(f"{drug:12} {d['pdb']}  chain {cx['chain'].id}  ligand {d['ligand']} "
              f"({len(cx['ligand'])} atoms)  offset {cx['offset']:+d}")
        print(f"{'':12} numbering: {n['matches']}/{n['checked']} match UniProt; "
              f"differences: {n['mismatches'] or 'none'}")
        print(f"{'':12} UniProt 790 -> file {show(790)},  797 -> file {show(797)},  "
              f"covalent bond to: {cx['covalent'] or 'none'}"
              f"  (table says {d['covalent_residue']})\n")

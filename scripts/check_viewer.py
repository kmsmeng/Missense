# Step 7b check: the data handed to the 3D viewer is correct.
#
# The risk this guards against: Biopython and 3Dmol both parse the mmCIF, and
# if they disagree about residue numbering the viewer would silently mark the
# WRONG residue. So we read the raw _atom_site table ourselves and confirm that
# the residue number and coordinate we emit point at the same atom any parser
# reading the auth_* columns would find.
#
# Run from the project root:  python scripts/check_viewer.py

import os, sys
sys.path.insert(0, os.getcwd())

from analysis import service
from analysis.targets import TARGETS
from ui import viewer

POS = 790   # UniProt numbering


def raw_atom(path, chain, resi, atom_name="CA"):
    """Find one atom in the raw mmCIF, using only the auth_* columns."""
    cols, rows, in_loop = [], [], False
    with open(path, encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1].split()[0])
                in_loop = True
            elif in_loop and (s.startswith("ATOM") or s.startswith("HETATM")):
                rows.append(s.split())
            elif in_loop and s == "#":
                break
    idx = {c: i for i, c in enumerate(cols)}
    for r in rows:
        if (r[idx["auth_asym_id"]] == chain
                and r[idx["auth_seq_id"]] == str(resi)
                and r[idx["label_atom_id"]] == atom_name):
            return {"comp": r[idx["label_comp_id"]],
                    "coord": [float(r[idx["Cartn_x"]]), float(r[idx["Cartn_y"]]),
                              float(r[idx["Cartn_z"]])]}
    return None


print(f"Checking the viewer payload for UniProt position {POS}\n")
ok = True
for drug in TARGETS["EGFR"]["drugs"]:
    v = service.structure_view("EGFR", drug, POS)
    m = v["mutation"]
    path = f"data/structures/{v['pdb']}.cif"

    raw = raw_atom(path, v["chain"], m["file_resi"])
    coords_match = raw and all(abs(a - b) < 0.01 for a, b in zip(raw["coord"], m["coord"]))

    print(f"{drug:12} {v['pdb']}  chain {v['chain']}  offset {v['offset']:+d}")
    print(f"{'':12} UniProt {POS} -> file resi {m['file_resi']}, residue {m['ref']}")
    print(f"{'':12} raw mmCIF at that number: {raw['comp'] if raw else 'NOT FOUND'}")
    print(f"{'':12} coordinates agree: {coords_match}")
    print(f"{'':12} ligand {v['ligand']}, {len(v['contacts'])} pocket residues, "
          f"covalent resi {v['covalent_resi']}")

    if not raw or not coords_match:
        ok = False
        print(f"{'':12} ^^ MISMATCH: the viewer would mark the wrong residue")
    elif raw["comp"] not in ("THR",):
        ok = False
        print(f"{'':12} ^^ expected THR at position 790")

    # the HTML must carry the structure and name the ligand
    html = viewer.structure_html(v)
    size = len(html) // 1024
    print(f"{'':12} html {size}KB, contains ligand code: {v['ligand'] in html}, "
          f"cdn pinned: {'3dmol@2.4.2' in html}\n")

print("all viewer payloads correct" if ok else "PROBLEM FOUND")

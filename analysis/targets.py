"""The built-in list of targets and drugs.

Each drug needs a crystal structure of that drug bound to the target, so the
list is curated by hand. Every entry here was checked on RCSB (rcsb.org).
All three structures are wild-type EGFR, so every drug starts from the same
normal pocket and we test mutations against it.
"""

TARGETS = {
    "EGFR": {
        "name": "Epidermal growth factor receptor (human)",
        "uniprot": "P00533",
        # MANE Select transcript, for the real codon at each position
        # (analysis/reachability.py). Checked: its CDS is 3633 nt and
        # translates to exactly the 1210-residue P00533 sequence.
        "transcript": "ENST00000275493",
        "drugs": {
            "erlotinib": {
                "pdb": "1M17",       # EGFR kinase domain + erlotinib, 2.6 A
                "ligand": "AQ4",     # erlotinib's 3-letter code inside the PDB file
                "covalent_residue": None,
            },
            "gefitinib": {
                "pdb": "4WKQ",       # EGFR kinase domain + gefitinib, 1.85 A
                "ligand": "IRE",
                "covalent_residue": None,
            },
            "osimertinib": {
                "pdb": "6JXT",       # EGFR 696-1022 wild type + osimertinib, 2.3 A
                "ligand": "YY3",
                "covalent_residue": 797,   # bonds to C797; C797S removes that cysteine
            },
        },
    },
}


def get_targets():
    return {k: v["name"] for k, v in TARGETS.items()}


def get_drugs(target):
    return TARGETS[target]["drugs"]

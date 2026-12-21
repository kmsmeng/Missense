"""The built-in list of targets and drugs.

Each drug needs a crystal structure of that drug bound to the target, so the
list is curated by hand. Every entry here was checked on RCSB (rcsb.org).
All three EGFR structures are wild-type, so every EGFR drug starts from the
same normal pocket and we test mutations against it.

This table and nothing else is what ties APOLLO to a particular protein. The
scoring, the structure handling, the codon reachability and - since
analysis/motifs.py replaced the curated catalytic table - the viability filter
are all target-agnostic. Adding a target is adding an entry here.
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
    "ABL1": {
        "name": "Abelson tyrosine kinase / BCR-ABL (human)",
        "uniprot": "P00519",
        # MANE Select, isoform 1a. Checked: its CDS is 3393 nt and translates
        # to exactly the 1130-residue P00519 sequence.
        #
        # ISOFORM NUMBERING IS THE TRAP ON THIS TARGET. ABL1 has two first
        # exons, giving isoform 1a (1130 aa) and isoform 1b (19 residues
        # longer). The clinical literature on imatinib resistance uses 1a
        # numbering, where the gatekeeper is T315 - so T315I, not T334I. P00519
        # canonical is 1a, which is why the two agree here. A tool built on 1b
        # would be off by 19 at every position and would still look plausible.
        "transcript": "ENST00000318560",
        "drugs": {
            "imatinib": {
                "pdb": "1IEP",       # ABL1 kinase domain + imatinib, 2.1 A
                                     # (Nagar et al. 2002). The DFG-out
                                     # inactive conformation imatinib selects
                                     # for, which is the conformation its
                                     # resistance mutations act on.
                "ligand": "STI",     # imatinib's code in the PDB (ex-STI-571)
                "covalent_residue": None,   # imatinib is not covalent
            },
        },
    },
}

# Residues where a structure legitimately disagrees with UniProt, with the
# reason, so structure.check_numbering's output can be read rather than
# squinted at. These are recorded, not suppressed: the alignment check still
# reports them.
#
# 1IEP's first four modelled residues (225-228) are a vector-derived cloning
# scar at the N-terminus of the construct, 20 residues from the nearest pocket
# residue (L248). N336S is a single unexplained substitution and is not a drug
# contact; it is flagged here rather than waved away.
KNOWN_MISMATCHES = {
    "1IEP": {
        225: "construct N-terminus (cloning scar), not ABL1 sequence",
        226: "construct N-terminus (cloning scar), not ABL1 sequence",
        227: "construct N-terminus (cloning scar), not ABL1 sequence",
        228: "construct N-terminus (cloning scar), not ABL1 sequence",
        336: "unexplained; not a drug contact, so it does not reach any score",
    },
}


def get_targets():
    return {k: v["name"] for k, v in TARGETS.items()}


def get_drugs(target):
    return TARGETS[target]["drugs"]

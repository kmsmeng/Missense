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
    "RPOB": {
        "name": "RNA polymerase beta subunit (M. tuberculosis)",
        "uniprot": "P9WGY9",
        # Not a kinase, and not human. This is the target that tests whether
        # anything here generalises past the one fold family everything else
        # was built on. Two things correctly go quiet on it: motifs.py finds
        # no kinase motifs so the viability filter abstains, and AlphaMissense
        # has no bacterial predictions so the tolerance panel has nothing.
        #
        # NUMBERING IS THE TRAP ON THIS TARGET, worse than ABL1's.
        #
        # The entire TB literature - and the WHO catalogue - numbers rpoB from
        # the H37Rv genome annotation, where the famous mutation is S450L.
        # UniProt P9WGY9 starts SIX residues earlier, so the same residue is
        # S456 here. The gene has an alternative start codon and UniProt flags
        # the H37Rv entry ALT_INIT; that is the whole story.
        #
        # Older papers add a third numbering: E. coli rpoB, where the same
        # residue is S531. So one mutation has three names - S531L, S450L and
        # S456L - and only the middle one is what a TB lab will say.
        #
        # We keep UniProt numbering internally, because every other module
        # assumes it. `literature_offset` converts for display only.
        "transcript": "CCP43410.1",   # H37Rv rpoB CDS, via ENA
        "cds_source": "ena",
        # The CDS begins at UniProt residue 7. Checked: it is 3519 nt and
        # translates to exactly P9WGY9[6:], 1172 residues, zero mismatches.
        # Positions 1-6 therefore have no codon and report no reachability,
        # which is true rather than convenient - they are nowhere near the
        # pocket, which starts at 434.
        "cds_offset": 6,
        # add to a UniProt position to get the number a TB paper would print
        "literature_offset": -6,
        "literature_numbering": "H37Rv rpoB (WHO catalogue)",
        "drugs": {
            "rifampicin": {
                "pdb": "5UHC",       # M. tuberculosis transcription initiation
                                     # complex + rifampicin, 3.8 A (Lin et al.
                                     # 2017). Chain C is rpoB and matches
                                     # P9WGY9 1:1, offset 0, 1126/1126.
                                     #
                                     # 3.8 A is LOW for what we do with it. The
                                     # EGFR structures are 1.85-2.6 A. Side
                                     # chain positions - and so buried area,
                                     # which AREA_FULL=40 was set from - are
                                     # less certain here. RNA polymerase is a
                                     # 400 kDa complex, so this is the regime
                                     # the field works in, not a bad structure.
                                     # Flagged in EXP-008 rather than hidden.
                "ligand": "RFP",     # rifampicin's code in the PDB
                "covalent_residue": None,   # rifampicin is not covalent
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

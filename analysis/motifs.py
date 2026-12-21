"""Find a kinase's catalytic residues from its own sequence and structure.

WHY THIS EXISTS
---------------
analysis/viability.py needs to know which positions are catalytically
essential, because a substitution there yields a dead kinase rather than a
resistant one. Until now that list was hand-curated, one entry per target,
written out by a person who looked the residues up. That works for one target
and does not scale: every new protein needs a biologist before the tool can
say anything, and the tool is meant to generalise to any drug-resistance
problem.

It does not have to be curated. The four residues are the same four residues in
every protein kinase, because every protein kinase has to do the same chemistry
to the same molecule of ATP, and three of the four sit in short sequence motifs
that are conserved precisely because of it. So they can be read off the
sequence instead of looked up.

The curated table stays, as the thing this module is checked against. If the
detector and the curation disagree on EGFR, the detector is wrong until shown
otherwise - see scripts/check_motifs.py.

WHAT IS AND IS NOT GENERAL
--------------------------
This generalises to PROTEIN KINASES. It is not a general tool for any protein:
a GPCR or a protease has no HRD motif and nothing here will fire on it, which
is the correct behaviour (abstain) rather than a hidden failure. Kinases are
most of the targeted-therapy resistance problem, so this covers most of what
APOLLO is for, but the limitation is real and is stated in docs/METHODS.md.

HOW THE DETECTION WORKS, AND WHY IT IS NOT JUST A REGEX
-------------------------------------------------------
Each motif on its own is ambiguous in a full-length protein. EGFR contains
'HKD' at 805 as well as the real 'HRD' at 835; ERBB2 contains three matches
for the DFG pattern. Taking the first hit, or the best hit, would be wrong
roughly a third of the time and would be wrong SILENTLY.

What disambiguates is the architecture of the kinase domain, which is far more
constrained than any single motif. The catalytic loop (HRD) and the magnesium-
binding motif (DFG) are always a short and nearly constant distance apart,
because the activation loop that runs between them has a conserved length.
Measured across fifteen human kinases, the HRD-to-DFG gap is exactly 20
residues in thirteen of them and 23 in ALK. So the rule is not "find HRD" but
"find the one HRD/DFG pair with a plausible kinase-domain spacing", and that
pair is unique in every kinase tested.

The beta-3 lysine is then anchored off the confirmed HRD rather than searched
for freely. The window is wide (60-260) because the receptor tyrosine kinases
with a kinase-insert domain - KIT, FLT3, PDGFRA - push the catalytic loop much
further from the beta-3 strand than ABL1 or BRAF do.

The alpha-C glutamate has no sequence motif at all. It is defined by what it
does: it forms a salt bridge to the beta-3 lysine, and that bridge is the
structural definition of the active conformation. So it is found geometrically,
from the structure, as a glutamate carboxylate within salt-bridge distance of
that lysine's NZ atom.

THE TRAP IN THE GEOMETRIC STEP
------------------------------
The salt bridge is only present when the kinase is in the active conformation.
Of the three EGFR structures in this project, two have it and one does not:

    1M17   E762 is 3.05 A from K745 NZ   (next nearest glutamate 9.43 A)
    4WKQ   E762 is 2.78 A                (next nearest 11.56 A)
    6JXT   E762 is 13.35 A - and E746 is 12.32 A, so it is NEARER

6JXT is in the alpha-C-out inactive conformation. A "nearest glutamate" rule
would confidently return E746 there, which is not the alpha-C glutamate and is
not catalytically essential. So the rule is a hard distance threshold with
abstention, never a nearest-neighbour search. Since the alpha-C glutamate is a
property of the protein and not of any one crystal, every structure available
for the target is polled and the structures that abstain simply do not vote.

ABSTENTION IS THE POINT
-----------------------
Every step here returns nothing rather than a guess when the evidence is
ambiguous. A position the detector misses is a known, visible gap in the
filter. A position the detector gets wrong silently buries real clinical
variants, which is the exact failure mode this project has already hit once
with AlphaMissense (analysis/tolerance.py). The asymmetry is deliberate:
MEK1's beta-3 context is 'VMARK', an arginine where the pattern wants a
hydrophobic, so no beta-3 lysine is reported for MEK1 and its other two
residues are reported normally.
"""

import re

from analysis.structure import is_amino_acid, one_letter, residue_at

# --- the motifs, with their known variants ---
#
# HRD: the histidine-arginine-aspartate catalytic loop. The middle residue
# varies (HGD in BRAF and KIT, HCD in RET, HKD elsewhere in EGFR), the
# flanking H and D do not.
HRD_PATTERN = r"H[RGCKA]D"

# DFG: aspartate-phenylalanine-glycine, which chelates the magnesium ion.
# DLG and DYG occur in some families, so the middle residue is relaxed.
DFG_PATTERN = r"D[FLWY]G"

# The beta-3 strand lysine, classically VAIK or VAVK. The hydrophobic
# positions tolerate substitution; the alanine and the lysine are the fixed
# part.
B3_PATTERN = r"[LIVMFYCA]A[LIVMFYCA]K"

# --- the spacing constraints that make the motifs unambiguous ---
#
# Residues from the HRD histidine to the DFG aspartate. Measured at exactly 20
# in EGFR, ABL1, BRAF, ERBB2, FGFR1, FLT3, RET, KIT, JAK2, MET, SRC, PDGFRA,
# BTK and MEK1, and 23 in ALK. The window is widened to 15-40 to allow for
# activation-loop length variation in families not tested here.
HRD_TO_DFG = (15, 40)

# Residues from the beta-3 lysine to the HRD histidine. Much wider, and it has
# to be: 93 in EGFR and ABL1, but 170 in KIT and 168 in FLT3, because those
# kinases carry a kinase-insert domain between the two lobes.
B3_TO_HRD = (60, 260)

# --- the geometric constraint for the alpha-C glutamate ---
#
# A salt bridge between a lysine NZ and a glutamate carboxylate oxygen. 4.0 A
# is the standard cutoff; the two EGFR structures that have the bridge measure
# 3.05 and 2.78 A, so there is comfortable margin. Exceeding it means the
# kinase is in an alpha-C-out conformation and this structure cannot answer the
# question, NOT that the nearest glutamate is the right one.
SALT_BRIDGE_MAX = 4.0

# What each detected residue is for, in the same voice as the curated table so
# the two can be compared and either can be shown in the UI.
WHY = {
    "beta-3 lysine":
        "positions the ATP phosphates for transfer; mutating it is the "
        "standard way to make a kinase-dead construct",
    "alpha-C glutamate":
        "forms the salt bridge to the beta-3 lysine that defines the active "
        "conformation; without it the kinase cannot switch on",
    "HRD aspartate":
        "the catalytic base, which positions the substrate for attack on ATP",
    "DFG aspartate":
        "chelates the magnesium ion that ATP needs to sit in the site",
}


def _matches(pattern, sequence):
    """1-based start positions of every match, overlapping ones included."""
    return [m.start() + 1 for m in re.finditer("(?=(%s))" % pattern, sequence)]


def catalytic_loop(sequence):
    """The HRD aspartate and the DFG aspartate, or (None, None, reason).

    Returns (hrd_asp, dfg_asp, note). Both are UniProt positions. They are
    found together because neither motif is unambiguous alone and the spacing
    between them is what identifies the real pair.
    """
    hrds = _matches(HRD_PATTERN, sequence)
    dfgs = _matches(DFG_PATTERN, sequence)
    lo, hi = HRD_TO_DFG
    pairs = [(h, d) for h in hrds for d in dfgs if lo <= d - h <= hi]

    if not pairs:
        return None, None, (
            "no HRD/DFG pair with kinase-domain spacing "
            "(HRD matches %s, DFG matches %s): not a protein kinase, or a "
            "family this detector does not cover" % (hrds or "none", dfgs or "none"))
    if len(pairs) > 1:
        return None, None, (
            "ambiguous: %d HRD/DFG pairs share a plausible spacing %s; "
            "abstaining rather than guessing" % (len(pairs), pairs))

    h, d = pairs[0]
    # The aspartate is the third residue of HRD and the first of DFG.
    return h + 2, d, "HRD at %d, DFG at %d, gap %d" % (h, d, d - h)


def beta3_lysine(sequence, hrd_his):
    """The beta-3 strand lysine, anchored upstream of a confirmed HRD.

    `hrd_his` is the position of the HRD histidine, i.e. hrd_asp - 2. Anchoring
    matters: searched freely the pattern hits twice in ALK and twice in KIT.
    """
    lo, hi = B3_TO_HRD
    hits = [m + 3 for m in _matches(B3_PATTERN, sequence)
            if lo <= hrd_his - m <= hi]
    if not hits:
        return None, ("no beta-3 lysine motif %d-%d residues upstream of the "
                      "HRD; MEK1 fails here, its context is VMARK"
                      % (lo, hi))
    if len(hits) > 1:
        return None, ("ambiguous: beta-3 lysine candidates at %s" % (hits,))
    return hits[0], "VAIK-type motif, lysine at %d" % hits[0]


def alpha_c_glutamate(cx, b3_lys):
    """The alpha-C glutamate, from the salt bridge to the beta-3 lysine.

    cx       a loaded complex from structure.load_complex
    b3_lys   UniProt position of the beta-3 lysine

    Returns (position, note) or (None, reason). Abstains when the structure is
    in an alpha-C-out conformation, where the bridge is broken and the nearest
    glutamate is the wrong answer - see the module docstring.
    """
    lys = residue_at(cx, b3_lys)
    if lys is None:
        return None, "the beta-3 lysine is not modelled in %s" % cx["pdb"]
    if one_letter(lys) != "K":
        return None, ("position %d is %s in %s, not the expected lysine"
                      % (b3_lys, one_letter(lys), cx["pdb"]))
    if "NZ" not in lys:
        return None, "the beta-3 lysine side chain is not resolved in %s" % cx["pdb"]

    nz = lys["NZ"]
    best = None
    for res in cx["chain"]:
        if not is_amino_acid(res) or one_letter(res) != "E":
            continue
        oxygens = [a for a in res if a.get_id() in ("OE1", "OE2")]
        if not oxygens:
            continue
        d = min(float(a - nz) for a in oxygens)
        if best is None or d < best[0]:
            best = (d, res.id[1] + cx["offset"])

    if best is None:
        return None, "no glutamate with a resolved carboxylate in %s" % cx["pdb"]
    d, pos = best
    if d > SALT_BRIDGE_MAX:
        return None, ("no salt bridge in %s: nearest glutamate E%d is %.2f A "
                      "from K%d NZ, beyond the %.1f A cutoff. This is an "
                      "alpha-C-out structure, so it cannot answer; E%d is "
                      "NOT the alpha-C glutamate."
                      % (cx["pdb"], pos, d, b3_lys, SALT_BRIDGE_MAX, pos))
    return pos, ("salt bridge to K%d at %.2f A in %s" % (b3_lys, d, cx["pdb"]))


def detect(sequence, complexes=()):
    """Every catalytic residue this protein's own sequence and structures give.

    sequence    the canonical UniProt sequence
    complexes   loaded complexes for this target, any number, used only for
                the alpha-C glutamate. More is better: each one either votes
                or abstains, and a target whose only crystal is alpha-C-out
                gets no alpha-C glutamate rather than the wrong one.

    Returns {"found": {pos: (motif_name, why)}, "notes": [...]}, where `notes`
    records what was found, what was skipped and why, so a reader can audit the
    call instead of taking it. Nothing here raises: a protein that is not a
    kinase yields an empty `found` and a note saying so.
    """
    found, notes = {}, []

    hrd_asp, dfg_asp, note = catalytic_loop(sequence)
    notes.append("catalytic loop: " + note)
    if hrd_asp is None:
        return {"found": found, "notes": notes}

    found[hrd_asp] = ("HRD aspartate", WHY["HRD aspartate"])
    found[dfg_asp] = ("DFG aspartate", WHY["DFG aspartate"])

    b3, note = beta3_lysine(sequence, hrd_asp - 2)
    notes.append("beta-3 lysine: " + note)
    if b3 is None:
        return {"found": found, "notes": notes}
    found[b3] = ("beta-3 lysine", WHY["beta-3 lysine"])

    # Poll every structure. Abstentions do not vote; disagreement between
    # structures that DO vote is a real problem and is reported as one.
    votes = {}
    for cx in complexes:
        pos, note = alpha_c_glutamate(cx, b3)
        notes.append("alpha-C glutamate: " + note)
        if pos is not None:
            votes.setdefault(pos, []).append(cx["pdb"])
    if len(votes) == 1:
        pos = next(iter(votes))
        found[pos] = ("alpha-C glutamate", WHY["alpha-C glutamate"])
    elif len(votes) > 1:
        notes.append("alpha-C glutamate: structures disagree (%s); abstaining"
                     % votes)
    elif complexes:
        notes.append("alpha-C glutamate: no structure had the salt bridge; "
                     "abstaining")

    return {"found": found, "notes": notes}

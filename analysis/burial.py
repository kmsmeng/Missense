"""How much of each residue the drug actually covers, and how much solvent is
left around it.

WHY THIS EXISTS
---------------
Until now the only geometry in the score was distance, plus a count of how many
heavy atoms fall inside a 4 A cutoff. Both are proxies, and the atom count is a
poor one. In 1M17, M793 has six atoms within 4 A of erlotinib but buries only
13 A squared of surface, while L844 has one atom within 4 A and buries 36.
Counting atoms inside a sphere measures how the side chain happens to be
oriented relative to an arbitrary cutoff; it does not measure contact.

Buried surface area measures contact directly, and it is the standard way to do
it. It is also target-general: it is a property of the geometry, needs no
per-protein curation and no fitting, which is why it belongs here rather than in
a weight somebody tuned.

THE TWO QUANTITIES, WHICH ARE NOT THE SAME THING
------------------------------------------------
buried_area   SASA(protein alone) - SASA(protein with the drug bound).
              The surface the drug covers: how much of this residue the drug
              is actually touching. Large means the drug leans on it.

rsa_holo      SASA(protein with the drug bound) / maximum for that amino acid.
              The surface still facing bulk solvent AFTER the drug has bound.
              Large means there is open space here.

They answer different questions and a residue can score high on both. D800 in
6JXT buries 46 A squared of surface against osimertinib - a real contact - and
still has a quarter of its surface in solvent, because it sits at the rim of
the pocket rather than inside it.

That distinction is the point of this module. A substitution at a buried
position has nowhere to put a bigger side chain and must either clash or
distort the pocket. The same substitution at a rim position can point the new
side chain into solvent and cost the drug very little. The old score could not
tell those apart, so it treated every arginine as catastrophic.

WHY THE APO SURFACE IS NOT THE MEASURE
--------------------------------------
The obvious thing to compute is "is this residue buried", from the structure
with the drug stripped out. It does not work, and it is worth recording why,
because the number looks reasonable until you check it. Removing the drug
leaves an empty pocket, and the pocket lining is then exposed to solvent:
measured that way L718 - the single largest contact in all three EGFR
structures - reads as about 50 percent exposed, as exposed as the rim residues.
The empty pocket is not solvent-accessible in any sense that matters, so the
drug has to be present for the exposure number to mean anything, and the
interface has to be measured as a difference rather than as a level.

WHAT THIS IS NOT
----------------
It is not a stability or folding term. A substitution in the protein core can
destabilise the fold without being anywhere near the drug, and nothing here
sees that. It also assumes the mutant pocket keeps the wild-type backbone: we
measure the surface the wild-type residue buries, not the surface the mutant
would. Both are stated in docs/METHODS.md.

COST
----
Shrake-Rupley on a few hundred residues, twice per structure. Cached per PDB
entry, because the geometry does not change between substitutions and a scan
asks for it four hundred times.
"""

import copy

from Bio.PDB.SASA import ShrakeRupley

from analysis.structure import is_amino_acid, one_letter

# Theoretical maximum solvent-accessible surface area per residue, in square
# angstroms, from Tien et al. (2013) PLoS ONE 8:e80635, table 1 (theoretical
# values). Needed to turn an absolute area into a fraction, so that a glycine
# and a tryptophan can be compared at all.
MAX_ACC = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

_cache = {}


def interface(cx):
    """Per-residue contact area and residual solvent exposure for a complex.

    Returns {uniprot_pos: {"buried_area": float, "rsa_holo": float}} for every
    standard amino acid in the chain, contact or not. A residue the drug never
    approaches simply has buried_area near zero, which is the honest answer and
    keeps callers from having to special-case the pocket boundary.

    Cached on the PDB id: one structure, one answer, however many substitutions
    are scored against it.
    """
    key = cx["pdb"]
    if key in _cache:
        return _cache[key]

    # Work on copies. The chain in cx is shared with every other caller, and
    # Shrake-Rupley writes a .sasa attribute onto the residues it is given.
    apo = copy.deepcopy(cx["chain"])
    for res in list(apo):
        # Drop water, ions and the drug itself: only the protein forms the
        # reference surface. Modified amino acids stay, since they are part of
        # the chain.
        if not is_amino_acid(res):
            apo.detach_child(res.id)

    holo = copy.deepcopy(apo)
    ligand = copy.deepcopy(cx["ligand"])
    # A fresh id, so adding it cannot collide with a residue already numbered
    # the same way in the chain.
    ligand.id = ("H_APOLLO_LIG", 99999, " ")
    holo.add(ligand)

    sr = ShrakeRupley()
    sr.compute(apo, level="R")
    sr.compute(holo, level="R")

    apo_sasa = {res.id[1]: res.sasa for res in apo}
    holo_sasa = {res.id[1]: res.sasa for res in holo if is_amino_acid(res)}

    out = {}
    for res in apo:
        aa = one_letter(res)
        if aa not in MAX_ACC:          # a modified residue with no reference max
            continue
        num = res.id[1]
        buried = apo_sasa[num] - holo_sasa[num]
        out[num + cx["offset"]] = {
            # Negative values are numerical noise around zero for residues far
            # from the drug; clamped so no caller has to think about it.
            "buried_area": round(max(0.0, float(buried)), 2),
            "rsa_holo": round(float(holo_sasa[num] / MAX_ACC[aa]), 4),
        }

    _cache[key] = out
    return out

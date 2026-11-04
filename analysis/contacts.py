"""Which protein residues touch the drug, and how closely.

A residue counts as a contact if any of its heavy atoms (anything but hydrogen)
is within CUTOFF angstroms of any heavy atom of the drug. 4 to 4.5 A is the
usual range for "touching" in a crystal structure; it's a convention, not a law,
so it is a parameter.

Everything here uses UniProt numbering, via structure.py.
"""

from Bio.PDB import NeighborSearch
from analysis.structure import is_amino_acid, one_letter

CUTOFF = 4.0
BACKBONE = {"N", "CA", "C", "O", "OXT"}   # the chain's spine; everything else is side chain


def _heavy(atoms):
    return [a for a in atoms if a.element not in ("H", "D")]


def contact_map(cx, cutoff=CUTOFF):
    """All residues in contact with the drug.

    Returns {uniprot_pos: info}, sorted by position, where info is
      aa         one-letter code in the structure
      min_dist   closest heavy-atom distance to the drug, in angstroms
      atoms      how many of the residue's heavy atoms are within the cutoff
      part       'side chain', 'backbone' or 'both': which part does the touching
    """
    ligand_atoms = _heavy(cx["ligand"])
    protein_atoms = _heavy(a for res in cx["chain"] if is_amino_acid(res) for a in res)

    # NeighborSearch puts atoms in a spatial grid, so "what is within 4 A of this
    # point" is fast instead of comparing every pair of atoms
    search = NeighborSearch(protein_atoms)

    found = {}   # residue -> {atom: closest distance to the drug}
    for la in ligand_atoms:
        for pa in search.search(la.coord, cutoff):
            d = pa - la                      # Bio.PDB: atom - atom = distance
            res = pa.get_parent()
            atoms = found.setdefault(res, {})
            atoms[pa] = min(d, atoms.get(pa, d))

    out = {}
    for res, atoms in found.items():
        names = {a.get_id() for a in atoms}
        bb, sc = bool(names & BACKBONE), bool(names - BACKBONE)
        out[res.id[1] + cx["offset"]] = {
            "aa": one_letter(res),
            "min_dist": round(float(min(atoms.values())), 2),   # float(): Bio.PDB gives numpy float32
            "atoms": len(atoms),
            "part": "both" if bb and sc else "backbone" if bb else "side chain",
        }
    return dict(sorted(out.items()))


def distance_to_drug(cx, res):
    """Closest heavy-atom distance from one residue to the drug, contact or not.

    Useful for a mutation just outside the cutoff: 4.3 A is 'nearly touching',
    15 A is 'far away', and the scoring should know the difference."""
    ligand_atoms = _heavy(cx["ligand"])
    return round(float(min(a - b for a in _heavy(res) for b in ligand_atoms)), 2)

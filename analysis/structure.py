"""Load a drug-bound structure and map its residue numbering to UniProt.

The trap this module exists for: a PDB file can number residues differently
from UniProt (1M17 counts from the mature protein, 24 lower than UniProt), and
a crystal is often an engineered mutant or has chemically modified residues.
So we never assume "residue 790" in the file is residue 790 of the protein.
We find the shift, check it, and everything this module returns uses UniProt
numbering.
"""

import os
import requests
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
# includes modified amino acids, e.g. CSX (oxidised cysteine) -> C, MSE -> M
from Bio.Data.PDBData import protein_letters_3to1_extended as THREE_TO_ONE

STRUCT_DIR = "data/structures"
CACHE_DIR = "data/cache"


def download(url, path, must_contain):
    """Check the content, write to .part, then rename, so a failed download
    never leaves a half-written file that looks valid."""
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    if must_contain not in r.text:
        raise ValueError(f"unexpected content from {url}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(r.text)
    os.replace(tmp, path)


def fetch_structure(pdb_id):
    """Path to the mmCIF file for a PDB entry, downloading it once."""
    path = f"{STRUCT_DIR}/{pdb_id}.cif"
    if not os.path.exists(path):
        download(f"https://files.rcsb.org/download/{pdb_id}.cif", path, must_contain="_atom_site")
    return path


def fetch_sequence(uniprot):
    """Canonical UniProt sequence as a plain string, cached."""
    path = f"{CACHE_DIR}/{uniprot}.fasta"
    if not os.path.exists(path):
        download(f"https://rest.uniprot.org/uniprotkb/{uniprot}.fasta", path, must_contain=">")
    with open(path, encoding="utf-8") as f:
        return "".join(line.strip() for line in f if not line.startswith(">"))


# ---------- residues ----------

def is_amino_acid(res):
    """True for protein residues, including modified ones like CSX.

    Biopython marks modified residues as 'hetero' (res.id[0] = 'H_CSX'), the same
    as water and drugs, so res.id[0] == ' ' alone would miss them. A modified
    residue still has a backbone CA atom and a known parent amino acid."""
    if res.id[0] == " ":
        return True
    return res.id[0].startswith("H_") and "CA" in res and res.get_resname() in THREE_TO_ONE


def one_letter(res):
    return THREE_TO_ONE.get(res.get_resname())


# ---------- numbering ----------

def find_offset(chain, sequence, max_shift=100):
    """The shift that makes the structure's numbers line up with UniProt.

    uniprot_number = file_number + offset. We try every shift from -100 to +100
    and keep the one where the most residues agree. For 1M17 that is +24."""
    residues = [(r.id[1], one_letter(r)) for r in chain if is_amino_acid(r)]

    def agree(shift):
        return sum(1 for num, aa in residues
                   if 1 <= num + shift <= len(sequence) and sequence[num + shift - 1] == aa)
    return max(range(-max_shift, max_shift + 1), key=agree)


def check_numbering(chain, sequence, offset):
    """Compare every protein residue with UniProt after applying the offset.

    Returns checked / matches / mismatches, where a mismatch like 'E866A' means
    UniProt has E at 866 and the crystal has A (usually an engineered mutation)."""
    checked, mismatches = 0, []
    for res in chain:
        if not is_amino_acid(res):
            continue
        pos = res.id[1] + offset
        if not 1 <= pos <= len(sequence):
            continue
        checked += 1
        if sequence[pos - 1] != one_letter(res):
            mismatches.append(f"{sequence[pos - 1]}{pos}{one_letter(res)}")
    return {"checked": checked, "matches": checked - len(mismatches), "mismatches": mismatches}


def residue_at(cx, pos):
    """The Bio.PDB residue at UniProt position `pos`, or None if not modelled."""
    num = pos - cx["offset"]
    for res in cx["chain"]:
        if is_amino_acid(res) and res.id[1] == num:
            return res
    return None


# ---------- the complex ----------

def load_complex(pdb_id, ligand_id, sequence):
    """Find the drug in the structure, the chain it sits in, and the numbering shift.

    Returns a dict (called `cx` elsewhere):
      chain      Bio.PDB chain of the protein holding the drug
      ligand     Bio.PDB residue of the drug (the first copy, if there are several)
      offset     add to a file residue number to get the UniProt number
      numbering  result of check_numbering, to show how well it lines up
      covalent   UniProt positions the drug is chemically bonded to
    """
    path = fetch_structure(pdb_id)
    model = MMCIFParser(QUIET=True).get_structure(pdb_id, path)[0]

    # every copy of the drug in the file (some crystals hold two or more)
    ligands = [res for res in model.get_residues() if res.get_resname() == ligand_id]
    if not ligands:
        raise ValueError(f"{pdb_id} has no ligand {ligand_id}")
    ligand = ligands[0]

    # the protein chain closest to that copy of the drug
    def distance_to_ligand(chain):
        return min(a - b for a in ligand for res in chain if is_amino_acid(res) for b in res)
    chains = [c for c in model if any(is_amino_acid(r) for r in c)]
    chain = min(chains, key=distance_to_ligand)

    offset = find_offset(chain, sequence)
    return {"pdb": pdb_id, "chain": chain, "ligand": ligand, "offset": offset,
            "numbering": check_numbering(chain, sequence, offset),
            "covalent": [n + offset for n in _covalent_links(path, ligand_id)]}


def _covalent_links(path, ligand_id):
    """File residue numbers the drug is covalently bonded to.

    mmCIF files list bonds in the _struct_conn table; 'covale' marks covalent ones."""
    d = MMCIF2Dict(path)
    if "_struct_conn.conn_type_id" not in d:
        return []
    links = set()
    rows = zip(d["_struct_conn.conn_type_id"],
               d["_struct_conn.ptnr1_label_comp_id"], d["_struct_conn.ptnr1_auth_seq_id"],
               d["_struct_conn.ptnr2_label_comp_id"], d["_struct_conn.ptnr2_auth_seq_id"])
    for kind, comp1, num1, comp2, num2 in rows:
        if kind != "covale":
            continue
        if comp1 == ligand_id and comp2 != ligand_id:
            links.add(int(num2))
        elif comp2 == ligand_id and comp1 != ligand_id:
            links.add(int(num1))
    return sorted(links)

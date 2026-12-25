"""Can this mutation actually happen? Codon distance from the real sequence.

Breaking the drug is only half of resistance. The mutation also has to be
reachable: DNA mutates one base at a time, so a substitution needing two or
three base changes at once is far rarer than one needing a single change.
Every famous resistance mutation we are chasing is a single-base change
(EGFR T790M ACG->ATG, C797S TGC->AGC, BCR-ABL T315I).

This is drug-independent, so it is computed ONCE per protein and reused for
every drug. That is the whole reason it is its own module: scanning four drugs
is one reachability pass plus four disruption passes.

Codon distance is one of the two components of the reachability axis. The other
is viability (analysis/viability.py): whether the protein that results is still
a working kinase. Both are properties of the mutation alone. They are combined
in service._matrix_for, not here, so that this module stays a pure function of
the gene sequence and can be checked on its own.

Accuracy note: the distance depends on the ACTUAL codon in the gene, not just
the amino acid. Threonine has four codons; only ACG reaches methionine in one
step, the other three need two. So we fetch the real coding sequence and read
the codon at that position, instead of taking the best case over all codons.
Using the best case would call many two-base changes "reachable" and quietly
destroy the filter.

The coding sequence is checked against the UniProt protein before use: if it
does not translate to exactly that protein, we refuse to use it rather than
read codons from the wrong frame or the wrong transcript.
"""

import os

from analysis.structure import download

CACHE_DIR = "data/cache"

BASES = "TCAG"

# The standard genetic code, written as NCBI translation table 1: one letter
# per codon, with codons in TCAG order on each base (TTT, TTC, TTA, TTG,
# TCT, ...). Built into a dict below rather than typed out as 64 pairs,
# because a typo in a hand-written table would be nearly invisible.
# scripts/check_reachability.py spot-checks it against known codons.
_TABLE = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")

GENETIC_CODE = {a + b + c: _TABLE[i * 16 + j * 4 + k]
                for i, a in enumerate(BASES)
                for j, b in enumerate(BASES)
                for k, c in enumerate(BASES)}

# codons that encode each amino acid, the lookup codon_distance needs
CODONS_FOR = {}
for _codon, _aa in GENETIC_CODE.items():
    CODONS_FOR.setdefault(_aa, []).append(_codon)

# How much a substitution's rarity counts against it. Hand-set, not fitted:
# single-base changes dominate what is actually seen in tumour sequencing,
# two-base changes are rare, three-base changes essentially do not occur as a
# single event. The exact numbers are a judgement call and are meant to be
# argued with; the ordering is the part we are confident in.
REACH_FACTOR = {1: 1.0, 2: 0.2, 3: 0.02}

REACH_LABEL = {1: "1 nt", 2: "2 nt", 3: "3 nt"}


def translate(cds):
    """Protein sequence for a coding sequence, stopping at the first stop codon."""
    out = []
    for i in range(0, len(cds) - 2, 3):
        aa = GENETIC_CODE.get(cds[i:i + 3].upper())
        if aa is None:          # an ambiguity code such as N
            out.append("X")
        elif aa == "*":
            break
        else:
            out.append(aa)
    return "".join(out)


# Where a coding sequence can be downloaded from. Ensembl serves the human
# MANE transcripts; ENA serves bacterial CDSs by their EMBL protein id, which
# is how M. tuberculosis arrives (it is not in the Ensembl endpoint above).
CDS_SOURCES = {
    "ensembl": ("https://rest.ensembl.org/sequence/id/{id}"
                "?type=cds;content-type=text/x-fasta"),
    "ena": "https://www.ebi.ac.uk/ena/browser/api/fasta/{id}",
}


def fetch_cds(transcript, sequence, source="ensembl", offset=0):
    """The coding sequence for a transcript, downloaded once, checked, cached.

    `sequence` is the UniProt protein this CDS must translate to. A transcript
    that encodes a different isoform would silently shift every codon, so a
    mismatch raises instead of returning something plausible.

    `offset` handles a CDS whose numbering starts later than UniProt's. The
    only case so far is M. tuberculosis rpoB: UniProt P9WGY9 begins six
    residues before the H37Rv genome annotation, which is the numbering the
    whole TB literature uses. The two disagree because the gene has an
    alternative start codon - UniProt flags the H37Rv entry ALT_INIT.

    Rather than renumber the protein (every other module here assumes UniProt
    numbering is the one ruler), the returned CDS is LEFT-PADDED with `offset`
    codons of "NNN". Indexing then stays identical for every target, and the
    padded positions report no codon rather than a wrong one - see
    reachability(), which treats an N as "no coding sequence here".
    """
    path = f"{CACHE_DIR}/CDS-{transcript}.fasta"
    if not os.path.exists(path):
        url = CDS_SOURCES[source].format(id=transcript)
        download(url, path, must_contain=">")
    with open(path, encoding="utf-8") as f:
        cds = "".join(line.strip() for line in f if not line.startswith(">")).upper()

    # The CDS covers UniProt positions offset+1 onward, so that is the slice of
    # the protein it has to reproduce - exactly, as before.
    protein = translate(cds)
    expected = sequence[offset:]
    if protein != expected:
        raise ValueError(
            f"{transcript} does not encode the expected protein "
            f"({len(protein)} residues translated, {len(expected)} expected "
            f"at offset {offset}); it may be a different isoform.")

    return "NNN" * offset + cds


def codon_at(cds, pos):
    """The codon for residue `pos` (1-based), or None if beyond the sequence."""
    i = (pos - 1) * 3
    return cds[i:i + 3] if 0 <= i and i + 3 <= len(cds) else None


def codon_distance(codon, alt):
    """Fewest base changes from this exact codon to any codon encoding `alt`.

    Returns 1, 2 or 3, or None if `alt` is not a standard amino acid.
    """
    targets = CODONS_FOR.get(alt)
    if not targets or codon is None:
        return None
    return min(sum(a != b for a, b in zip(codon, t)) for t in targets)


def reachability(cds, pos, ref, alt):
    """How easily DNA can produce this substitution.

    Returns:
      codon          the wild-type codon actually used at this position
      codon_changes  base changes needed: 1, 2 or 3
      factor         0-1 multiplier for the risk score (see REACH_FACTOR)
      label          short text for the UI, e.g. "1 nt"
      single         True if one base change is enough
    """
    codon = codon_at(cds, pos)
    if codon is None:
        return None

    # Padding from fetch_cds: this position is inside the protein but outside
    # the coding sequence we have. Unknown, not zero - so the caller gets None
    # and the substitution carries no reachability rather than a made-up one.
    if "N" in codon:
        return None

    # the codon must actually encode the residue we were told sits here
    if GENETIC_CODE.get(codon) != ref:
        raise ValueError(f"codon {codon} at position {pos} encodes "
                         f"{GENETIC_CODE.get(codon)}, not {ref}")

    n = codon_distance(codon, alt)
    if n is None:
        return None
    return {"codon": codon, "codon_changes": n,
            "factor": REACH_FACTOR[n], "label": REACH_LABEL[n],
            "single": n == 1}

import re
from dataclasses import dataclass

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}
ONE_LETTERS = set(THREE_TO_ONE.values())


class VariantParseError(ValueError):
    """The message is safe to show directly to the user."""


@dataclass(frozen=True)
class Variant:
    gene: str
    ref: str
    pos: int
    alt: str


_THREE = re.compile(r"^(?:p\.)?([A-Za-z]{3})(\d+)([A-Za-z]{3})$")
_ONE = re.compile(r"^(?:p\.)?([A-Za-z])(\d+)([A-Za-z])$")
_NOT_SUB = re.compile(r"(del|ins|dup|fs|ext|\*|Ter|=)", re.I)


def _one(code):
    c = code.upper() if len(code) == 1 else THREE_TO_ONE.get(code.capitalize())
    if c not in ONE_LETTERS:
        raise VariantParseError(f"'{code}' is not a standard amino acid.")
    return c


def parse_variant(text):
    parts = text.strip().replace(":", " ").split()
    if len(parts) != 2:
        raise VariantParseError("Enter a gene and a protein change, for example: TP53 R175H")
    gene, change = parts[0].upper(), parts[1]
    m = _THREE.match(change) or _ONE.match(change)
    if not m:
        if _NOT_SUB.search(change):
            raise VariantParseError(
                "Only single amino-acid substitutions are supported "
                "(deletions, insertions, frameshifts and stop codons are not supported yet).")
        raise VariantParseError(f"Could not read '{change}'. Use a form like R175H, p.R175H or Arg175His.")
    ref, pos, alt = _one(m.group(1)), int(m.group(2)), _one(m.group(3))
    if pos < 1:
        raise VariantParseError("Position must be 1 or greater.")
    if ref == alt:
        raise VariantParseError("Reference and alternate amino acids are identical.")
    return Variant(gene, ref, pos, alt)
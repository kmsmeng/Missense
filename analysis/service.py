"""The functions the app calls. One request in, one plain dict out.

This is the only layer that knows how the pieces fit together: it validates
the mutation, loads the structures, scores each drug, attaches the evidence
and the explanation, and returns something the UI can render without doing
any analysis of its own.

Nothing here imports Streamlit, so the same calls work from a notebook,
a test or a script.
"""

import re

from analysis.targets import TARGETS, get_targets, get_drugs
from analysis.structure import (load_complex, fetch_sequence, fetch_structure,
                                residue_at, one_letter)
from analysis.contacts import contact_map
from analysis.scoring import (rank_drugs, scan_drug, scan_matrix, verdicts,
                              program_risk, pocket_positions, LABELS, CELL)
from analysis.reachability import fetch_cds, reachability
from analysis.tolerance import lookup as am_lookup, position_summary, matrix
from analysis.explain import describe, describe_cell, summarise, summarise_matrix

HEATMAP_PAD = 6          # residues either side of the mutation in the default window


class ServiceError(Exception):
    """The message is safe to show directly to the user."""


# ---------- catalogue ----------

def targets():
    return get_targets()


def drugs(target):
    _check_target(target)
    return {name: {"pdb": d["pdb"], "covalent_residue": d["covalent_residue"]}
            for name, d in get_drugs(target).items()}


def _check_target(target):
    if target not in TARGETS:
        raise ServiceError(f"'{target}' is not one of the available targets "
                           f"({', '.join(TARGETS)}).")


# ---------- input ----------

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}

_THREE = re.compile(r"^(?:p\.)?([A-Za-z]{3})(\d+)([A-Za-z]{3})$")
_ONE = re.compile(r"^(?:p\.)?([A-Za-z])(\d+)([A-Za-z])$")
_NOT_SUB = re.compile(r"(del|ins|dup|fs|ext|\*|Ter|=)", re.I)


def parse_mutation(text):
    """'T790M', 'p.T790M' or 'Thr790Met' -> (ref, pos, alt). Raises ServiceError."""
    change = (text or "").strip()
    m = _THREE.match(change) or _ONE.match(change)
    if not m:
        if _NOT_SUB.search(change):
            raise ServiceError(
                "Only single amino-acid substitutions are supported "
                "(deletions, insertions, frameshifts and stop codons are not).")
        raise ServiceError(
            f"Could not read '{change}'. Use a form like T790M, p.T790M or Thr790Met.")

    def one(code):
        c = code.upper() if len(code) == 1 else THREE_TO_ONE.get(code.capitalize())
        if c not in set(THREE_TO_ONE.values()):
            raise ServiceError(f"'{code}' is not a standard amino acid.")
        return c

    ref, pos, alt = one(m.group(1)), int(m.group(2)), one(m.group(3))
    if pos < 1:
        raise ServiceError("Position must be 1 or greater.")
    if ref == alt:
        raise ServiceError("The original and new amino acids are the same.")
    return ref, pos, alt


# ---------- structures, loaded once ----------

_complexes = {}


def _complex(target, drug):
    key = (target, drug)
    if key not in _complexes:
        d = get_drugs(target)[drug]
        seq = fetch_sequence(TARGETS[target]["uniprot"])
        try:
            cx = load_complex(d["pdb"], d["ligand"], seq)
        except Exception as e:
            raise ServiceError(
                f"The structure for {drug} ({d['pdb']}) could not be loaded: {e}")
        _complexes[key] = (cx, d["covalent_residue"])
    return _complexes[key]


_cds = {}


def _coding_sequence(target):
    """The checked coding sequence for a target, loaded once."""
    if target not in _cds:
        t = TARGETS[target]
        seq = fetch_sequence(t["uniprot"])
        try:
            _cds[target] = fetch_cds(t["transcript"], seq)
        except Exception as e:
            raise ServiceError(
                f"The coding sequence for {target} could not be used: {e}")
    return _cds[target]


# ---------- the two modes ----------

def rank(target, mutation, selected=None, cutoff=4.0):
    """Rank drug candidates against one mutation.

    target     e.g. "EGFR"
    mutation   e.g. "T790M"
    selected   list of drug names, or None for all of them

    Returns a dict with the mutation, the ranked drugs with their evidence and
    explanation, the position's AlphaMissense context, and the heatmap window.
    """
    _check_target(target)
    ref, pos, alt = parse_mutation(mutation)
    t = TARGETS[target]
    seq = fetch_sequence(t["uniprot"])

    # the reference residue must really be there, or everything after is nonsense
    if pos > len(seq):
        raise ServiceError(f"Position {pos} is beyond the end of {target} "
                           f"({len(seq)} residues).")
    if seq[pos - 1] != ref:
        raise ServiceError(f"Position {pos} of {target} is {seq[pos - 1]}, not {ref}. "
                           "Check the residue number.")

    # None means "all of them"; an empty list means the user ticked nothing,
    # which is an error rather than a reason to silently score everything.
    names = list(get_drugs(target)) if selected is None else list(selected)
    unknown = [n for n in names if n not in get_drugs(target)]
    if unknown:
        raise ServiceError(f"Unknown drug(s): {', '.join(unknown)}.")
    if not names:
        raise ServiceError("Pick at least one drug candidate.")

    complexes, warnings = {}, []
    for n in names:
        cx, cov = _complex(target, n)
        # the crystal must agree with UniProt at this position
        res = residue_at(cx, pos)
        if res is None:
            warnings.append(f"{n}: residue {pos} is not present in {cx['pdb']}, "
                            "so it could not be scored.")
        elif one_letter(res) != ref:
            warnings.append(f"{n}: {cx['pdb']} has {one_letter(res)} at position {pos}, "
                            f"not {ref}; this crystal may carry its own mutation.")
        complexes[n] = (cx, cov)

    ranked = rank_drugs(complexes, pos, alt, cutoff)
    for r in ranked:
        r["label_text"] = LABELS.get(r["label"], r["label"])
        r["explanation"] = describe(r)
        r["pdb"] = complexes[r["drug"]][0]["pdb"]

    result = {
        "target": target,
        "uniprot": t["uniprot"],
        "mutation": {"from": ref, "position": pos, "to": alt, "text": f"{ref}{pos}{alt}"},
        "ranked": ranked,
        "tolerance": {
            "variant": am_lookup(t["uniprot"], ref, pos, alt),
            "position": position_summary(t["uniprot"], pos),
            "note": "AlphaMissense predicts damage to the protein's own function, "
                    "not drug binding. Shown as context; it does not affect the ranking.",
        },
        "heatmap_window": {"start": max(1, pos - HEATMAP_PAD),
                           "end": min(len(seq), pos + HEATMAP_PAD)},
        "warnings": warnings,
    }
    result["summary"] = summarise(result)
    return result


def scan(target, drug, cutoff=4.0, limit=50):
    """Every pocket substitution for one drug, ranked by resistance risk."""
    _check_target(target)
    if drug not in get_drugs(target):
        raise ServiceError(f"'{drug}' is not a candidate for {target}.")

    cx, cov = _complex(target, drug)
    uniprot = TARGETS[target]["uniprot"]

    results = scan_drug(cx, cov, cutoff)
    for r in results:
        r["label_text"] = LABELS.get(r["label"], r["label"])
        r["text"] = f"{r['ref']}{r['pos']}{r['alt']}"
        r["tolerance"] = am_lookup(uniprot, r["ref"], r["pos"], r["alt"])

    return {
        "target": target,
        "drug": drug,
        "pdb": cx["pdb"],
        "pocket_residues": sorted(contact_map(cx, cutoff)),
        "ranked": results[:limit],
        "total": len(results),
        "note": "Ranked by predicted loss of drug grip. Substitutions that would "
                "destroy the protein are not filtered out yet, so some high "
                "scorers are not plausible resistance routes.",
    }


_matrices = {}


def _matrix_for(target, names, cutoff):
    """The full scan for these drugs, computed once and reused.

    Both the matrix view and the risk heatmap need every cell, and scoring
    400 substitutions against three structures is not something to repeat
    per widget interaction.
    """
    key = (target, tuple(names), cutoff)
    if key in _matrices:
        return _matrices[key]

    t = TARGETS[target]
    seq = fetch_sequence(t["uniprot"])
    cds = _coding_sequence(target)
    complexes = {n: _complex(target, n) for n in names}

    def reach_for(pos, ref, alt):
        # the gene must agree with the structure before we read a codon here
        if pos > len(seq) or seq[pos - 1] != ref:
            return None
        return reachability(cds, pos, ref, alt)

    out = scan_matrix(complexes, reach_for, cutoff)
    _matrices[key] = out
    return out


def _drug_names(target, selected):
    names = list(get_drugs(target)) if selected is None else list(selected)
    unknown = [n for n in names if n not in get_drugs(target)]
    if unknown:
        raise ServiceError(f"Unknown drug(s): {', '.join(unknown)}.")
    if not names:
        raise ServiceError("Pick at least one drug candidate.")
    return names


def risk_grid(target, drug, selected=None, cutoff=4.0, aa_order=None):
    """Pocket-wide risk for ONE drug, as a grid for the heatmap.

    Coloured by combined risk, not by protein tolerance: dark always means
    danger, with nothing for the reader to invert. Rows are the new amino
    acid, columns are pocket positions.
    """
    import pandas as pd

    _check_target(target)
    names = _drug_names(target, selected)
    if drug not in names:
        raise ServiceError(f"'{drug}' is not one of the scanned candidates.")

    out = _matrix_for(target, names, cutoff)
    rows = list(aa_order or "GAVLISTCMDNEQRKHFYWP")
    positions = out["positions"]

    grid = {p: {a: None for a in rows} for p in positions}
    ref_seq, reach = {}, {}
    for m in out["mutations"]:
        ref_seq[m["position"]] = m["from"]
        reach[(m["position"], m["to"])] = m["reachability"]["codon_changes"]
        cell = m["by_drug"].get(drug, {})
        if m["to"] in grid[m["position"]]:
            grid[m["position"]][m["to"]] = cell.get("risk")

    matrix_df = pd.DataFrame(grid, index=rows, columns=positions)
    return {"matrix": matrix_df,
            "ref_seq": pd.Series(ref_seq).sort_index(),
            "reach": reach,
            "drug": drug,
            "contacts": sorted(contact_map(_complex(target, drug)[0], cutoff))}


def scan_all(target, selected=None, cutoff=4.0, limit=None):
    """THE primary call: scan the pocket against every candidate at once.

    Returns the mutation x drug matrix, the candidate verdicts derived from
    its columns, any mutation that breaks every candidate, and the funnel
    numbers that explain how a whole protein narrowed to a shortlist.

    Every flagged mutation is returned; limit caps that for a caller that
    wants fewer. The funnel counts are computed over all of them either way,
    so the arithmetic stays honest.
    """
    _check_target(target)
    t = TARGETS[target]
    seq = fetch_sequence(t["uniprot"])
    names = _drug_names(target, selected)

    matrix_out = _matrix_for(target, names, cutoff)
    mutations = matrix_out["mutations"]

    flagged = [m for m in mutations
               if any(c.get("label") in ("broken", "weakened")
                      for c in m["by_drug"].values())]

    # Every flagged mutation is returned, not just the top of the ranking.
    # The known cases are the reason: T790M and C797S land around rank 40,
    # so a short list would leave the two substitutions the whole demo turns
    # on invisible. The matrix scrolls, so there is room for all of them.
    shown = flagged if limit is None else flagged[:limit]

    # Each cell is rendered as a copy: the underlying matrix is cached and
    # shared between calls, so attaching per-request text to it directly
    # would accumulate across every scan. The heavy `evidence` dict is
    # dropped once its sentence has been written, which keeps the result
    # small enough to show in full in the evidence panel.
    trimmed = []
    for m in shown:
        cells = {}
        for drug in names:
            cell = m["by_drug"].get(drug)
            if cell is None:
                continue
            cells[drug] = {k: v for k, v in cell.items() if k != "evidence"}
            cells[drug]["reason"] = describe_cell(m, drug)
            cells[drug]["glyph"] = CELL.get(cell["label"], {}).get("glyph", "?")
        trimmed.append({**m, "by_drug": cells})
    shown = trimmed

    result = {
        "target": target,
        "uniprot": t["uniprot"],
        "drugs": names,
        "pdb": {n: _complex(target, n)[0]["pdb"] for n in names},
        "positions": matrix_out["positions"],
        "mutations": shown,
        "verdicts": verdicts(mutations, names),
        "program_risk": program_risk(mutations, names),
        "funnel": {
            # every single substitution in the protein, pocket or not
            "possible": len(seq) * 19,
            # the ones that could touch a drug at all
            "in_pocket": len(mutations),
            "pocket_residues": len(matrix_out["positions"]),
            # the ones worth anyone's time
            "flagged": len(flagged),
            "shown": len(shown),
        },
        "note": "Ranked by predicted loss of drug grip, filtered by how many "
                "DNA base changes the substitution needs. Prioritisation for "
                "validation, not a measurement.",
        # Stated in the UI rather than quietly fixed. Nothing here checks
        # whether the mutant protein still works, so a substitution at a
        # catalytically essential residue (D855, the DFG aspartate) can rank
        # high while being a dead kinase rather than a resistant one.
        "limitation": "Nothing here checks whether the mutant protein still "
                      "functions, so some high-ranking substitutions would "
                      "disable the kinase rather than create a resistant one. "
                      "Read the order as a shortlist, not a verdict.",
        # the two axes, for the scatter: every scored mutation as one point
        "scatter": [{"name": m["name"],
                     "disruption": max((c.get("disruption") or 0)
                                       for c in m["by_drug"].values()),
                     "reach": m["reachability"]["factor"],
                     "codon_changes": m["reachability"]["codon_changes"],
                     "risk": m["worst_risk"],
                     "flagged": any(c.get("label") in ("broken", "weakened")
                                    for c in m["by_drug"].values())}
                    for m in mutations],
    }
    result["summary"] = summarise_matrix(result)
    return result


def structure_view(target, drug, pos=None, cutoff=4.0):
    """Everything the 3D viewer needs for one drug's structure.

    Residue numbers here are FILE numbers, because that is what a structure
    viewer selects on. The mutation also carries its exact CA coordinate, so
    the marker lands in the right place even if a viewer's parser numbers
    residues differently from Biopython.
    """
    _check_target(target)
    if drug not in get_drugs(target):
        raise ServiceError(f"'{drug}' is not a candidate for {target}.")

    cx, _ = _complex(target, drug)
    d = get_drugs(target)[drug]
    with open(fetch_structure(d["pdb"]), encoding="utf-8") as f:
        data = f.read()

    out = {"pdb": d["pdb"], "format": "cif", "data": data,
           "chain": cx["chain"].id, "ligand": d["ligand"],
           "offset": cx["offset"],
           "contacts": sorted(p - cx["offset"] for p in contact_map(cx, cutoff)),
           "covalent_resi": (d["covalent_residue"] - cx["offset"]
                             if d["covalent_residue"] else None),
           "mutation": None}

    if pos is not None:
        res = residue_at(cx, pos)
        if res is not None:
            atom = res["CA"] if "CA" in res else next(iter(res))
            out["mutation"] = {
                "uniprot_pos": pos,
                "file_resi": res.id[1],
                "ref": one_letter(res),
                "coord": [round(float(c), 3) for c in atom.coord],
            }
    return out


def heatmap(target, start=None, end=None, aa_order="GAVLISTCMDNEQRKHFYWP"):
    """The AlphaMissense grid for a residue window, plus the pocket residues."""
    _check_target(target)
    uniprot = TARGETS[target]["uniprot"]
    m, ref_seq = matrix(uniprot, aa_order)

    if start is not None and end is not None:
        cols = [c for c in m.columns if start <= c <= end]
        m = m[cols]
        ref_seq = ref_seq.loc[ref_seq.index.isin(cols)]

    contacts = {}
    for name in get_drugs(target):
        cx, _ = _complex(target, name)
        contacts[name] = sorted(contact_map(cx))

    return {"matrix": m, "ref_seq": ref_seq, "contacts": contacts}

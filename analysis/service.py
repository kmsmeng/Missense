"""The functions the app calls. One request in, one plain dict out.

This is the only layer that knows how the pieces fit together: it validates
the mutation, loads the structures, scores each drug, attaches the evidence
and the explanation, and returns something the UI can render without doing
any analysis of its own.

Nothing here imports Streamlit, so the same calls work from a notebook,
a test or a script.
"""

from analysis.targets import TARGETS, get_targets, get_drugs
from analysis.structure import (load_complex, fetch_sequence, fetch_structure,
                                residue_at, one_letter)
from analysis.contacts import contact_map
from analysis.scoring import scan_matrix, CELL
from analysis.reachability import fetch_cds, reachability
from analysis import viability
from analysis.tolerance import lookup as am_lookup, position_summary
from analysis.explain import describe_cell, summarise_ranking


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
            _cds[target] = fetch_cds(t["transcript"], seq,
                                     source=t.get("cds_source", "ensembl"),
                                     offset=t.get("cds_offset", 0))
        except Exception as e:
            raise ServiceError(
                f"The coding sequence for {target} could not be used: {e}")
    return _cds[target]


_matrices = {}


def _matrix_for(target, names, cutoff):
    """The full scan for these drugs, computed once and reused.

    Both the ranked list and the risk heatmap need every cell, and scoring
    400 substitutions is not something to repeat per widget interaction.

    `names` is a list even though the app now scans one drug at a time: the
    engine stays multi-drug so cross-drug comparison can come back without
    rebuilding it, and so one cache entry serves both callers for a given drug.
    """
    key = (target, tuple(names), cutoff)
    if key in _matrices:
        return _matrices[key]

    t = TARGETS[target]
    seq = fetch_sequence(t["uniprot"])
    cds = _coding_sequence(target)
    complexes = {n: _complex(target, n) for n in names}

    # Which positions are catalytically essential, detected from this protein's
    # own sequence and structures rather than looked up in a per-target table.
    # Done once here, where the sequence and every loaded complex are already
    # in hand: the alpha-C glutamate needs the structures, and polling all of
    # them is what makes it robust to an alpha-C-out crystal.
    v = viability.resolve(target, seq, [cx for cx, _ in complexes.values()])
    essential = v["essential"]

    def reach_for(pos, ref, alt):
        # the gene must agree with the structure before we read a codon here
        if pos > len(seq) or seq[pos - 1] != ref:
            return None
        reach = reachability(cds, pos, ref, alt)
        if reach is None:
            return None

        # The second component of the same axis. Codon distance asks whether DNA
        # can produce the substitution; viability asks whether the cell that
        # carries it is still a working kinase. Both are properties of the
        # mutation alone, so both belong here and are computed once per protein.
        #
        # Multiplied into `factor`, which is what scoring.py reads, but the two
        # inputs are kept alongside it so the UI can say why a row sank and the
        # CSV can carry each number separately.
        v_factor, v_note = viability.factor(essential, pos)
        return {**reach,
                "codon_factor": reach["factor"],
                "viability_factor": v_factor,
                "viability_note": v_note,
                "factor": round(reach["factor"] * v_factor, 4)}

    out = scan_matrix(complexes, reach_for, cutoff)
    # How the catalytic list was arrived at, carried alongside the scan so the
    # ranking can state its provenance instead of presenting the filter as a
    # fact with no source.
    out["viability"] = v
    _matrices[key] = out
    return out


def _check_drug(target, drug):
    _check_target(target)
    if drug not in get_drugs(target):
        raise ServiceError(
            f"'{drug}' is not a candidate for {target} "
            f"({', '.join(get_drugs(target))}).")


def risk_grid(target, drug, cutoff=4.0, aa_order=None):
    """Pocket-wide risk for one drug, as a grid for the heatmap.

    Coloured by combined risk, not by protein tolerance: dark always means
    danger, with nothing for the reader to invert. Rows are the new amino
    acid, columns are pocket positions.
    """
    import pandas as pd

    _check_drug(target, drug)
    out = _matrix_for(target, [drug], cutoff)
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


def scores(target, drug, cutoff=4.0):
    """Every scored substitution for one drug, flagged or not.

    triage() returns only what crosses the flagged threshold, which is right
    for the screen but wrong for measurement: judging the ranking against
    experimental data needs the ones we scored LOW as well, otherwise the
    comparison only ever sees our own hits. Benchmarking reads this.

    Returns a flat list of dicts: position, from, to, name, risk,
    reachability, and the evidence fields, with no threshold applied.
    """
    _check_drug(target, drug)
    out = _matrix_for(target, [drug], cutoff)

    rows = []
    for m in out["mutations"]:
        cell = m["by_drug"].get(drug) or {}
        if cell.get("risk") is None:
            continue
        ev = cell.get("evidence") or {}
        contact = ev.get("contact") or {}
        rows.append({
            "name": m["name"],
            "position": m["position"],
            "from": m["from"],
            "to": m["to"],
            "risk": cell["risk"],
            "label": cell.get("label"),
            "disruption": cell.get("disruption"),
            "reachability": m["reachability"],
            "distance": contact.get("distance"),
            "contact_part": contact.get("part"),
            "contact_atoms": contact.get("atoms"),
        })
    rows.sort(key=lambda r: (-r["risk"], r["position"], r["to"]))
    return {"target": target, "drug": drug,
            "positions": out["positions"], "scored": rows}


def literature_name(target, ref, pos, alt):
    """The mutation as the literature for this target writes it, or None.

    Only RPOB needs this so far. Our internal ruler is UniProt numbering,
    everywhere, for every target - but the whole TB field numbers rpoB from
    the H37Rv annotation, six lower, so our S456L is their S450L. Printing
    only our number would make correct output look wrong to the one audience
    that can check it; silently switching rulers would break every other
    module. So both travel, and the UniProt one stays primary.
    """
    off = TARGETS[target].get("literature_offset")
    if not off:
        return None
    return f"{ref}{pos + off}{alt}"


def triage(target, drug, cutoff=4.0, limit=None):
    """THE primary call: which substitutions are likeliest to break this drug?

    One target, one drug, one ranked list, worst threat first. That is the
    question a lab actually asks, and it is why this replaced the earlier
    mutation x drug matrix: a matrix has to pick one row order for every
    candidate at once, and that order belongs to no single drug. Osimertinib's
    own worst threats are six substitutions at the cysteine it bonds to; a
    shared ordering buried them under mutations that happened to affect all
    three candidates a little.

    Returns the ranked list, the funnel numbers that explain how a whole
    protein narrowed to a shortlist, and the two axes per mutation for the
    scatter. Every flagged substitution is returned; `limit` caps that for a
    caller that wants fewer, while the funnel counts stay over all of them so
    the arithmetic cannot drift from the claim.
    """
    _check_drug(target, drug)
    t = TARGETS[target]
    seq = fetch_sequence(t["uniprot"])

    out = _matrix_for(target, [drug], cutoff)
    mutations = out["mutations"]

    # Only substitutions this crystal actually models can be ranked. One that
    # the structure is missing is reported as unknown, never as safe.
    scored = [m for m in mutations
              if m["by_drug"].get(drug, {}).get("risk") is not None]

    # Sorted explicitly on this drug's own risk. scan_matrix's own order would
    # give the same answer for a single drug, but by coincidence rather than
    # intent, and that is the exact bug this call exists to fix.
    scored.sort(key=lambda m: -m["by_drug"][drug]["risk"])

    flagged = [m for m in scored
               if m["by_drug"][drug]["label"] in ("broken", "weakened")]
    shown = flagged if limit is None else flagged[:limit]

    # What the viability filter took out. The discount is heavy enough that a
    # catalytic substitution can never reach the flagged band (the highest any
    # of them still scores is about 0.03, against a 0.15 threshold), so none of
    # them can appear as a row. That makes a per-row marker useless and a count
    # necessary: without it the filter would be invisible, and a reader looking
    # for D855V would find it missing with no explanation.
    discounted = [m for m in mutations
                  if m["reachability"]["viability_factor"] < 1.0]
    discounted_positions = sorted({m["position"] for m in discounted})

    # Each row is built as a copy. The underlying matrix is cached and shared
    # between calls, so attaching per-request text to it would accumulate
    # across every scan. The evidence dict is flattened to the few fields the
    # table and the CSV need, then dropped: keeping it whole would make the
    # result too big to show in full in the evidence panel.
    ranked = []
    for i, m in enumerate(shown, 1):
        cell = m["by_drug"][drug]
        ev = cell["evidence"]
        contact, sub = ev["contact"], ev["substitution"]
        reach = m["reachability"]
        ranked.append({
            "rank": i,
            "name": m["name"],
            "literature_name": literature_name(target, m["from"], m["position"],
                                               m["to"]),
            "position": m["position"],
            "from": m["from"],
            "to": m["to"],
            "risk": cell["risk"],
            "label": cell["label"],
            "label_text": CELL.get(cell["label"], {}).get("text", cell["label"]),
            "glyph": CELL.get(cell["label"], {}).get("glyph", "?"),
            "reason": describe_cell(m, drug),
            "reachability": reach,
            # the measured inputs, flattened for the table and the export
            "disruption": cell["disruption"],
            "distance": contact["distance"],
            "contact_part": contact["part"],
            "contact_atoms": contact["atoms"],
            "in_contact": contact["in_contact"],
            "buried_area": contact.get("buried_area"),
            "rsa_holo": contact.get("rsa_holo"),
            "exposure_factor": contact.get("exposure_factor"),
            "volume_change": sub.get("volume_change"),
            "covalent_hit": ev["anchor"]["direct_hit"],
        })

    result = {
        "target": target,
        "uniprot": t["uniprot"],
        "drug": drug,
        "pdb": _complex(target, drug)[0]["pdb"],
        "positions": out["positions"],
        "ranked": ranked,
        "funnel": {
            # every single substitution in the protein, pocket or not
            "possible": len(seq) * 19,
            # the ones that could touch this drug at all
            "in_pocket": len(scored),
            "pocket_residues": len(out["positions"]),
            # the ones worth anyone's time
            "flagged": len(flagged),
            "shown": len(shown),
            # removed for being dead-kinase routes rather than resistance ones
            "discounted": len(discounted),
        },
        "discounted": {
            "count": len(discounted),
            "positions": discounted_positions,
            "notes": {p: viability.factor(out["viability"]["essential"], p)[1]
                      for p in discounted_positions},
            # How the catalytic list was arrived at: detected from this
            # protein's sequence, curated, or both agreeing. Shown rather than
            # assumed, because "we filtered these out" is a claim and a reader
            # is entitled to know where it came from.
            "source": out["viability"]["source"],
        },
        "note": "Ranked by predicted loss of drug grip, discounted by how many "
                "DNA base changes the substitution needs and whether the mutant "
                "kinase would still function. Prioritisation for validation, "
                "not a measurement.",
        # THE scope statement, and the most important sentence the app shows.
        #
        # Everything here is scored from residues that touch the drug, so a
        # substitution that confers resistance WITHOUT touching the drug cannot
        # appear in the ranking at any position. That is not a tuning problem;
        # it is what a contact-disruption model is. Measured on ABL1/imatinib,
        # 76 of 89 published resistance mutations fall outside the contact set
        # (docs/experiments/EXP-006).
        #
        # It is stated because the dangerous reading of this tool is the
        # absent row: "not on the list" naturally reads as "probably safe",
        # and here it often means "invisible to this method". A lab acting on
        # that would stop looking in the one place the answer is.
        "scope": "Only residues that touch the drug are scored, so a mutation "
                 "that causes resistance without contacting it - by shifting "
                 "the protein's shape, or through expression - cannot appear "
                 "here at all. Absence from this list is not evidence of "
                 "safety.",
        # Stated in the UI rather than left for the reader to discover. The
        # catalytic filter removed the dead-kinase substitutions from the head
        # of the list; it did not make the physicochemical term good.
        #
        # The catalytic count is read from the scan, not hardcoded: it is four
        # for a textbook kinase, three where the beta-3 lysine motif does not
        # match, and zero for a target that is not a protein kinase.
        "limitation": (
            f"{len(out['viability']['essential'])} catalytic residues are "
            "discounted, but nothing here checks whether the mutant protein "
            "still folds, and the property term scores a swap by how big the "
            "change is, not by which direction it goes. Read the order as a "
            "shortlist, not a verdict."),
        # the two axes, for the scatter: every scored mutation as one point
        "scatter": [{"name": m["name"],
                     "disruption": m["by_drug"][drug]["disruption"] or 0,
                     "reach": m["reachability"]["factor"],
                     "codon_changes": m["reachability"]["codon_changes"],
                     "risk": m["by_drug"][drug]["risk"],
                     "flagged": m["by_drug"][drug]["label"] in ("broken", "weakened")}
                    for m in scored],
    }
    result["summary"] = summarise_ranking(result)
    return result


# ---------- what a lab takes to the bench ----------

EXPORT_COLUMNS = [
    # literature_mutation is blank for every target whose numbering already
    # matches UniProt; it only fills in where the field uses another ruler.
    "rank", "mutation", "literature_mutation", "position", "ref", "alt",
    "risk", "label",
    "codon", "codon_changes", "codon_factor", "viability_factor",
    "viability_note", "distance_A", "contact_part", "contact_atoms",
    # measured interface geometry (analysis/burial.py). buried_area_A2 is the
    # surface the drug covers; rsa_holo is how much of the residue still faces
    # solvent with the drug bound. contact_atoms is the superseded proxy for
    # the first of these and is carried only so old exports stay comparable.
    "buried_area_A2", "rsa_holo", "exposure_factor",
    "disruption", "volume_change_A3", "covalent_hit", "reason",
]


def export_rows(result):
    """The ranked list as flat rows, ready to be written as CSV.

    Every number that produced the ranking, one row per substitution, so a
    result can be checked, sorted and argued with outside this app. Plain
    columns with no comment preamble, so pandas.read_csv just works.
    """
    rows = []
    for r in result["ranked"]:
        reach = r["reachability"]
        rows.append({
            "rank": r["rank"],
            "mutation": r["name"],
            "literature_mutation": r.get("literature_name") or "",
            "position": r["position"],
            "ref": r["from"],
            "alt": r["to"],
            "risk": r["risk"],
            "label": r["label_text"],
            "codon": reach["codon"],
            "codon_changes": reach["codon_changes"],
            "codon_factor": reach["codon_factor"],
            "viability_factor": reach["viability_factor"],
            "viability_note": reach["viability_note"] or "",
            "distance_A": r["distance"],
            "contact_part": r["contact_part"] or "",
            "contact_atoms": r["contact_atoms"],
            "buried_area_A2": r["buried_area"],
            "rsa_holo": r["rsa_holo"],
            "exposure_factor": r["exposure_factor"],
            "disruption": r["disruption"],
            "volume_change_A3": r["volume_change"],
            "covalent_hit": r["covalent_hit"],
            "reason": r["reason"],
        })
    return rows


def export_filename(result):
    """A filename that carries its own provenance: target, drug, structure, date."""
    from datetime import date
    return (f"APOLLO_{result['target']}_{result['drug']}_"
            f"{result['pdb']}_{date.today().isoformat()}.csv")


# ---------- AlphaMissense, as context and never as a score ----------

def position_context(target, pos):
    """What AlphaMissense says about one position, for the context panel.

    Shown, never scored. We tested AlphaMissense as a tolerance prior on EGFR
    and it failed: it predicts damage to the protein's own function, which is
    a different question from whether a substitution will appear in a patient.
    All eight known EGFR resistance mutations score as likely pathogenic.
    analysis/tolerance.py carries the evidence and the decision.

    It is still worth showing, because "every substitution here scores as
    damaging" is true of most drug-pocket residues and a reader should be able
    to see that for themselves rather than take our word for it.
    """
    _check_target(target)
    uniprot = TARGETS[target]["uniprot"]
    summary = position_summary(uniprot, pos)
    if summary is None:
        return None
    return {
        "position": pos,
        **summary,
        "caveat": "AlphaMissense predicts damage to the protein's own function, "
                  "not drug binding, and does not affect the ranking.",
    }


def variant_context(target, ref, pos, alt):
    """AlphaMissense for one substitution. Context only; see position_context."""
    _check_target(target)
    return am_lookup(TARGETS[target]["uniprot"], ref, pos, alt)


def structure_view(target, drug, pos=None, cutoff=4.0):
    """Everything the 3D viewer needs for one drug's structure.

    Residue numbers here are FILE numbers, because that is what a structure
    viewer selects on. The mutation also carries its exact CA coordinate, so
    the marker lands in the right place even if a viewer's parser numbers
    residues differently from Biopython.
    """
    _check_drug(target, drug)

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

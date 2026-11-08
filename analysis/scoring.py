"""Turn structure + substitution into a risk score and a label.

Two axes, multiplied:

    risk = disruption(mutation, drug) x reachability(mutation)

    disruption   = contact_weight x property_change x anchor_factor
                   (drug-specific, recomputed for every drug)
    reachability = how many DNA base changes the substitution needs
                   (drug-independent, computed once per protein)

Either axis near zero sends the risk to zero, which is the point: a
substitution that would destroy the drug but needs three base changes at once
is not a resistance route anyone will meet.

There is deliberately no AlphaMissense term in either axis. We tested it as a
tolerance prior on EGFR and it failed: see analysis/tolerance.py for the
evidence. It is shown in the UI as context only.

Every constant below is hand-set from structural reasoning, not fitted. They
are gathered at the top so they are easy to find, change and argue about.
The output is a label and an order, never a decimal presented as a measurement.
"""

from analysis.contacts import contact_map, distance_to_drug
from analysis.structure import residue_at, one_letter
from analysis.features import substitution_features

# --- contact weight: how much does this residue matter to this drug? ---

# At or below NEAR angstroms the residue is touching the drug: full weight.
# By FAR angstroms it is out of reach and cannot affect binding directly.
NEAR, FAR = 3.5, 8.0

# A missense mutation swaps the side chain and leaves the backbone in place,
# so a residue that only touches the drug through its backbone matters less.
BACKBONE_FACTOR = 0.3

# More atoms in contact means more surface to lose. Floor of 0.6 so a residue
# that is close but barely touching still counts for something.
ATOM_FLOOR, ATOM_STEP = 0.6, 0.1

# --- anchor: a covalent bond does not care much about one lost contact ---

# A covalent bond is far stronger than the van der Waals contacts around it.
# A drug held by one is less dependent on any single other contact, so a
# mutation elsewhere in the pocket costs it less.
ANCHOR_FACTOR = 0.5

# Losing the residue the drug bonds to always hurts, so a direct hit starts
# high. It is not a flat 1.0: how bad it is still depends on the replacement,
# otherwise all 19 substitutions at that residue tie and scan mode degenerates.
COVALENT_BASE = 0.6

# --- labels ---
# Two thresholds on the score. Deliberately coarse: we claim an ordering and
# a bucket, not a number.
HOLDS_UP_BELOW = 0.15
WEAKENED_ABOVE = 0.30

LABELS = {"holds_up": "Holds up",
          "uncertain": "Uncertain",
          "weakened": "Likely weakened"}

# --- one cell of the mutation x drug matrix ---
# Same two thresholds, applied to the combined risk rather than to disruption
# alone, so a mutation that needs several base changes falls to "holds" even
# when it would wreck the drug. Glyphs so the matrix never relies on colour.
BROKEN_ABOVE = WEAKENED_ABOVE
HOLDS_BELOW = HOLDS_UP_BELOW

CELL = {"broken":   {"glyph": "✕", "text": "binding broken"},
        "weakened": {"glyph": "∼", "text": "weakened"},
        "holds":    {"glyph": "·", "text": "holds"}}


def contact_weight(dist, atoms=0, part=None):
    """How exposed a drug is to a change at a residue this far away.

    dist   closest heavy-atom distance from the residue to the drug
    atoms  how many of the residue's heavy atoms are within the contact cutoff
    part   'side chain', 'backbone' or 'both' (None if not a contact)
    """
    if dist <= NEAR:
        w = 1.0
    elif dist >= FAR:
        return 0.0
    else:
        w = (FAR - dist) / (FAR - NEAR)

    if part == "backbone":
        w *= BACKBONE_FACTOR
    w *= min(1.0, ATOM_FLOOR + ATOM_STEP * atoms)
    return w


def label_for(score):
    if score < HOLDS_UP_BELOW:
        return "holds_up"
    if score > WEAKENED_ABOVE:
        return "weakened"
    return "uncertain"


def vulnerability(cx, pos, alt, covalent_residue=None, cutoff=4.0):
    """How much this drug's grip is likely to weaken, given one mutation.

    cx                a loaded complex from structure.load_complex
    pos, alt          the mutation, in UniProt numbering
    covalent_residue  the residue this drug bonds to, if any

    Returns the score plus every input that produced it, so the UI and the
    explanation step can show the reasoning instead of a bare number.
    """
    res = residue_at(cx, pos)
    if res is None:
        return {"score": None, "label": "unknown",
                "reason": "this residue is not present in the structure"}

    ref = one_letter(res)
    feats = substitution_features(ref, alt)

    cm = contact_map(cx, cutoff)
    info = cm.get(pos)
    dist = info["min_dist"] if info else distance_to_drug(cx, res)
    atoms = info["atoms"] if info else 0
    part = info["part"] if info else None

    cw = contact_weight(dist, atoms, part)
    anchored = covalent_residue is not None

    # the mutation removes the residue the drug is bonded to: a direct route
    covalent_hit = anchored and pos == covalent_residue
    if covalent_hit:
        anchor = 1.0
        score = COVALENT_BASE + (1 - COVALENT_BASE) * feats["disruption"]
    else:
        anchor = ANCHOR_FACTOR if anchored else 1.0
        score = cw * feats["disruption"] * anchor

    return {"score": round(score, 3),
            "label": label_for(score),
            "ref": ref, "pos": pos, "alt": alt,
            "contact": {"distance": dist, "atoms": atoms, "part": part,
                        "in_contact": info is not None, "weight": round(cw, 3)},
            "substitution": {"disruption": feats["disruption"], "notes": feats["notes"]},
            "anchor": {"covalent_residue": covalent_residue,
                       "factor": anchor, "direct_hit": covalent_hit},
            "notes": feats["notes"]}


def rank_drugs(complexes, pos, alt, cutoff=4.0):
    """Rank drugs against one mutation, least vulnerable first.

    complexes: {drug_name: (cx, covalent_residue)}
    Returns a list ordered best-to-worst, each entry carrying its evidence.
    """
    out = []
    for drug, (cx, covalent) in complexes.items():
        v = vulnerability(cx, pos, alt, covalent, cutoff)
        out.append({"drug": drug, **v})

    # unknowns sort last; otherwise lowest vulnerability first
    out.sort(key=lambda r: (r["score"] is None, r["score"] or 0))
    for i, r in enumerate(out, 1):
        r["order"] = i
    return out


def scan_drug(cx, covalent_residue=None, cutoff=4.0, alphabet="ACDEFGHIKLMNPQRSTVWY"):
    """Every substitution at every pocket residue, ranked by vulnerability.

    This is scan mode: for one drug, which mutations are the likeliest
    resistance routes? Returns the highest-scoring first.
    """
    results = []
    for pos in contact_map(cx, cutoff):
        res = residue_at(cx, pos)
        ref = one_letter(res)
        for alt in alphabet:
            if alt == ref:
                continue
            v = vulnerability(cx, pos, alt, covalent_residue, cutoff)
            if v["score"] is not None:
                results.append(v)
    results.sort(key=lambda r: -r["score"])
    return results


# ---------------------------------------------------------------------------
# The mutation x drug matrix
# ---------------------------------------------------------------------------
# The primary output. A per-drug ranking answers "which mutations threaten
# this compound"; the matrix also answers "which mutation threatens the most
# compounds", which is where the decision actually lives. Both fall out of one
# object keyed by mutation, so the scan is run once, not once per view.

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def cell_label(risk):
    if risk > BROKEN_ABOVE:
        return "broken"
    if risk < HOLDS_BELOW:
        return "holds"
    return "weakened"


def pocket_positions(complexes, cutoff=4.0):
    """Every residue touched by ANY of these drugs, as sorted UniProt numbers.

    The union, not the intersection: a residue lining only one drug's pocket
    is still a resistance route for that drug, and the matrix needs a row for
    it. It is also what makes the per-drug columns comparable.
    """
    found = set()
    for cx, _ in complexes.values():
        found |= set(contact_map(cx, cutoff))
    return sorted(found)


def scan_matrix(complexes, reach_for, cutoff=4.0, alphabet=ALPHABET):
    """Score every pocket substitution against every drug.

    complexes   {drug_name: (cx, covalent_residue)}
    reach_for   callable (pos, ref, alt) -> reachability dict, or None.
                Passed in rather than imported so this stays testable without
                a network call, and so the reachability pass happens once.

    Returns the list of mutations, each carrying its reachability and one
    cell per drug, sorted with the most dangerous first: by how many drugs it
    breaks, then by its worst risk.
    """
    positions = pocket_positions(complexes, cutoff)
    drugs = list(complexes)
    mutations = []

    for pos in positions:
        # the reference residue, from whichever structure models this position
        ref = None
        for cx, _ in complexes.values():
            res = residue_at(cx, pos)
            if res is not None:
                ref = one_letter(res)
                break
        if ref is None:
            continue

        for alt in alphabet:
            if alt == ref:
                continue

            reach = reach_for(pos, ref, alt)
            if reach is None:
                continue

            by_drug, worst, breaks = {}, 0.0, 0
            for drug, (cx, covalent) in complexes.items():
                v = vulnerability(cx, pos, alt, covalent, cutoff)
                if v["score"] is None:
                    # this crystal does not model the residue; say so rather
                    # than scoring it as safe
                    by_drug[drug] = {"disruption": None, "risk": None,
                                     "label": "unknown", "reason": v["reason"]}
                    continue
                risk = round(v["score"] * reach["factor"], 4)
                label = cell_label(risk)
                breaks += label == "broken"
                worst = max(worst, risk)
                by_drug[drug] = {"disruption": v["score"], "risk": risk,
                                 "label": label, "evidence": v}

            mutations.append({
                "name": f"{ref}{pos}{alt}", "position": pos, "from": ref, "to": alt,
                "reachability": reach,
                "by_drug": by_drug,
                "breaks": breaks,
                "worst_risk": worst,
            })

    mutations.sort(key=lambda m: (-m["breaks"], -m["worst_risk"]))
    return {"drugs": drugs, "positions": positions, "mutations": mutations}


def verdicts(mutations, drugs):
    """Turn the matrix columns into a candidate ranking.

    A candidate is judged by how many of the scanned mutations break it, with
    the total risk it carries as the tie-break. Fewest breaks ranks first.
    """
    out = []
    for drug in drugs:
        cells = [m["by_drug"].get(drug, {}) for m in mutations]
        breaks = sum(c.get("label") == "broken" for c in cells)
        weakened = sum(c.get("label") == "weakened" for c in cells)
        total = sum(c.get("risk") or 0 for c in cells)
        out.append({"drug": drug, "breaks": breaks, "weakened": weakened,
                    "total_risk": round(total, 3)})

    out.sort(key=lambda r: (r["breaks"], r["total_risk"]))
    for i, r in enumerate(out, 1):
        r["rank"] = i
    return out


def program_risk(mutations, drugs):
    """Mutations that break EVERY candidate: a shared escape route.

    The most valuable thing the matrix can say. If one reachable substitution
    defeats the whole series, the answer is a different chemotype, not a
    better analogue, and no amount of ranking the candidates will show it.
    """
    if len(drugs) < 2:
        return []
    return [m["name"] for m in mutations
            if all(m["by_drug"].get(d, {}).get("label") == "broken" for d in drugs)]

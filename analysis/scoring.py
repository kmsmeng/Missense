"""Turn structure + substitution into a risk score and a label.

Two axes, multiplied:

    risk = disruption(mutation, drug) x reachability(mutation)

    disruption   = contact_weight x property_change x anchor x exposure
                   (drug-specific, recomputed for every drug)

    contact_weight itself is distance x backbone x buried surface area, and
    exposure asks whether the new side chain could point at solvent instead
    of at the drug. Both come from analysis/burial.py.
    reachability = codon_distance x viability
                   (drug-independent, computed once per protein:
                    can DNA produce it, and is the result still a live kinase?)

Either axis near zero sends the risk to zero, which is the point: a
substitution that would destroy the drug but needs three base changes at once
is not a resistance route anyone will meet, and neither is one that leaves a
kinase that cannot catalyse.

Both reachability components are assembled in service._matrix_for and arrive
here as one `factor`, so this module never needs to know about codons or
catalytic motifs. See analysis/reachability.py and analysis/viability.py.

There is deliberately no AlphaMissense term in either axis. We tested it as a
tolerance prior on EGFR and it failed: see analysis/tolerance.py for the
evidence. It is reported in the UI as per-position context, never multiplied
into a score.

Every constant below is hand-set from structural reasoning, not fitted. They
are gathered at the top so they are easy to find, change and argue about.
The output is a label and an order, never a decimal presented as a measurement.
"""

from analysis.contacts import contact_map, distance_to_drug
from analysis.structure import residue_at, one_letter
from analysis.property_change import substitution_features
from analysis.burial import interface

# --- contact weight: how much does this residue matter to this drug? ---

# At or below NEAR angstroms the residue is touching the drug: full weight.
# By FAR angstroms it is out of reach and cannot affect binding directly.
NEAR, FAR = 3.5, 8.0

# A missense mutation swaps the side chain and leaves the backbone in place,
# so a residue that only touches the drug through its backbone matters less.
BACKBONE_FACTOR = 0.3

# How much of the residue the drug actually covers, as buried surface area
# (analysis/burial.py). At or above AREA_FULL square angstroms the drug is
# leaning on this residue fully; the floor keeps a residue the drug barely
# brushes counting for something rather than nothing.
#
# AREA_FULL is set from the observed range rather than fitted: across the three
# EGFR complexes the per-residue buried area runs from about 3 to 81 square
# angstroms, and 40 is where a contact stops being incidental. Hand-set, like
# every other constant here, and meant to be argued with.
AREA_FULL, AREA_FLOOR = 40.0, 0.3

# SUPERSEDED, kept as the fallback when no structure-derived area is available
# (a caller testing contact_weight on its own, for instance).
#
# This counted heavy atoms inside the 4 A cutoff as a stand-in for contact area.
# It is a bad stand-in and buried area replaced it: in 1M17, M793 has six atoms
# inside the cutoff but buries only 13 square angstroms, while L844 has one atom
# inside it and buries 36. The atom count was measuring how the side chain
# happens to be oriented with respect to an arbitrary sphere.
ATOM_FLOOR, ATOM_STEP = 0.6, 0.1

# --- exposure: can the new side chain point into solvent instead? ---

# A substitution at a buried position has nowhere to put extra bulk and must
# clash or distort the pocket. The same substitution at the rim can aim the new
# side chain at open solvent and cost the drug very little. RSA_FREE is the
# residual solvent exposure at which a position counts as fully open, and
# EXPOSURE_WEIGHT is how much of the disruption that can excuse: at most 60
# percent, never all of it, because even a rim residue is still a contact.
RSA_FREE, EXPOSURE_WEIGHT = 0.30, 0.6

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


def contact_weight(dist, atoms=0, part=None, buried_area=None):
    """How exposed a drug is to a change at a residue this far away.

    dist         closest heavy-atom distance from the residue to the drug
    atoms        heavy atoms within the contact cutoff (the superseded proxy)
    part         'side chain', 'backbone' or 'both' (None if not a contact)
    buried_area  surface the drug covers, square angstroms, from burial.py

    When buried_area is given it decides how much of the residue is in contact,
    and the atom count is ignored. The atom count remains only as a fallback
    for a caller with no structure-derived area.
    """
    if dist <= NEAR:
        w = 1.0
    elif dist >= FAR:
        return 0.0
    else:
        w = (FAR - dist) / (FAR - NEAR)

    if part == "backbone":
        w *= BACKBONE_FACTOR

    if buried_area is None:
        w *= min(1.0, ATOM_FLOOR + ATOM_STEP * atoms)
    else:
        w *= AREA_FLOOR + (1 - AREA_FLOOR) * min(1.0, buried_area / AREA_FULL)
    return w


def exposure_factor(rsa_holo):
    """How much of a substitution's disruption the open solvent here excuses.

    rsa_holo  fraction of the residue still facing solvent with the drug bound

    1.0 at a fully buried position, falling to 1 - EXPOSURE_WEIGHT at a fully
    open one. None - no measurement - returns 1.0: a missing number must never
    discount a substitution, or absent data would quietly look like safety.
    """
    if rsa_holo is None:
        return 1.0
    return 1.0 - EXPOSURE_WEIGHT * min(1.0, rsa_holo / RSA_FREE)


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

    # How much of this residue the drug covers, and how much solvent is left
    # around it. Measured from the structure, cached per PDB entry.
    surf = interface(cx).get(pos) or {}
    buried_area = surf.get("buried_area")
    rsa_holo = surf.get("rsa_holo")

    cw = contact_weight(dist, atoms, part, buried_area)
    anchored = covalent_residue is not None

    # the mutation removes the residue the drug is bonded to: a direct route
    covalent_hit = anchored and pos == covalent_residue
    if covalent_hit:
        anchor = 1.0
        # No exposure term on this branch, deliberately. Exposure asks whether
        # the new side chain can avoid the drug by pointing at solvent, which
        # is a question about packing. Breaking a covalent bond is chemistry:
        # the bond is gone whether or not there is room beside it. Applying it
        # here would discount C797S in 6JXT by a third for a reason that does
        # not apply to it.
        exposure = 1.0
        score = COVALENT_BASE + (1 - COVALENT_BASE) * feats["disruption"]
    else:
        anchor = ANCHOR_FACTOR if anchored else 1.0
        exposure = exposure_factor(rsa_holo)
        score = cw * feats["disruption"] * anchor * exposure

    return {"score": round(score, 3),
            "label": label_for(score),
            "ref": ref, "pos": pos, "alt": alt,
            "contact": {"distance": dist, "atoms": atoms, "part": part,
                        "in_contact": info is not None, "weight": round(cw, 3),
                        # measured geometry, not a proxy: see analysis/burial.py
                        "buried_area": buried_area, "rsa_holo": rsa_holo,
                        "exposure_factor": round(exposure, 3)},
            # volume_change is carried because explain.describe_cell reads it to
            # say how much bulk a swap adds or removes. Without it that clause
            # silently never fired.
            "substitution": {"disruption": feats["disruption"],
                             "volume_change": feats["volume_change"],
                             "notes": feats["notes"]},
            "anchor": {"covalent_residue": covalent_residue,
                       "factor": anchor, "direct_hit": covalent_hit},
            "notes": feats["notes"]}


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

"""Turn structure + substitution into a vulnerability score and a label.

    vulnerability = contact_weight x disruption x anchor_factor

with a covalent override on top. There is deliberately no AlphaMissense term:
see analysis/tolerance.py for the evidence behind dropping it.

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

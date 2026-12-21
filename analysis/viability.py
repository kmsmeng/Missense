"""Would the mutant protein still be a working kinase?

Resistance needs two things, not one: the substitution has to weaken the drug
AND leave behind a protein that still does its job. A substitution that
abolishes catalysis produces a dead kinase, and a dead clone does not take over
a tumour. It is selected against, not for. So it is not a resistance route,
however badly it disturbs the drug.

This is the third component the project plan wanted on the reachability axis
(codon distance, observed frequency, functional tolerance) and the one that
never shipped. The first attempt used AlphaMissense and failed: the ATP pocket
is so conserved that nearly everything in it scores as damaging, including
every known resistance mutation. analysis/tolerance.py holds that evidence.

The reason it failed is worth keeping in mind here, because this module is the
second attempt at the same question. AlphaMissense predicts whether a
substitution damages the protein's normal function, and it cannot separate
"the protein is dead" from "the protein works differently in a way the tumour
likes". T790M scores 0.966 - firmly pathogenic - and T790M leaves a perfectly
functional kinase that simply no longer binds gefitinib. Asked the question we
care about, a general pathogenicity score answers a different one.

So instead of a predictor, a short list. "Catalytically essential" is not a
prediction: for a protein kinase these residues are known by name, the
consequence of losing them is characterised, and the kinase-dead constructs
made by mutating them are standard laboratory reagents.

HOW THE LIST IS OBTAINED
------------------------
It started as a hand-curated table, one target at a time. It is now DETECTED
from the target's own sequence and structures by analysis/motifs.py, because
the four residues sit in motifs shared by every protein kinase and can be read
off rather than looked up. The curated table below stays as the fixture the
detector is checked against, and as a fallback when detection abstains.

That change is what lets this tool meet a new target without a biologist
writing a table entry first. See analysis/motifs.py for how the detection
avoids the obvious failure modes, and scripts/check_motifs.py for the
fifteen-kinase test.

WHY THIS CAN WORK WHERE ALPHAMISSENSE COULD NOT
-----------------------------------------------
Selectivity. AlphaMissense calls 402 of 418 pocket substitutions damaging, so
used as a filter it discards the answers along with everything else. This list
names four positions and leaves the other seventeen pocket residues alone. Same
question, opposite precision.

WHAT IS DELIBERATELY NOT HERE
-----------------------------
The glycine-rich loop (G719, G721, G724 in EGFR). Substitutions there do
disturb catalysis, but G719S, G719A and G719C are well-known ACTIVATING EGFR
mutations found in patients, and they sensitise to these very drugs rather
than killing the protein. "Damaging to catalysis" and "not viable" are
different claims. A list assembled by sweeping up every conserved motif would
bury real clinical variants, so only the four classic catalytic residues are
listed here.

Being on this list DOWN-WEIGHTS a substitution; it never deletes it. The note
travels with the result so the UI can show why a row sank, and a reader can
disagree with the call instead of wondering where it went.
"""

# How much being catalytically essential counts against a substitution.
# Hand-set, like every other constant in this project, and meant to be argued
# with: 0.1 is enough to push these out of the flagged band without claiming
# they are impossible. Kinase-dead substitutions do turn up in tumour
# sequencing as passengers; they are simply not resistance routes.
VIABILITY_FACTOR = 0.1

# position -> (motif name, why losing it ends catalysis)
# UniProt numbering, as everywhere else in analysis/. Verified against the
# P00533 sequence: K745, E762, D837 and D855 are the residues named.
#
# This is no longer the source of truth - analysis/motifs.py detects these from
# the sequence - but it is kept, because a hand-checked answer for one target is
# what makes the detector testable. scripts/check_motifs.py asserts that
# detection reproduces every entry here exactly.
CURATED = {
    "EGFR": {
        745: ("beta-3 lysine",
              "positions the ATP phosphates for transfer; K745M and K745R are "
              "the standard kinase-dead EGFR constructs"),
        762: ("alpha-C glutamate",
              "forms the salt bridge to K745 that defines the active "
              "conformation; without it the kinase cannot switch on"),
        837: ("HRD aspartate",
              "the catalytic base, which positions the substrate for attack "
              "on ATP"),
        855: ("DFG aspartate",
              "chelates the magnesium ion that ATP needs to sit in the site"),
    },
}

CHIP = "catalytic"      # short label for the UI; the note is the explanation


def resolve(target, sequence, complexes=()):
    """Work out which positions are catalytically essential for this target.

    sequence    the canonical UniProt sequence
    complexes   loaded complexes for this target; used only for the alpha-C
                glutamate, which has no sequence motif

    Returns {"essential": {pos: (motif, why)}, "notes": [...], "source": str}.

    Detection comes first and the curated table is the fallback, not the other
    way round. That ordering is deliberate: if detection is only ever used
    where no curation exists, it is never exercised on the one target we can
    check it against, and a bug in it would first appear on a target where
    nobody could see it.

    Where both have an answer and they differ, the CURATED value wins and the
    disagreement is recorded in `notes`. A silent override would hide exactly
    the signal that says the detector needs fixing; scripts/check_motifs.py
    fails on any such note.
    """
    from analysis import motifs           # imported here to keep this module
                                          # importable without Bio.PDB

    curated = CURATED.get(target, {})
    det = motifs.detect(sequence, complexes)
    found, notes = dict(det["found"]), list(det["notes"])

    if curated:
        for pos, entry in curated.items():
            if pos not in found:
                notes.append(
                    "curated: D/K/E at %d is in the curated table but detection "
                    "did not find it; using the curated value" % pos)
                found[pos] = entry
            elif found[pos][0] != entry[0]:
                notes.append(
                    "DISAGREEMENT at %d: detected '%s', curated '%s'; using "
                    "the curated value" % (pos, found[pos][0], entry[0]))
                found[pos] = entry
        extra = sorted(set(found) - set(curated))
        if extra:
            notes.append(
                "detection found %s, which the curated table does not list; "
                "keeping them" % extra)

    source = "detected" if det["found"] else "curated"
    if det["found"] and curated:
        source = "detected, checked against curation"
    return {"essential": found, "notes": notes, "source": source}


def factor(essential, pos):
    """How much to discount a substitution at this position, and why.

    essential   the mapping from resolve()["essential"]
    pos         a UniProt position

    Returns (factor, note):
      factor  1.0 for an ordinary residue, VIABILITY_FACTOR for an essential one
      note    None, or a sentence naming the motif and the consequence

    Drug-independent and substitution-independent: it is a property of the
    position alone, which is why it belongs on the reachability axis and is
    computed once per protein rather than once per drug.

    Takes the resolved mapping rather than a target name, so that the detection
    step happens once, where the sequence and the structures are already in
    hand, instead of being re-run per substitution.
    """
    entry = (essential or {}).get(pos)
    if entry is None:
        return 1.0, None
    motif, why = entry
    return VIABILITY_FACTOR, f"{motif}: {why}"


def curated_positions(target):
    """The hand-checked positions for this target, as a sorted list.

    The fixture, not the filter: what the tool actually uses comes from
    resolve(). Kept so the check scripts can compare the two.
    """
    return sorted(CURATED.get(target, {}))

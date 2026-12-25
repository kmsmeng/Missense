# APOLLO — research documentation

APOLLO ranks point mutations in a drug target by how likely each is to break a
given inhibitor. This folder is the research record: what the method is, what
has been changed, what each change did to the output, and what was tried and
abandoned.

The rule this folder exists to enforce: **no scoring change is made without a
before-and-after snapshot and a written entry, including changes that turn out
to be wrong or that get reverted.** A negative result that is written down is
worth more than one that is quietly dropped, and we have already had two
diagnoses that were confidently wrong until measured.

## Contents

| Path | What it is |
|---|---|
| `METHODS.md` | The scoring method as it currently stands, with every constant and its justification. The source for a paper's methods section. |
| `CHANGELOG.md` | Dated list of every change that affects a score, each pointing at its experiment entry and snapshots. |
| `experiments/` | One file per change or investigation, successful or not. `TEMPLATE.md` is the form. |
| `snapshots/` | Frozen rankings. One folder per snapshot, holding the complete ranking for every target/drug pair plus the benchmark report and the constants in force. |
| `../ORIENTATION.md` | Plain-language walkthrough of the codebase, written while learning it. Start here if you are new. |
| `../RESEARCH.md` | Literature review of what the 2024–2026 field recommends. Commissioned, not peer reviewed; treat claims in it as leads, and verify before acting. Two of its citations have been checked and held up. |

## How to record a change

```bash
# 1. freeze what the tool does now
.mutenv/Scripts/python.exe scripts/snapshot.py before-<change-name>

# 2. make the change

# 3. freeze it again
.mutenv/Scripts/python.exe scripts/snapshot.py after-<change-name>

# 4. see what moved
.mutenv/Scripts/python.exe scripts/snapshot.py --diff \
    2026-12-20-before-<change-name> 2026-12-20-after-<change-name>

# 5. check it against experimental data
.mutenv/Scripts/python.exe scripts/check_benchmark.py

# 6. write docs/experiments/EXP-NNN-<change-name>.md and add a CHANGELOG line
```

Snapshots live here rather than under `data/` because `data/` is gitignored; a
snapshot is only useful if it is committed next to the change it documents.

## Reproducing the validation data

```bash
.mutenv/Scripts/python.exe scripts/make_dms_reference.py
```

Downloads 60 KB from GEO once and writes
`data/validation/egfr_dms_resistance.csv`. The CSV itself is gitignored and
regenerated rather than committed; the script is the provenance. It refuses to
run if the residue-numbering alignment is not exactly the single expected
L858R mismatch.

## Status, honestly

- The pocket-selection step has measurable predictive value: variants at
  pocket positions are resistant 75% of the time against a 58% background.
- **The risk ranking has no measurable predictive value yet.** Spearman against
  measured enrichment is approximately zero on every variant of the score.
  See `experiments/EXP-002`.
- The catalytic viability filter is supported by the data, including its
  deliberate exclusion of the glycine-rich loop. See `experiments/EXP-001`.
- The benchmark has n = 40 usable measurements. That is too few to justify
  tuning any constant. See `experiments/EXP-003` for the sweep and the
  decision not to act on it.
- **Flagged precision is 0.80** against an in-pocket base rate of 0.75 (n = 5),
  up from 0.70 (n = 10), after buried surface area and solvent exposure
  replaced the atom-count proxy. The *rank order* still has no measurable
  signal; what improved is which positions reach the head of the list.
  See `experiments/EXP-005`.
- **The catalytic positions are detected, not curated.** 15 of 15 kinases
  correct; it abstains outside protein kinases rather than guessing, and it
  corrected two positions we had written down by hand. This is what lets a new
  kinase target be added without a biologist writing a table entry.
  See `experiments/EXP-004`.
- **Both abstentions have now fired on a real target.** On RpoB the catalytic
  detector discounts 0 of 323 substitutions and AlphaMissense returns nothing.
  Designed to abstain and observed abstaining are different claims; until
  EXP-008 only the first was true.
- **The negative class exists and is unused.** The WHO catalogue grades 107
  mutations as *consistent with susceptibility*. ABL1 had no negative class at
  all, which is why EXP-006 could only measure recall. This is the dataset that
  would let the EXP-007 question be answered properly, and is the single
  highest-value thing not yet done.

## Scope, after a second and third target

APOLLO prioritises substitutions that break a drug **by disrupting a contact the
drug makes.** That is the claim, and it is narrower than the one the project
started with.

Measured on three targets (EXP-006, EXP-008):

| target / drug | known-answer set | in contact set | flagged |
|---|---|---|---|
| EGFR / osimertinib | 40 DMS variants at pocket positions | — | precision 0.80 (n = 5) |
| ABL1 / imatinib | 89 published imatinib-insensitive mutations | 13 of 89 | **4 of 89** (4 of 13 in-pocket) |
| RpoB / rifampicin | 25 WHO high-confidence rifampicin mutations | **22 of 25** | **13 of 25** (13 of 22 in-pocket) |

T315I ranks 4 of 399 untuned. But 76 of the 89 ABL1 mutations fall outside the
contact set, acting by shifting the DFG-out/DFG-in equilibrium — resistance
without touching the drug. They are unscoreable by a contact model, not
under-scored by this one. Read the in-pocket figure (4 of 13) for how the
*scoring* is doing; the rest is architecture.

**EGFR flattered the method**: its resistance is dominated by precisely what the
score models (steric gatekeeper, covalent anchor). One target hid the boundary;
two revealed it. See `METHODS.md` §3a.

**RpoB tested it the other way, and the prediction held** (EXP-008). Rifampicin
resistance is overwhelmingly contact-based, so the method should reach it: 88%
of the WHO high-confidence set falls inside the contact zone against ABL1's 15%,
same code and same constants. Pocket selection independently recovered the
rifampicin resistance-determining region, 11 of 17 contact residues inside it.

Note what that is and is not. It is evidence about **scope** — this target's
resistance is the kind a contact model can see. It is **not** evidence that the
scoring works, and no baseline has been run on RpoB. The two failures are the
informative part: H445 (3.8 Å structure, side chain modelled away from the drug,
6 of 7 variants missed) and **S450L — flagged but rank 26**, for the mutation
behind ~70% of clinical rifampicin resistance, because it is held by a hydrogen
bond and the score has no hydrogen-bond term.

## Targets

| target | drug(s) | family | why it is here |
|---|---|---|---|
| EGFR | erlotinib, gefitinib, osimertinib | human kinase | the original target; a deep mutational scan exists |
| ABL1 | imatinib | human kinase | a second target, which revealed the scope limit (EXP-006) |
| RpoB | rifampicin | **bacterial RNA polymerase** | neither human nor a kinase; resistance is contact-based, so it tests scope the other way (EXP-008) |

Adding a target is adding an entry to `analysis/targets.py`. RpoB needed two
code changes beyond that: a non-Ensembl coding-sequence source, and a numbering
offset, because the TB field numbers rpoB six residues lower than UniProt.

## Writing the paper

`PAPER_SKELETON.md` — section-by-section skeleton with, for each part, what to
write, which of our numbers support it and where they live, and what not to
claim. Written to be filled in by hand.

## The baseline, and what it says

Every score here is compared against the simplest alternative: **how close is
the residue to the drug?** A ruler. If four multiplied factors cannot beat a
ruler, they are not earning their complexity.

```
  population              n  distance   atoms  |  property  disruption    risk
  all                    40    +0.111  +0.078  |    +0.066      +0.144  +0.053
  reachable (1 nt)       34    +0.171  +0.202  |    -0.068      +0.000  -0.040
```

On the reachable row — the variants DNA can actually produce in one step — **the
baselines beat everything we built.** At n = 34 nothing is significant, distance
included, so the honest reading is: *nothing tested shows a reliable
relationship with the experiment, and the simplest baseline does at least as
well as the elaborate score.*

This does not touch pocket selection (75% vs 58%), the catalytic detection, or
the ABL1 scope result — separate claims on separate evidence. See
`experiments/EXP-007`.

## Validation policy

The benchmark is a **regression guard, not an objective function.** It may veto
a change; it may never choose one.

The reason is that it is a single deep mutational scan of a single target with
one drug, and APOLLO is meant to generalise to drug resistance broadly. A
constant tuned to maximise agreement with EGFR/osimertinib is a constant fitted
to EGFR/osimertinib, and at n = 40 most of what would be fitted is noise
(`EXP-003` measured exactly this: a weight grid reached Spearman +0.190 against
the current +0.066, at p ≈ 0.24, optimised on the same points it was scored on).

So a change has to be defensible from mechanism *before* the benchmark is
consulted — as buried surface area was (`EXP-005`) and as reweighting was not
(`EXP-003`). The benchmark's job is then to catch a change that is wrong in a
way the argument did not anticipate: a sign flip, a broken normaliser, a
reachability bypass.

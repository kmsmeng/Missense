# EXP-005 — Buried surface area and solvent exposure replace the atom-count proxy

- **Date:** 2026-12-21
- **Status:** adopted
- **Commit before:** `a2cadce`
- **Commit after:** *(uncommitted at time of writing)*
- **Snapshots:** `2026-12-21-motif-detection` → `2026-12-21-burial-area` → `2026-12-21-burial-full`

Run in two stages, snapshotted separately, so each term's effect is
attributable on its own.

## Question

The only geometry in `disruption` was distance plus a count of heavy atoms
inside a 4 Å sphere. Does replacing that count with measured buried surface
area, and adding a term for how much solvent is left around the residue,
improve the ranking — and does it fix the arginine dominance that EXP-001 named
as unresolved?

This change was chosen because it is justifiable **without the benchmark**: it
is general geometry, not a weight tuned on one target. That matters, because
the project's position (see `METHODS.md`, *Validation policy*) is that the DMS
may veto a change but may never choose one.

## Hypothesis

Written before running anything:

> The atom count is a bad proxy for contact area and buried surface area is the
> standard measure, so switching should help on first principles regardless of
> what the benchmark says. We expected the residues topping the erlotinib list
> (L788R, L792R, M793R) to be ones that barely touch the drug, and expected the
> area term to demote them. We expected a separate exposure term to demote rim
> residues that make a large contact but still face solvent, and we predicted
> **D800** specifically, because it is the clearest rim residue in the pocket
> and D800Y was already a known false positive.

## What was changed

New `analysis/burial.py`, computing two quantities per residue per complex via
Shrake–Rupley (Biopython), cached per PDB entry:

- `buried_area` = SASA(protein alone) − SASA(protein + drug) — the surface the
  drug covers.
- `rsa_holo` = SASA(protein + drug) / maximum for that amino acid — the surface
  still facing solvent *after* the drug binds. Maxima from Tien et al. (2013)
  *PLoS ONE* 8:e80635, theoretical values.

`analysis/scoring.py`:

| constant | value | basis |
|---|---|---|
| `AREA_FULL` | `40.0 Å²` | **[judgement]** observed per-residue range is ~3–81 Å²; 40 is where a contact stops being incidental |
| `AREA_FLOOR` | `0.3` | **[judgement]** a residue the drug barely brushes still counts for something |
| `RSA_FREE` | `0.30` | **[judgement]** residual exposure at which a position counts as fully open |
| `EXPOSURE_WEIGHT` | `0.6` | **[judgement]** the most disruption that open solvent can excuse; never all of it |

`contact_weight()` gained a `buried_area` argument which, when supplied,
replaces the atom term. `ATOM_FLOOR`/`ATOM_STEP` are kept, marked superseded, as
the fallback for a caller with no structure-derived area. New
`exposure_factor(rsa_holo)`, returning 1.0 for a missing measurement so absent
data can never look like safety.

The disruption axis is now:

```
disruption = contact_weight × property_change × anchor × exposure
contact_weight = distance × backbone × buried-area
```

**The exposure term is deliberately not applied on the covalent branch.**
Exposure asks whether the new side chain can avoid the drug by pointing at
solvent, which is a packing question. Breaking a covalent bond is chemistry: the
bond is gone whether or not there is room beside it. Applying it would have
discounted C797S by a third for a reason that does not apply to it.

### One measurement that looked right and was not

The obvious quantity is "is this residue buried", from the structure with the
drug stripped out. It does not work. Removing the drug leaves an empty pocket,
and the pocket lining is then solvent-accessible: measured that way **L718 — the
single largest contact in all three EGFR structures — reads as ~50% exposed**,
indistinguishable from a rim residue. The empty pocket is not solvent-accessible
in any sense that matters. The drug has to be present for exposure to mean
anything, and the interface has to be measured as a *difference*, not a level.
This is recorded because the apo number looks plausible until it is checked.

## Result

### Why the atom count had to go

In 1M17:

| residue | atoms within 4 Å | buried area |
|---|---|---|
| M793 | 6 | 13.2 Å² |
| L844 | 1 | 36.2 Å² |

The atom count was measuring how a side chain happens to be oriented with
respect to an arbitrary sphere, not how much of it the drug touches.

### Stage 1 — area replaces atom count

The predicted demotion happened. Erlotinib's top 8:

```
before  L718R L788R L792R M793R T790R M793K L718P L788P
after   L718R L844R L718P L844P L718Q L844Q T790R T790K
```

L788 buries 5.8 Å² and L792 4.8 Å² against erlotinib — they barely touch it —
and both left the head. L718, the largest interface at 57.8 Å², went to rank 1.
L718Q, a genuine osimertinib resistance mutation, reached rank 5 (it was 17
before any of this work).

Benchmark, n = 40: `disruption` Spearman +0.128 → **+0.155**; flagged precision
0.70 → 0.714; false positives 3 → 2.

**But the area term promoted D800Y**, from rank outside the head to gefitinib #6
and osimertinib #8, because D800 buries 45.8 Å². D800Y is a measured false
positive (enrichment −6.58). This is exactly what stage 2 was for.

### Stage 2 — exposure term added

```
D800Y   risk 0.365 (broken)  ->  0.182 (weakened)
```

Final heads, against the pre-work baseline:

| drug | baseline top 8 | now |
|---|---|---|
| erlotinib | L718R L788R L792R M793R T790R M793K L718P L788P | L844R L844P L844Q T790R L718R T790K T854R L718P |
| gefitinib | L788R L718R C797R M793R L788P L792R T790R C797W | C797R L844R C797W L844P T790R L844Q C797Y T790K |
| osimertinib | C797R C797W C797Y C797F C797G C797S L718R D800V | C797R C797W C797Y C797F C797G C797S L844R L718R |

Benchmark, osimertinib:

| metric | baseline | stage 1 | stage 2 |
|---|---|---|---|
| `disruption` Spearman (n = 40) | +0.128 | +0.155 | **+0.144** |
| `disruption` Spearman (1 nt, n = 34) | −0.004 | −0.002 | **+0.000** |
| flagged precision | 0.70 (n = 10) | 0.714 (n = 7) | **0.80 (n = 5)** |
| false positives | 3 | 2 | **1** |

Flagged counts fell: erlotinib 37 → 28, gefitinib 51 → 41, osimertinib 32 → 25.
13/13 check scripts pass.

## Interpretation

**What this establishes.** The atom-count term was measurably worse than buried
area as a measure of contact, and the two spurious erlotinib positions it
inflated (L788, L792) were inflated for exactly the predicted reason. The
exposure term demoted the one residue it was predicted to demote, D800, on an
argument made before the number was looked at. Flagged precision rose from 0.70
to 0.80 while the in-pocket base rate stayed 0.75, so the flagged set is now
better than chance within the pocket rather than slightly worse.

**What this does not establish.** The rank correlations did not meaningfully
move: +0.128 → +0.144 at n = 40 is noise. The honest summary is that **the
ranking still has no measurable rank-order signal**; what improved is which
positions reach the head and which substitutions get flagged. The precision
figures rest on 5–10 variants and should not be quoted without that n.

**What could still be wrong.**

- **L844 now dominates all three heads**, which is the same shape of problem as
  the old arginine dominance — one position taken by its three most drastic
  substitutions — moved to a better-justified position. L844 buries 34–36 Å²
  with `rsa_holo` ≈ 0.01, so it is genuinely a major buried contact, and L844V
  is a documented resistance mutation; in the DMS every L844 variant enriches
  positively (+2.5 to +4.1), the same direction as L718. But every one of them
  falls below the read-depth floor, so that is **suggestive, not evidence**, and
  it is not counted in the benchmark.
- The remaining cause of the pattern is the **direction-blind property term**:
  `property_change` takes the absolute magnitude, so gaining and losing bulk are
  the same number. That is the next change (see Follow-ups).
- The four new constants are hand-set judgement. They were not swept against
  the benchmark, on purpose.
- Buried area is measured for the **wild-type** residue. The mutant's own
  interface is not modelled, and the backbone is assumed unchanged.
- Nothing here sees fold stability: a core substitution far from the drug can
  destabilise the protein and is invisible to this.

## Decision

**Adopted**, both stages. The justification is mechanical and target-general, it
holds without reference to the benchmark, and the benchmark declined to veto it.

## Follow-ups

- **Direction-aware property change.** In a tight pocket, gaining bulk clashes
  and losing bulk opens a cavity; both break binding but by different
  mechanisms, and collapsing them to an absolute magnitude discards that. Now
  that burial is available, the two can be weighted differently by how buried
  the position is — which is the general form of the argument and should
  dislodge the L844R/P/Q head. Expected to be EXP-006.
- `AREA_FULL` could be set from the distribution of interface areas across many
  complexes rather than from the three in hand.
- L718C remains the largest miss (enrichment +6.51, 1.9 M reads) and is missed
  on the reachability axis, not this one: `CTG → TGC` is a three-base change.
  Burial cannot touch it.

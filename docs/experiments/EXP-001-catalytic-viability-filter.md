# EXP-001 — Catalytic-motif viability filter

- **Date:** 2026-12-16 (implemented), 2026-12-20 (validated against experiment)
- **Status:** adopted, and since confirmed experimentally
- **Commit after:** `71f6c66`
- **Snapshots:** none taken before the change — the snapshot tooling did not
  exist yet. Before-numbers below are from a simulation run during planning and
  are reproducible by setting `VIABILITY_FACTOR = 1.0`.

## Question

The rankings were topped by substitutions at catalytically essential residues.
Are these resistance mutations, and if not, can they be excluded without also
excluding real hits?

## Hypothesis

They are not resistance mutations but dead kinases. A cancer cell that disables
the enzyme it depends on dies and never becomes a clinical problem. To the
scoring, however, a dead kinase looks ideal: large property change, drug cannot
bind, top of the list. Excluding them should remove the dead-kinase heads
without disturbing genuine hits.

## What was changed

New module `analysis/viability.py`: four curated positions carrying ×0.1.

| Position | Motif |
|---|---|
| K745 | β3 lysine |
| E762 | αC glutamate |
| D837 | HRD aspartate |
| D855 | DFG aspartate |

Wired into the `reach_for` closure in `analysis/service.py`, so
`reachability = codon_factor × viability_factor`. `scoring.py` was not touched.

The glycine-rich loop (G719, G721, G724) was deliberately **excluded**, on the
grounds that G719S/A/C are activating mutations found in patients — damaging to
catalysis is not the same as non-viable.

## Result

**Dead-kinase heads removed:**

| Drug | before | after |
|---|---|---|
| erlotinib | **D855V**, **D855Y**, L718R, L788R, L792R, M793R, **D855G**, T790R | L718R, L788R, L792R, M793R, T790R, M793K, L788P, L718P |
| gefitinib | L788R, **K745T**, L718R, C797R | L788R, L718R, C797R, M793R |
| osimertinib | C797R, C797W, C797Y, C797F, C797G, C797S, **D855V**, L718R | C797R, C797W, C797Y, C797F, C797G, C797S, L718R, D800V |

L718Q, a genuine osimertinib resistance mutation, rose 17→11 (erlotinib),
20→15 (gefitinib), 18→14 (osimertinib). "Broken" counts fell 41→28, 48→36,
10→8. G719S was untouched, as intended.

**Experimental confirmation, added 2026-12-20** (Wang et al. 2025, GEO
GSE305057; see EXP-002 for the dataset):

| Variant | Measured enrichment under osimertinib | Interpretation |
|---|---|---|
| K745M | +0.36 | no enrichment — dead kinase, correctly discounted |
| D855N | −0.77 | depleted — dead kinase, correctly discounted |
| **G719S** | **+3.02** | real hit — correctly *not* discounted |
| **G721A** | **+2.83** | real hit — correctly *not* discounted |

## Interpretation

The filter does what it was designed to do, and the experimental data supports
both halves of the design decision: the four catalytic positions do not produce
viable escape, and the glycine-rich loop does. Had the loop been swept into the
list on a "conserved motifs" rule, two measured hits would have been buried.

What this does **not** establish:

- The ×0.1 magnitude. Any value heavy enough to clear the flagged band would
  have produced these results. The constant is unjustified beyond its sign.
- Coverage. Four hand-picked positions catch dead-by-no-catalysis and are
  blind to dead-by-not-folding anywhere in the protein.
- **One contrary datum:** K745T measures +1.24 (15 reads) — weakly enriched at
  a position we discount tenfold. K745M and D855N are flat, so the position as
  a whole behaves as expected, but this is worth watching if more data arrives.

## Decision

Adopted. The sign of the effect is right and now has experimental support.

## Follow-ups

- The ×0.1 is tuned so that no discounted substitution can reach the flagged
  band — the highest any reaches is 0.035 against a 0.15 threshold. That is a
  hand-set cutoff standing in for calibration. Noted as a deviation: because a
  discounted substitution can never appear as a row, the UI reports them as a
  count in the dark bar instead of a per-row marker, with
  `scripts/check_viability.py` asserting the invariant so the marker gets added
  if this ever changes.
- Replacing the curated list with a continuous per-residue viability score
  (protein language model or ΔΔG) is the field-standard approach. Deferred:
  it adds model weights and a term that cannot be checked by hand.
- Watch K745T if the benchmark grows.

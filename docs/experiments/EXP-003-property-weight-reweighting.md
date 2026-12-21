# EXP-003 — Reweighting the property term

- **Date:** 2026-12-20
- **Status:** **deferred — no change made**
- **Commit before:** `a2cadce` (unchanged)
- **Snapshot:** `docs/snapshots/2026-12-20-baseline` (no "after" snapshot: nothing was changed)

## Question

The property term's weights (`volume 0.5, hydropathy 0.3, charge 0.2`) are
hand-set, and hydropathy dominates in practice despite carrying the smaller
weight. Does any alternative weighting measurably improve agreement with
experimental resistance data?

## Hypothesis

Yes. The reasoning going in: because real substitutions approach the hydropathy
maximum routinely and the volume maximum almost never, the term is effectively
a greasiness detector, which puts arginine substitutions at the top of every
non-covalent ranking. Rebalancing toward volume, or adding a burial term,
should improve the correlation.

This hypothesis was supported by two independent routes before testing — the
arithmetic decomposition of L→R (hydropathy 0.277 of a 0.397 raw total, volume
0.020) and `RESEARCH.md` §9, which independently flagged the same weight as
weakly supported.

## What was tested

No source file was modified. Candidate property functions were evaluated
directly against the benchmark (EXP-002), measuring Spearman correlation with
measured osimertinib enrichment. Tested on all paired variants (n = 40) and on
single-nucleotide variants only (n = 34).

Also run: an exhaustive grid over the three weights in steps of 0.1 summing
to 1.

## Result

| property variant | Spearman (all, n=40) | Spearman (1 nt, n=34) |
|---|---|---|
| **current** 0.5 / 0.3 / 0.2 | **+0.066** | **−0.068** |
| volume only (absolute) | +0.152 | +0.121 |
| hydropathy only | +0.097 | −0.001 |
| **charge only** | **−0.213** | **−0.329** |
| volume, signed — loss of bulk only | +0.161 | +0.097 |
| volume, signed — gain of bulk only | −0.070 | −0.065 |
| hydropathy, loss of greasiness only | +0.024 | −0.046 |

Best weighting found by exhaustive grid search: **Spearman +0.190** at
volume 0.5, hydropathy 0.5, charge 0.0 (n = 40).

## Interpretation

Three things are visible, and only the third is actionable.

1. **The direction of the original hypothesis is weakly supported.** Volume
   alone (+0.152) beats the current blend (+0.066), and *loss* of bulk is the
   best single term (+0.161) — consistent with the mechanism at position 718,
   where the smaller substitutions C, V and S enrich while the isosteric L718I
   is the most depleted variant measured anywhere (−9.39). That pattern says
   the term should be directional rather than an absolute magnitude.
2. **The charge term is anti-correlated**, and more strongly than any other
   term is correlated: −0.21 overall, −0.33 on reachable variants. If any
   single finding here is real, it is this one.
3. **None of it is significant.** At n = 40 a Spearman of 0.19 has p ≈ 0.24 and
   a 95% interval of roughly ±0.31. The best grid result is not distinguishable
   from the current value, and the grid was optimised on the same 40 points it
   was scored on — a textbook overfit. `RESEARCH.md` §8 warns about exactly
   this, noting published ABL1 benchmarks where in-distribution AUROC of 0.94
   collapsed to 0.58 under mutation-disjoint splits.

Changing a constant on this evidence would mean fitting noise on forty data
points and then reporting the fit as an improvement. The fact that it would
*look* like progress in a changelog is the reason not to do it.

## Decision

**No change made.** The benchmark is too small to justify tuning.

What would change this decision, in order of preference:

1. **A larger benchmark.** A second EGFR scan from MaveDB/ProteinGym, or the
   2025 BCR-ABL scan, giving a held-out set the weights were not chosen on.
2. **A mechanistic term rather than a refit.** A burial / solvent-accessibility
   weighting is justified *a priori* — a surface L→R genuinely should not score
   like a buried one — and so does not depend on this benchmark to be
   defensible. It can then be tested rather than fitted.
3. **Dropping the charge term**, which is the one change with a consistent sign
   across both populations. Still n = 40, so still not yet.

## Follow-ups

- Make the volume term directional (loss of bulk weighted above gain) — this
  has mechanistic justification at position 718 independent of the fit.
- Add solvent accessibility. This is the change `RESEARCH.md` §6 and §9 both
  recommend, and the one that addresses the original complaint without
  requiring the benchmark to adjudicate it.
- Re-run this experiment once a second dataset exists, scoring the candidates
  chosen here on data they were not selected on.

## Note on process

This is the second diagnosis in this project to survive confident reasoning and
fail on contact with data — the first being L718C, blamed on the property term
when the cause was codon distance (EXP-002). Both were caught only because the
numbers were computed before the change was made. That ordering is now the
documented procedure in `docs/README.md`.

# EXP-007 — Does the score beat a ruler?

- **Date:** 2026-12-21
- **Status:** adopted (the baseline); the result is a **negative finding**
- **Snapshots:** `2026-12-21-scope-statement` → `2026-12-21-distance-baseline`

## The question, in plain terms

Every experiment so far compared the new version of our score against the old
version of our score. None of them asked the more basic question:

> Is our score better than just measuring how close each residue sits to the
> drug?

That is the simplest thing anyone could do. A ruler. No chemistry, no weights,
nothing to tune, no code beyond one distance measurement. If four multiplied
factors cannot beat a ruler, the factors are not earning their complexity.

It is also the first thing a reviewer will try, which is the other reason to
ask it ourselves first.

## Hypothesis

Written before running it:

> We expected the full score to beat distance. The whole design argument is
> that *which* amino acid replaces *which*, and whether the DNA can get there,
> matter on top of proximity. We expected distance to do reasonably well, since
> it is most of what the contact term is built from, but not to win.

## What was changed

`analysis/benchmark.py`: two baseline columns added to every population in
`evaluate()`, reported **before** our own numbers in `format_report()`:

- `distance` — the residue's closest distance to the drug, negated (closer
  should mean more dangerous).
- `atoms` — the heavy-atom count retired in EXP-005 for being a bad proxy for
  contact. Kept as a second baseline: if the thing we discarded still tracks the
  experiment better than its replacement, that should be visible, not buried.

The report also now prints a one-line verdict saying whether our score beat the
baselines, so the comparison cannot be skimmed past.

## Result

Rank correlation against the measured osimertinib enrichment. +1 means the same
order as the experiment, 0 means no relation, −1 means the reverse order.

```
  population              n  distance   atoms  |  property  disruption    risk
  all                    40    +0.111  +0.078  |    +0.066      +0.144  +0.053
  reachable (1 nt)       34    +0.171  +0.202  |    -0.068      +0.000  -0.040
```

**On the reachable row — the only variants the genetic code can actually
produce, so the only ones a patient can present — both baselines beat
everything we built.** Distance gets +0.171 and the retired atom count +0.202,
while the full disruption axis sits at +0.000 and risk at −0.040.

On the "all" row, disruption (+0.144) does beat distance (+0.111). But that row
includes variants needing two or three simultaneous base changes, which do not
occur as single events — so it is the less meaningful of the two.

## Interpretation

**Plainly: we cannot show that the score does anything a ruler does not.** The
part of the method with real measured signal is deciding *which residues are in
the pocket at all* — variants at pocket positions are resistant 75% of the time
against a 58% background. Once inside the pocket, our ordering is not
demonstrably better than sorting by proximity.

**The honest statement is weaker than "distance wins", though.** At n = 34
nothing here is statistically significant, distance's +0.171 included. The
correct wording is: *no measure tested shows a reliable relationship with the
experiment, and the simplest baseline does at least as well as the elaborate
score.* Claiming distance beats us would be making the same mistake in reverse —
reading a result into too few data points.

**Why this went unnoticed for six experiments.** Each one asked "is this better
than what we had?" and several times the answer was yes — EXP-005 moved
disruption from +0.128 to +0.144 and improved flagged precision from 0.70 to
0.80. None asked "is this better than nothing?" A benchmark that only ever
compares you to your previous self will report progress indefinitely.

**What it does not overturn.** Pocket selection (the 75% vs 58% result), the
catalytic-residue detection (EXP-004, which is checked against 15 kinases and
not against this benchmark at all), and the scope finding on ABL1 (EXP-006) are
all untouched by this. Those are separate claims resting on separate evidence.

**What could still be wrong.** 40 measurements from one target and one drug,
and only 34 in the meaningful row. The reference is a cell-based assay whose
read depth is thin for most variants. A larger or second dataset could change
this either way — which is an argument for getting one, not for discounting
this.

## Decision

**Adopted.** Both baselines are now permanent columns in the benchmark, printed
before our own numbers, with an explicit verdict line.

The negative result is recorded and reported, not worked around. Specifically:
no constant was adjusted in response to it, because adjusting constants until
the comparison looks better is the exact failure this baseline exists to catch.

## Consequences for the paper

The claim "APOLLO prioritises resistance mutations by structural scoring" is
**not supported by our own data** and should not be written. What the evidence
does support:

1. Pocket selection has measurable signal (75% vs 58%).
2. Contact-based scoring reaches only a minority of clinical resistance — 13 of
   89 for imatinib — with a mechanistic reason (EXP-006).
3. EGFR flatters this class of method; one target hides the boundary.
4. Catalytic residues can be read off a kinase sequence (EXP-004), which
   corrected two numbering errors taken from the literature.
5. **Inside the pocket, a multi-factor physicochemical score could not be shown
   to outperform simple proximity at the sample sizes available.**

Point 5 stated by us is a contribution. Point 5 discovered by a reviewer is a
rejection.

## Follow-ups

- Any future scoring change must beat both baselines on the reachable row, not
  just beat the previous version. That is now enforced by the report.
- The direction-aware property term (EXP-005 follow-up) is still worth trying,
  but the bar it has to clear is now explicit and is higher than it looked.
- A second, better-powered dataset is the main thing that would make any of
  these comparisons decisive.

# EXP-004 — Catalytic residues detected from sequence instead of curated

- **Date:** 2026-12-21
- **Status:** adopted
- **Commit before:** `a2cadce`
- **Commit after:** *(uncommitted at time of writing)*
- **Snapshots:** `docs/snapshots/2026-12-20-baseline` → `docs/snapshots/2026-12-21-motif-detection`

## Question

The viability filter (EXP-001) needs to know which positions are catalytically
essential. That list was hand-curated, one entry per target. Can it be read off
the protein's own sequence and structure instead, accurately enough to replace
the curation — and does it abstain rather than guess when it cannot?

This is the question that decides whether APOLLO can meet a new target without a
biologist writing a table entry first, so it matters more to the generalisation
claim than any scoring constant does.

## Hypothesis

Written before running anything:

> The four catalytic residues are the same four in every protein kinase,
> because every protein kinase does the same chemistry to the same molecule of
> ATP, and three of the four sit in short conserved motifs. So they should be
> findable by pattern. We expected the raw patterns to be ambiguous in a
> full-length protein and expected to need a disambiguating constraint; we did
> not know in advance what that constraint would be. We expected the αC
> glutamate, which has no motif, to need structural geometry. We expected the
> detector to be *mostly* right and were prepared for it to need the curated
> table as an override on several targets.

## What was changed

New `analysis/motifs.py`:

| residue | motif pattern | the residue is |
|---|---|---|
| HRD aspartate (catalytic base) | `H[RGCKA]D` | match + 2 |
| DFG aspartate (Mg²⁺ chelator) | `D[FLWY]G` | match + 0 |
| β3 lysine | `[LIVMFYCA]A[LIVMFYCA]K` | match + 3 |
| αC glutamate | *no motif* | geometric |

Constants, with how each was set:

| constant | value | basis |
|---|---|---|
| `HRD_TO_DFG` | `(15, 40)` | **[verified]** measured at exactly 20 in 14 of 15 kinases, 23 in ALK; widened for untested families |
| `B3_TO_HRD` | `(60, 260)` | **[verified]** 93 in EGFR/ABL1, 170 in KIT, 168 in FLT3 (kinase-insert domain) |
| `SALT_BRIDGE_MAX` | `4.0 Å` | **[standard]** conventional salt-bridge cutoff; observed bridges measure 2.78 and 3.05 Å |

`analysis/viability.py`: `ESSENTIAL` renamed `CURATED` and demoted to a test
fixture; new `resolve(target, sequence, complexes)` merges detection with
curation and records any disagreement; `factor()` now takes the resolved mapping
rather than a target name, so detection runs once per scan instead of once per
substitution.

`analysis/service.py`: `_matrix_for` calls `resolve()` once and passes the
result into the `reach_for` closure; provenance is returned to the UI as
`discounted.source`.

New `scripts/check_motifs.py`.

### The disambiguation, which is the real content

Each pattern alone is ambiguous: EGFR contains `HKD` at 805 as well as the real
`HRD` at 835, ERBB2 matches the DFG pattern three times, ALK and KIT each match
the β3 pattern twice. Taking the first or best hit would be wrong roughly a
third of the time and wrong *silently*.

What disambiguates is kinase-domain architecture, which is far more constrained
than any one motif. The catalytic loop and the DFG motif are a near-fixed
distance apart because the activation loop between them has a conserved length.
So the rule is not "find HRD" but "find the one HRD/DFG pair with a plausible
kinase-domain spacing". That pair was unique in all 15 kinases tested. The β3
lysine is then anchored off the confirmed HRD rather than searched freely.

## Result

**15 of 15 kinases, 44 of 45 residues**, none of which the detector was tuned
against beyond EGFR:

```
EGFR  K745 D837 D855     FGFR1 K514 D623 D641     MET    K1110 D1204 D1222
ABL1  K271 D363 D381     FLT3  K644 D811 D829     SRC     K298  D389  D407
BRAF  K483 D576 D594     RET   K758 D874 D892     PDGFRA  K627  D818  D836
ALK   K1150 D1249 D1270  KIT   K623 D792 D810     BTK     K430  D521  D539
ERBB2 K753 D845 D863     JAK2  K882 D976 D994     MEK1    —     D190   D208
```

**Two cases where the detector disagreed with the positions we first wrote down
turned out to be the detector being right and us wrong.** Both are recorded in
`check_motifs.py` because both are instructive:

- **SRC** — we expected K295. Human P12931 has `VAIK` at 295–298, so the
  catalytic lysine is **K298**. K295 is the *chicken* Src numbering that
  dominates the older literature. A hand-curated table would have inherited
  this error; reading the sequence cannot.
- **PDGFRA** — we expected D842. The `DFG` is at 836–838, so the catalytic
  aspartate is **D836**. D842 is DFG+6, in the activation loop: it is the
  well-known imatinib-resistance mutation in GIST, which is the *opposite* of
  catalytically essential. Curating it would have filtered out one of the
  mutations the tool exists to find.

**MEK1 is a genuine partial.** Its β3 context is `VMARK` — an arginine where
the pattern wants a hydrophobic. No β3 lysine is reported; D190 and D208 are
reported normally.

### Abstention

```
1M17   E762 at 3.05 Å from K745 NZ   (next nearest glutamate 9.43 Å)  → E762
4WKQ   E762 at 2.78 Å                (next nearest 11.56 Å)           → E762
6JXT   E762 at 13.35 Å — and E746 is 12.32 Å, so it is NEARER        → abstains
```

6JXT is in the αC-out inactive conformation, so the salt bridge is broken. **A
nearest-glutamate rule would have confidently returned E746**, which is neither
the αC glutamate nor catalytically essential. Hence a hard distance threshold
with abstention, and polling every structure the target has: two of three vote,
they agree, consensus E762 — matching the curated value.

Albumin (P02768), which has no kinase domain, yields an empty result and a note
saying no HRD/DFG pair has kinase-domain spacing.

### Effect on scores

**None.** Snapshot diff against the baseline, all three drugs:

```
erlotinib     flagged 37 -> 37  (+0);  0 rows changed
gefitinib     flagged 51 -> 51  (+0);  0 rows changed
osimertinib   flagged 32 -> 32  (+0);  0 rows changed
```

Detection reproduces the curation exactly on EGFR, so the output is identical
while the mechanism is now general. 13/13 check scripts pass.

## Interpretation

**What this establishes.** For protein kinases, the catalytic positions can be
obtained from the sequence with no per-target curation, and the detector's
failure mode is abstention rather than a wrong answer. The two corrections it
forced on us are evidence that reading the sequence is not merely as good as
curating — on numbering traps it is better, because a curated number is only as
good as the paper it was copied from.

**What this does not establish.** Nothing for targets that are not protein
kinases. A GPCR or a protease has no HRD motif; the detector abstains, the
viability axis returns 1.0 everywhere, and that axis is simply absent. The
generalisation is "any protein kinase", which is most of the targeted-therapy
resistance problem but not all of drug resistance.

**What could still be wrong.** The 15 kinases tested are all from families with
well-described catalytic machinery. Atypical kinases (PDHK, RIO, ABC1) and
pseudokinases are untested; a pseudokinase that has lost its β3 lysine should
arguably have *no* viability filter, and whether the detector handles that
gracefully is unknown. The spacing windows were widened past the observed range
by judgement, not by measurement.

## Decision

**Adopted.** It changes no score, reproduces the hand-checked answer, and
removes the single biggest obstacle to adding a target.

The curated table is kept rather than deleted, and detection is used *in
preference to it* rather than only as a fallback. That ordering is deliberate:
if detection only ran where no curation existed, it would never be exercised on
the one target that can be checked, and a bug in it would first surface on a
target where nobody could see it.

## Follow-ups

- A **protein language model** is the natural successor for this slot and is
  named as future work. Motif detection answers "is this residue part of the
  canonical catalytic machinery"; a PLM could answer the broader question
  "would the protein still fold and function", which covers residues with no
  motif and targets with no kinase domain. It also has the failure mode that
  sank AlphaMissense here (`analysis/tolerance.py`) — a general fitness score
  cannot separate "dead" from "works differently in a way the tumour likes" —
  so it needs evaluating against that specific confound, not adopted on
  reputation. See `docs/METHODS.md`, *Planned*.
- Pseudokinase and atypical-kinase behaviour is untested.
- MEK1's β3 lysine is undetected. Broadening the pattern to `[LIVMFYCA]A.K`
  would catch it; it was not done, because a wider pattern trades a visible gap
  for possible silent errors elsewhere, and that is the wrong trade here.

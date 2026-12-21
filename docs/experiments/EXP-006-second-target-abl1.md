# EXP-006 — A second target: ABL1 / imatinib

- **Date:** 2026-12-21
- **Status:** adopted (the target); the recall result is a **finding**, not a defect to tune away
- **Commit before:** burial + motif work, committed
- **Commit after:** *(uncommitted at time of writing)*
- **Snapshots:** `2026-12-21-burial-full` → `2026-12-21-second-target`

## Question

Every generalisation claim in this project was theoretical. The pipeline had
only ever been run on EGFR, with three drugs that all bind the same pocket in
the same conformation. Does it work on a second target — and what does the
second target reveal that one target could not?

Chosen over three competing scoring changes (direction-aware volume,
direction-aware hydropathy, grouping the list by position) on this reasoning:

| what we did | what we learned |
|---|---|
| Reweighted the property term against EGFR (EXP-003) | Nothing keepable — best grid was noise at p ≈ 0.24 |
| Added burial, measured on EGFR (EXP-005) | Precision up, Spearman +0.128 → +0.144, i.e. noise |
| Probed pocket-character gating (unrecorded, negative) | The measure is unreliable at 1–5 contacting atoms |
| **Tested motif detection on 15 kinases (EXP-004)** | **Found two errors in our own knowledge, changed the code** |

Tuning against EGFR had produced nothing we could keep. The one time generality
was tested directly it paid off immediately. So: test generality.

## Hypothesis

Written before running anything:

> The pipeline should mostly work, because only `targets.py` is EGFR-specific
> since EXP-004 removed the curated catalytic table. We expected the numbering
> to be the hard part — ABL1 has two isoforms differing by 19 residues and the
> clinical literature uses 1a numbering — and expected T315I to rank highly,
> since it is a gatekeeper mutation like T790M. We expected some clinical
> mutations to be missed. **We did not predict how many, or why.**

## What was changed

`analysis/targets.py`: an `ABL1` entry (P00519, MANE Select `ENST00000318560`,
structure `1IEP` + ligand `STI`, non-covalent), plus a new `KNOWN_MISMATCHES`
table recording structures that legitimately disagree with UniProt, with
reasons. Nothing else in `analysis/` was touched.

`scripts/snapshot.py`: `take()` now snapshots **every** target rather than one,
and `diff()` compares whatever drugs two snapshots share, so snapshots taken
before ABL1 existed still diff cleanly. Files stay named `<drug>.csv`.

New `scripts/check_abl1.py`.

**Choice of structure.** 1IEP (Nagar et al. 2002, 2.1 Å) is imatinib bound to
the **DFG-out inactive** conformation, which is the conformation imatinib
selects for and the one its resistance mutations act on. This matters to the
result below.

## Result

### It worked on the first run

```
1IEP  offset +0   269/274 residues match UniProt
pocket, 21 residues:  L248 Y253 V256 A269 K271 E286 V289 M290 V299 I313
                      T315 F317 M318 G321 I360 H361 R362 L370 A380 D381 F382
T315 in the contact set: yes, 2.88 A, side chain

catalytic residues, detected with no curated entry for this target:
   K271  beta-3 lysine        (VAIK motif)          IN POCKET
   E286  alpha-C glutamate    (salt bridge to K271 at 3.10 A in 1IEP)  IN POCKET
   D363  HRD aspartate        (HRD at 361, DFG at 381, gap 20)
   D381  DFG aspartate                              IN POCKET
```

**T315I ranks 4 of 399 scored substitutions**, with no tuning of any kind.

The five numbering mismatches are accounted for: 225–228 are the first four
modelled residues, a vector-derived cloning scar at the construct's N-terminus,
20 residues from the nearest pocket residue; N336S is a single unexplained
substitution and is not a drug contact. None reaches a score.

**EGFR output was unchanged** — 0 rows changed on all three drugs. Adding a
target cannot perturb an existing one.

### Three things that only a second target could show

**1. The viability filter mattered for the first time.** Three of the four
catalytic residues are inside imatinib's pocket. In all three EGFR structures,
D837 and E762 are not drug contacts, so the filter had never reached a ranked
row — EXP-001's own notes say it was "listed to state intent". On ABL1 it
actively discounts K271, E286 and D381. The payoff from EXP-004 is not only
that no table had to be written, but that the axis is now exercised.

**2. F382 reproduced the glycine-rich-loop trap, independently.** The DFG
phenylalanine heads the ranking (F382S rank 1, F382C 13, F382V 25, F382Y 36,
F382I 43). It is a regulatory-spine switch residue and looks exactly like
something a "all conserved motifs" filter would catch. **It must not be
filtered: F382L is itself a reported clinical resistance mutation**, so the
position is demonstrably viable. This is the same judgement EXP-001 made about
G719 in EGFR, arrived at on a different target with different biology — which
is the best evidence yet that the restraint was right rather than lucky.

**3. The recall result.**

Against the published imatinib-insensitive spectrum — Table 1, row 1 of Soverini
et al., *J Hematol Oncol* 12:131 (2019), doi:10.1186/s13045-019-0815-5, open
access, compiled there from published studies 2001–2018:

```
in the 4.0 A contact set : 13 of 89  (15%)
flagged by APOLLO        :  4 of 89  (recall 0.04)
flagged, of the in-pocket :  4 of 13  (recall 0.31)   <- the informative one
```

Flagged: T315I (rank 4), L370P (12), V289A (39), Y253H (40).

The 13 in-pocket mutations and their scores:

| mutation | dist Å | risk | outcome |
|---|---|---|---|
| T315I | 2.88 | 0.384 | rank 4 |
| L370P | 3.80 | 0.342 | rank 12 |
| V289A | 3.84 | 0.190 | rank 39 |
| Y253H | 3.56 | 0.174 | rank 40 |
| F382L | 3.40 | 0.136 | not flagged |
| A380T | 3.33 | 0.121 | not flagged |
| F317C | 3.33 | 0.119 | not flagged |
| F317V | 3.33 | 0.092 | not flagged |
| L248V | 3.63 | 0.085 | not flagged |
| V289I | 3.84 | 0.073 | not flagged |
| F317I | 3.33 | 0.059 | not flagged |
| F317L | 3.33 | 0.048 | not flagged |
| Y253F | 3.56 | 0.140 | not flagged |

**Read the conditional figure, not the raw recall.** Raw recall mixes two
different failures: substitutions this method cannot see in principle, and
substitutions it can see and scores badly. Only the second is a scoring problem,
and inside the pocket the misses are almost all conservative swaps — four of the
five F317 variants, V289I, L248V — which the direction-blind property term
under-weights. **That part is fixable. The 76 outside the pocket are not.**

## Interpretation

**This is the most important result in the project so far, and it is negative.**

The misses are not weak scores. **15 of 21 are outside the contact set
entirely**, several at 9–17 Å: D276G at 16.7 Å, H396R at 15.5 Å, M343T at
14.6 Å, E355G at 9.5 Å, M351T at 8.3 Å. They are *unscoreable by this method*,
not under-scored by it.

The reason is mechanistic and was predictable in hindsight. Imatinib binds the
DFG-out **inactive** conformation. The dominant mechanism of imatinib
resistance is a mutation that shifts the conformational equilibrium back toward
the active state — which confers resistance **without touching the drug at
all**. APOLLO models steric and chemical disruption of a contact. It does not
model conformational equilibrium, and no adjustment to any constant in it can.

Of the six that *are* in the pocket, four score low because they are
conservative swaps (F317L 0.048, Y253F 0.14, F382L 0.136, L248V 0.085) — the
direction-blind property term under-weighting small changes.

### EGFR flattered the method

This is the finding to carry into the paper. EGFR resistance is dominated by
precisely what APOLLO models: a gatekeeper that sterically blocks the drug
(T790M) and loss of a covalent anchor (C797S). One target made a
contact-disruption model look like a general approach to drug resistance. The
second target shows its actual domain of validity:

> APOLLO prioritises substitutions that break a drug **by disrupting a contact
> it makes**. Where resistance works that way, it finds it — T790M, C797S,
> T315I. Where resistance works through conformational equilibrium, allosteric
> coupling, or expression, it is blind, and will be blind however its constants
> are set.

That is a narrower claim than "a general tool against all kinds of drug
resistance", and it is the honest one. It is also *falsifiable and useful*,
which the broader claim was not.

**On the reference set.** An earlier version of this experiment used 21
mutations assembled from general knowledge rather than transcribed from a
source. That was replaced with the published table above. The revision mattered
in both directions: 20 of the 21 appear in the published table, but **L387M does
not** (the table has L387F and L387V), and the published list credits APOLLO
with two hits the hand-made list had missed entirely — **L370P at rank 12 and
V289A at rank 39**. A hand-assembled reference set was wrong about both the
numerator and the denominator.

Two independent checks on the transcription are asserted by `check_abl1.py`:
all 89 reference residues match P00519, and all 89 positions fall inside the
kinase domain the paper defines as "amino acids 235 through 498 of the ABL1 **1a**
protein isoform". The second is also **independent confirmation of the isoform
convention** — the paper states 1a numbering explicitly, which is what this
target entry assumes and what the clinical T315 numbering requires.

The ELN recommendations paper (Soverini et al., *Blood* 118(5):1208–15, 2011,
doi:10.1182/blood-2010-12-326405, PMID 21562040) was the first source tried.
Both the publisher and ScienceDirect return HTTP 403 to automated access and it
is not in PubMed Central, so it could not be read; the 2019 position paper by
the same lead author is open access and carries the equivalent table.

**What could still be wrong.** The 2019 table is a compiled resistance spectrum,
not one cohort's observations, so it has no frequency weighting — a method that
found only T315I would score the same recall as one that found only F486S, which
is clinically absurd. The paper marks its most frequent mutations in boldface,
which does not survive text extraction, so that weighting is unavailable here
and the recall figure treats all 89 as equal. A second ABL1 structure (2HYY)
would also test whether the pocket definition is robust to crystal choice.

## Decision

**Adopted.** ABL1/imatinib is a permanent second target, and `check_abl1.py`
joins the suite.

The recall figure is kept and reported rather than tuned against. Widening the
contact cutoff until the allosteric mutations fall inside it would raise recall
and mean nothing — those residues do not contact imatinib at any cutoff that is
still a contact.

## Follow-ups

- **Scope statement in the UI and README.** The tool currently presents itself
  as general. It should say what it models and what it does not, in the app, not
  only in these docs.
- **Direction-aware property term** is now better motivated than before: four of
  the six in-pocket clinical mutations are conservative swaps scored low. It can
  now be evaluated on two targets instead of one, which is what EXP-003 lacked.
- **A conformational term** is the honest answer to the 15 misses and is a
  research project, not a constant. Worth naming in the paper as the principal
  limitation. A protein language model (see `METHODS.md` §2.5) is one of the few
  instruments that might see allosteric coupling from sequence alone.
- A second ABL1 structure (2HYY) to test pocket-definition robustness.
- 1IEP's N336S is unexplained. It is non-contacting, so it changes nothing, but
  it should be traced to the deposition.

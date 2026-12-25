# EXP-008 — Third target: M. tuberculosis RpoB / rifampicin

- **Date:** 2026-12-25
- **Status:** adopted
- **Snapshots:** `2026-12-21-distance-baseline` → `2026-12-25-third-target-rpob`

## Why this target

Two reasons, and the second matters more than the first.

**It is the first target that is neither human nor a kinase.** Everything in
APOLLO was built against human protein kinases. Nothing had ever tested whether
the method, or the code, survives contact with another fold.

**And its resistance mechanism should suit us.** EXP-006 found that imatinib
resistance is mostly *conformational* — mutations that change which shape the
protein folds into, from 9–17 Å away, never touching the drug. Rifampicin is the
opposite: it sits in a pocket on RpoB and blocks the growing RNA transcript, and
its resistance mutations are concentrated in a short stretch that lines that
pocket. If the contact model is right about anything, it should be right here.

That makes this a real test rather than a demonstration: we predicted the
direction of the result before running it.

## Hypothesis

Written before the first scan:

> Contact coverage will be far higher than ABL1's 15%, because the mechanism
> matches the method. We expect most of the published resistance set to be
> inside the 4 Å contact zone. We do **not** expect this to show the score
> works — only that the method's *scope* fits this target, which is a different
> claim.

## The numbering, which is the trap on this target

Three rulers name the same residue:

| numbering | the famous mutation | used by |
|---|---|---|
| E. coli rpoB | **S531L** | older literature |
| H37Rv rpoB | **S450L** | the WHO catalogue, every TB lab |
| UniProt P9WGY9 | **S456L** | APOLLO internally |

UniProt begins **six residues before** the H37Rv annotation, because the gene
has an alternative start codon — UniProt flags the H37Rv entry `ALT_INIT`. This
is ABL1's isoform trap again, and worse, because there are three conventions
rather than two and the middle one is the only one a TB lab will recognise.

Verified rather than assumed: all eight literature positions we checked
(L430, Q432, D435, S441, H445, S450, L452, I491) match P9WGY9 at exactly +6,
and nowhere else in a ±30 window.

**Decision: UniProt stays the internal ruler**, because every other module
assumes it and switching would break the structure viewer, the heatmap and the
exports at once. The target carries a `literature_offset`, and every ranked row
and CSV row now also carries the H37Rv name. Printing only our number would make
correct output look wrong to the one audience able to check it.

## What was changed

- `analysis/targets.py` — the `RPOB` entry, with the numbering warning.
- `analysis/reachability.py` — `fetch_cds` gained a `source` (Ensembl or ENA;
  M. tuberculosis is not in the Ensembl endpoint) and an `offset`. The CDS is
  **left-padded with `NNN`** so UniProt indexing stays identical for every
  target, and `reachability()` returns None for a padded codon: positions 1–6
  have no coding sequence, and that is reported as unknown rather than as a
  guess.
- `analysis/tolerance.py` — AlphaMissense now **abstains** instead of raising
  when an accession has no prediction. It covers the human proteome and nothing
  else, so a bacterial target lands there by design.
- `analysis/service.py`, `ui/ranking.py`, `ui/theme.py` — the literature name,
  shown beside ours and carried in the export.
- `scripts/check_rpob.py` — new, 20 assertions.

## Result

### Structure and numbering

| | |
|---|---|
| structure | 5UHC, chain C, 3.8 Å |
| alignment to P9WGY9 | **1126 of 1126 residues, offset 0, zero mismatches** |
| contact residues (4 Å) | 17 |
| of those, inside the RRDR (426–452) | 11 |

The chain holding rifampicin was identified automatically by existing code, in
an eight-chain 400 kDa complex, with no special handling. That is the single
most reassuring thing in this experiment.

### Recall against the WHO catalogue

Reference: the high-confidence rifampicin set from the 2021 WHO catalogue
(Walker et al., *Lancet Microbe* 2022;3(4):e265–e273,
[doi:10.1016/S2666-5247(21)00301-3](https://doi.org/10.1016/S2666-5247(21)00301-3)),
built from 38,215 isolates across 45 countries.

| | RpoB / rifampicin | ABL1 / imatinib |
|---|---|---|
| published mutations checked | 25 | 89 |
| **inside the contact zone** | **22 (88%)** | 13 (15%) |
| flagged | 13 (0.52) | 4 (0.04) |
| flagged among those scored | 13/22 (**0.59**) | 4/13 (0.31) |

**The hypothesis held.** Contact coverage is 88% against ABL1's 15%, and the
difference is the biology: rifampicin resistance disrupts contacts, imatinib
resistance changes a conformation.

Flagged: L430P, L430R, Q432K, Q432P, Q432E, D435V, D435Y, D435G, H445L, S450L,
S450W, L452P, I491F.

## Two real failures, both informative

### H445 — six of seven variants missed

H445Y, H445D, H445R, H445N, H445C and H445P all score 0.04–0.17 and are not
flagged. Only H445L is. These are high-confidence catalogue mutations.

The cause is measurable: **H445 buries only 3.5 Å²** while sitting 3.42 Å from
the drug. Our area term therefore gives it a contact weight of 0.361 — nearly
the floor. A histidine that close burying that little means its side chain is
modelled pointing *away* from rifampicin.

At 3.8 Å resolution, side-chain orientation is exactly the thing that is least
certain. This is the resolution caveat showing up precisely where it was
predicted to, and it is the first time a structure's quality has visibly
changed our answer.

### S450L — flagged, but only rank 26

S450L causes roughly 70% of clinical rifampicin resistance. We rank it 26th,
with risk 0.344. It is correctly called broken, but it should lead this list.

S450 is the **closest residue to rifampicin in the whole pocket, 2.43 Å** — and
it buries just 12.2 Å², because serine is tiny. Contact weight 0.513.

This is not a resolution artefact. It is a gap in the model: **S450 makes a
hydrogen bond to rifampicin, and APOLLO has no hydrogen-bond term at all.** We
measure buried surface area, which is a good proxy for packing and a poor one
for a specific polar contact. A small residue making one critical bond is
invisible to us.

That is a cleaner statement of a limitation than anything EGFR or ABL1 produced,
because here the geometry is unambiguous and the clinical importance is not in
doubt.

## What correctly went quiet

- **Viability filter: 0 positions discounted.** `motifs.py` searched for the
  three kinase motifs, found nothing in a bacterial RNA polymerase, and
  abstained. Designed behaviour, first exercised on a target where it matters.
- **AlphaMissense: no panel.** No prediction exists for P9WGY9. It now returns
  None rather than raising.

Both were built to abstain and had never been tested on a target that would
actually make them do it.

## Effect on the existing targets

**None.** 0 rows changed across all four previous target/drug pairs. The change
is additive.

## What this does NOT show

Stating this plainly, because the result is flattering and could easily be
oversold:

**This is not evidence that the scoring works.** It is evidence that the
method's *scope* fits this target — that rifampicin resistance is the kind of
resistance a contact model can see at all. Those are different claims, and
EXP-007 showed the ranking does not beat simple distance on the one target where
we can measure it.

There is no benchmark for RpoB yet. The distance baseline has not been run here,
because we have no continuous measurement to correlate against.

**And the obvious next step is sitting in the same catalogue.** It grades 1,149
mutations as associated with resistance and **107 as consistent with
susceptibility**. That is a *negative class* — the thing ABL1 completely lacked,
and the reason EXP-006 could measure recall and nothing else. With graded
resistant and susceptible mutations at the same positions, we could finally ask
whether the score separates them, and whether it does so better than distance.

That is the single most valuable unused dataset we have.

## Decision

**Adopted.** RpoB and rifampicin are the third target.

## Follow-ups

- **Use the WHO catalogue's susceptible set as a negative class**, and run the
  EXP-007 baseline comparison on this target. Highest value of anything here.
- **A hydrogen-bond term.** S450L is the clearest case we have ever had for one.
- Check whether a higher-resolution rifampicin complex exists; re-run H445 if so.
- `AREA_FULL = 40` was set from EGFR structures at 1.85–2.6 Å. RpoB's buried
  area runs 1.1–60.3 Å², a similar range, so it transfers — but it was never
  meant to carry a 3.8 Å structure.
- The other TB drugs (isoniazid is a poor fit — resistance is loss of KatG
  function, not blocked binding; moxifloxacin/GyrA is a better candidate).

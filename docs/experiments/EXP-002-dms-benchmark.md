# EXP-002 — Experimental benchmark, and the first measurement of the ranking

- **Date:** 2026-12-20
- **Status:** adopted (infrastructure); result is a **negative result** for the ranking
- **Commit before:** `a2cadce`
- **Snapshot:** `docs/snapshots/2026-12-20-baseline`

## Question

Does APOLLO's ranking predict which mutations actually break osimertinib?
Until now the tool had never been compared to any measurement, so "is this
good?" had no answer.

## Hypothesis

The ranking carries real signal. The pocket-selection step and the risk
ordering were both expected to beat chance, with the ordering adding value on
top of pocket membership.

## Data source

Wang et al., *npj Precision Oncology* 9:294 (2025), "Deep mutational scanning
reveals EGFR mutations conferring resistance to the 4th-generation EGFR
tyrosine kinase inhibitor BLU-945". DOI 10.1038/s41698-025-01086-2.
Data: **GEO GSE305057**, eight gzipped codon-count CSVs totalling 60 KB,
reachable through the FTP mirror (the GEO web page is CAPTCHA-walled):

```
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305057/suppl/
```

Design: a saturation library of the EGFR kinase domain in Ba/F3 cells, grown
14 days under osimertinib (100 nM), BLU-945 (100 nM), the combination, or DMSO.
Cells whose mutation both keeps EGFR signalling and stops the drug survive and
multiply. Enrichment relative to DMSO is therefore a direct readout of
resistance. Two biological replicates per condition.

**Numbering.** The deposited files number sites 1–268 with no statement of
where that sits in EGFR. Derived by translating their wild-type codons and
aligning to P00533: `uniprot_pos = site + 711`, covering **712–979**. The
alignment is exact apart from one position, UniProt 858 (L in wild type, R in
their construct), which is the L858R background the paper states it used. One
mismatch in 268 confirms the offset. `scripts/make_dms_reference.py` asserts
this and refuses to run otherwise.

**Score definition.** Per-site frequency, pooled across replicates, with a
pseudocount: `log2( (treated+1)/site_depth ÷ (dmso+1)/site_depth )`. Replicate
direction agreement is recorded per row.

## Limits of the dataset

- Background is **L858R**, not wild-type EGFR. APOLLO scores against wild type.
- Coverage is **712–979** only.
- **Read depth is thin.** Ba/F3 with IL-3 withdrawal over 14 days selects hard
  for the parental L858R, so the surviving pool is >99.9% wild-type by read
  count and most variants are gone before being counted. Of 5,360 possible
  substitutions, 831 clear 5 reads in the control and 468 are both deep enough
  and replicate-consistent. **Only 40 of those overlap APOLLO's osimertinib
  pocket.** The widely-quoted "17,000 variants" is the library size, not the
  usable measurement count.
- Only osimertinib overlaps APOLLO's drug list; BLU-945 is not modelled.

## The methodological trap, which cost a false diagnosis

**A deep mutational scan cannot test the reachability axis, and comparing
`risk` to enrichment is therefore the wrong comparison.**

Saturation mutagenesis synthesises every codon deliberately — the genetic code
is bypassed on purpose. So the experiment measures variants that no patient can
present. APOLLO's `reachability` axis exists precisely to down-weight those, so
comparing `risk` to enrichment penalises the tool for modelling something the
experiment deliberately removed.

The clearest case is **L718C**: the single strongest signal in the whole screen
(+6.51; 24,838 → 1,914,686 reads), scored 0.0037 by APOLLO. This was first
diagnosed as a failure of the property term. It is not: L718's codon is CTG,
and CTG→TGC is a **three-base change**, so `codon_factor = 0.02`. The
chemistry term is not what suppressed it.

The benchmark therefore reports three quantities — `property_change`,
`disruption`, `risk` — on two populations, all variants and single-nucleotide
variants only. The source paper applies the same single-nucleotide filter
before making any clinical claim.

## Result

```
scored substitutions          285
with a usable measurement      40
base rate of resistance      0.75  (n=40, all measured variants at pocket positions)

RANK CORRELATION with measured enrichment (Spearman)
  population              n   property   disruption    risk
  all                    40     +0.066       +0.128  +0.061
  reachable (1 nt)       34     -0.068       -0.004  -0.049

FLAGGED SET   7/10 confirmed = 0.70 precision  (base rate 0.75)
  flagged but measured NOT resistant:
    D800Y   enrichment  -6.58   risk 0.292  (weakened)
    A743D   enrichment  -0.70   risk 0.205  (weakened)
    L792H   enrichment  -0.30   risk 0.158  (weakened)
```

Biggest misses — measured resistant, not flagged:

| mutation | enrichment | risk | disruption | nt | reads |
|---|---|---|---|---|---|
| L718C | +6.51 | 0.004 | 0.186 | 3 | 1,914,686 |
| G719S | +3.02 | 0.020 | 0.020 | 1 | 54 |
| G719V | +1.95 | 0.079 | 0.079 | 1 | 71 |
| D800E | +1.73 | 0.057 | 0.057 | 1 | 44 |
| L718S | +1.60 | 0.066 | 0.331 | 2 | 17 |

Known cases, for the record: T790M +1.75 under osimertinib and −0.96 under
BLU-945 (correct — BLU-945 is designed to defeat T790M); C797S +1.72 / −1.46;
L718V +3.49 / +7.59 (the paper's headline BLU-945 finding); K716T +1.44 /
+6.42.

## Interpretation

**Pocket selection works. The ranking does not, on this evidence.**

- Variants at APOLLO pocket positions are resistant 75% of the time, against
  58% across all well-powered variants in the screen. Contact geometry,
  distance and atom counting are doing real work.
- Every Spearman is approximately zero, and `property`, `disruption` and `risk`
  are indistinguishable from each other and from no correlation. With n = 40 a
  Spearman of 0.13 has a 95% interval of roughly ±0.31 — these numbers do not
  exclude zero, but neither do they support the ranking.
- Flagged precision (0.70) is **below** the in-pocket base rate (0.75). On ten
  well-powered rows that difference is meaningless, but there is no evidence
  the ordering beats "any mutation in the pocket".

This is the first honest measurement of the tool and it is a negative result
for its central claim. It does not say the method is wrong; it says the method
is unvalidated and the ordering is currently unsupported.

What could still be wrong with the measurement itself: the L858R background
differs from what APOLLO scores; n = 40 is small; the Ba/F3 readout conflates
drug resistance with kinase activity (which is the point, but it means a
variant can deplete for reasons unrelated to the drug).

## Decision

Infrastructure adopted:

| File | Role |
|---|---|
| `scripts/make_dms_reference.py` | builds the reference CSV from GEO, asserts the numbering |
| `analysis/benchmark.py` | scores APOLLO against it; three quantities, two populations |
| `scripts/check_benchmark.py` | prints the report |
| `scripts/snapshot.py` | freezes rankings + constants for before/after comparison |
| `analysis/service.py::scores()` | new public accessor returning every scored substitution, flagged or not — the ranking cannot be measured from `triage()` alone, which returns only our own hits |

The negative result is recorded rather than acted on. See EXP-003 for why no
constant was changed on the strength of it.

## Follow-ups

1. **More data is the priority, not tuning.** n = 40 cannot justify any change.
   Candidates: MaveDB / ProteinGym for a better-powered EGFR scan; the 2025
   BCR-ABL scan (4,922 missense variants, three imatinib doses) which would
   also test generalisation beyond EGFR.
2. Most strong measured hits fall **outside the 8 Å pocket** (K823A, H835R,
   E804M, P772S, T790I, S895N). The structural cutoff cannot see them. This is
   a known limit, now measured rather than asserted.
3. T790 is not in osimertinib's 4 Å contact set, which is why T790I appears as
   out-of-pocket. Worth checking whether the 4.0 Å cutoff is too tight for this
   structure.
4. D800Y is the clearest false positive: well-powered, replicate-consistent,
   strongly depleted (−6.58), and we call it weakened at rank 11. Worth a
   look at what the score is reacting to.

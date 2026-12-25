# Methods

The method as implemented on 2026-12-25, after EXP-008. The last committed state
is `78b4061`; the third target is applied in the working tree. Every constant is
listed with where it lives and why it has the value it has. Nothing here is
fitted to data; all of it is hand-set from structural reasoning, which is the
single most important caveat about the whole method.

Citation status is marked per claim: **[verified]** means checked against the
cited source during this project, **[standard]** means textbook or widely
tabulated and not individually re-checked, **[judgement]** means our own choice
with no external support.

---

## 1. Inputs

### 1.1 Target definition
One target per entry, defined by a UniProt accession and a coding sequence.

| Target | UniProt | Length | Coding sequence | Source |
|---|---|---|---|---|
| EGFR | P00533 | 1210 aa | ENST00000275493 (MANE Select) | Ensembl |
| ABL1 | P00519 | 1130 aa | ENST00000318560 (MANE Select, isoform 1a) | Ensembl |
| RpoB | P9WGY9 | 1178 aa | CCP43410.1 | ENA |

The coding sequence is checked to translate to exactly the UniProt sequence
before it is used; if it does not, the run is refused rather than reading codons
from the wrong frame. **[verified]**

RpoB is the one target where the check does not start at residue 1. The
*M. tuberculosis* H37Rv gene annotation uses an alternative start codon six
residues downstream of the one UniProt chose — UniProt flags the EMBL entry
`ALT_INIT` — so `CCP43410.1` is 1172 codons covering UniProt residues 7–1178.
It is accepted with `cds_offset: 6`, which validates the translation against
`sequence[6:]` and pads the first six positions with `NNN`. Those six positions
then have no codon, and `reachability()` returns `None` for them rather than a
guessed codon distance. Zero mismatches across all 1172 aligned residues.
**[verified]** The wrong accession for this gene, `AAA21416.1`, translates to
1177 aa with mismatches throughout — a different strain — and the translation
check rejects it, which is the check doing its job.

### 1.2 Drug definition
One co-crystal structure per drug, curated by hand from RCSB:

| Drug | PDB | Ligand code | Resolution | Covalent residue |
|---|---|---|---|---|
| erlotinib | 1M17 | AQ4 | 2.6 Å | — |
| gefitinib | 4WKQ | IRE | 1.85 Å | — |
| osimertinib | 6JXT | YY3 | 2.3 Å | C797 |
| imatinib | 1IEP | STI | 2.1 Å | — |
| rifampicin | 5UHC | RFP | 3.8 Å | — |

All five structures are of the wild-type protein, so every drug is tested
against the same unmutated pocket for its target. **[verified]**

**5UHC is the resolution outlier and it shows.** At 3.796 Å it is more than a
full ångström worse than anything else here, and side-chain positions at that
resolution are substantially less certain than backbone. This is not a
theoretical caveat: see §3a, where RpoB H445 buries only 3.5 Å² at 3.42 Å from
rifampicin — a histidine that close burying that little means its side chain is
modelled pointing away from the drug — and six of its seven catalogue variants
are missed as a result. It was chosen because it is the best available
rifampicin-bound *M. tuberculosis* transcription complex; the alternatives are
worse (5UH6 3.837 Å, 5UHB 4.29 Å). **[verified]** 5UHC is an eight-chain
~400 kDa initiation complex; chain C is the one that maps to P9WGY9, and the
existing chain-selection code found it without a special case, matching
1126 of 1126 observed residues at offset 0 with zero mismatches. **[verified]**

### 1.3 Residue numbering
PDB files number residues however the depositor chose; 1M17 counts from the
mature protein, 24 lower than UniProt. The offset is derived by sliding the
structure's residues against the UniProt sequence and keeping the shift with
the most agreement, then audited residue by residue. Everything the pipeline
reports is in UniProt numbering. Engineered crystal mutations surface as
mismatches in that audit rather than silently corrupting the output.
**[verified]**

Covalent bonds are read from the mmCIF `_struct_conn` table (`covale` rows),
not assumed from the drug's chemistry. **[verified]**

#### 1.3a Literature numbering

Internal consistency is not enough when the field that would check the output
counts differently. RpoB is the case: **one residue has three names.**

| Ruler | Name | Who uses it |
|---|---|---|
| *E. coli* RNAP | S531L | older literature, by historical convention |
| H37Rv `rpoB` | **S450L** | the WHO catalogue and every TB lab |
| UniProt P9WGY9 | S456L | what APOLLO computes in |

UniProt starts six residues earlier than the H37Rv annotation (§1.1), so the
clinical name is always ours minus 6. The offset was **derived, not assumed**: a
±30 sweep against eight positions named in the literature found that **+6 matches
all eight and no other shift matches any**. **[verified]** Before the correction
only 2 of 8 key positions appeared to be drug contacts; after it, 7 of 8.

Targets may therefore declare `literature_offset` and `literature_numbering`.
UniProt stays the single internal ruler — nothing downstream changes — but every
ranked row and every CSV row additionally carries the literature name, so correct
output does not look wrong to the only people able to check it. Targets with no
second convention (EGFR, ABL1) declare no offset and show one name.

---

## 2. The score

```
risk = disruption × reachability

disruption   = contact_weight × property_change × anchor × exposure  (per drug)
reachability = codon_factor × viability_factor                      (per protein)

contact_weight = distance falloff × backbone × buried surface area
```

Either axis near zero sends risk to zero. A substitution that would destroy the
drug but needs three simultaneous base changes is not a route a patient will
present, and neither is one that leaves a kinase unable to catalyse.

### 2.1 contact_weight — `analysis/scoring.py`

How much a drug depends on a given residue, from the measured geometry.

```
if   dist <= NEAR:  w = 1.0
elif dist >= FAR:   w = 0.0
else:               w = (FAR - dist) / (FAR - NEAR)

if part == "backbone":  w *= BACKBONE_FACTOR
w *= AREA_FLOOR + (1 - AREA_FLOOR) × min(1.0, buried_area / AREA_FULL)
```

`buried_area` is SASA(protein alone) − SASA(protein + drug) for that residue,
in Å², from `analysis/burial.py` (Shrake–Rupley, Biopython). It is the surface
the drug actually covers. **[verified — a geometric measurement, not a model]**

| Constant | Value | Justification |
|---|---|---|
| `NEAR` | 3.5 Å | Van der Waals contact range. **[standard]** |
| `FAR` | 8.0 Å | Beyond this a residue cannot affect binding directly. **[judgement]** |
| `BACKBONE_FACTOR` | 0.3 | A missense mutation swaps the side chain and leaves the backbone in place, so a backbone-only contact survives the mutation. The value is a guess. **[judgement]** |
| `AREA_FULL` | 40 Å² | Buried area at which a contact counts fully. The observed per-residue range across the three EGFR complexes is ~3–81 Å²; 40 is where a contact stops being incidental. **[judgement]** |
| `AREA_FLOOR` | 0.3 | A residue the drug barely brushes still counts for something. **[judgement]** |
| `ATOM_FLOOR` / `ATOM_STEP` | 0.6 / 0.1 | **Superseded by `AREA_FULL`/`AREA_FLOOR`; kept only as the fallback when no structure-derived area is available.** Counted heavy atoms inside the 4 Å cutoff as a stand-in for contact area. It is a bad stand-in: in 1M17, M793 has six atoms inside the cutoff and buries 13 Å², while L844 has one atom inside it and buries 36. It was measuring side-chain orientation relative to an arbitrary sphere. **[judgement, EXP-005]** |
| contact cutoff | 4.0 Å | Defines pocket membership. 4–4.5 Å is the usual convention for "touching". **[standard]** |

Distances are Euclidean distances between heavy-atom coordinates in the
deposited structure — measurements from X-ray crystallography, not predictions.
Hydrogens are excluded throughout because crystallography usually cannot see
them. **[verified]**

### 2.1a exposure — `analysis/scoring.py`

How much of a substitution's disruption the open solvent at that position
excuses.

```
exposure = 1 - EXPOSURE_WEIGHT × min(1.0, rsa_holo / RSA_FREE)
```

`rsa_holo` is SASA(protein + drug) for the residue, divided by the theoretical
maximum for that amino acid (Tien et al. 2013, *PLoS ONE* 8:e80635, theoretical
values) — the fraction of the residue still facing bulk solvent *after* the drug
has bound. **[verified — measurement plus a published reference scale]**

A substitution at a buried position has nowhere to put extra bulk and must
clash or distort the pocket. The same substitution at the pocket rim can aim the
new side chain at open solvent and cost the drug very little. The score could
not previously tell those apart, which is why it treated every arginine as
catastrophic.

| Constant | Value | Justification |
|---|---|---|
| `RSA_FREE` | 0.30 | Residual exposure at which a position counts as fully open. **[judgement]** |
| `EXPOSURE_WEIGHT` | 0.6 | The most disruption open solvent can excuse — never all of it, since a rim residue is still a contact. **[judgement]** |

A missing measurement returns 1.0, so absent data can never look like safety.

**Not applied on the covalent branch**, deliberately. Exposure is a packing
question; breaking a covalent bond is chemistry, and the bond is gone whether or
not there is room beside it.

**Why the apo surface is not the measure.** Computing "is this residue buried"
with the drug stripped out does not work: removing the drug leaves an empty
pocket whose lining is then solvent-accessible, and measured that way L718 — the
largest contact in all three EGFR structures — reads as ~50% exposed. The drug
has to be present, and the interface has to be a difference rather than a level.
**[verified, EXP-005]**

### 2.2 property_change — `analysis/property_change.py`

How different the new amino acid is from the old one. No structure involved:
this is a pure function of the two residues, with only 400 possible values.

```
norm_volume     = |VOLUME[alt]     − VOLUME[ref]|     / 167.7
norm_hydropathy = |HYDROPATHY[alt] − HYDROPATHY[ref]| / 9.0
norm_charge     = |CHARGE[alt]     − CHARGE[ref]|     / 2

raw             = 0.5·norm_volume + 0.3·norm_hydropathy + 0.2·norm_charge
property_change = raw / 0.5745
```

Scales: side-chain volume in Å³ (Zamyatnin 1972, as commonly tabulated)
**[standard]**; Kyte–Doolittle hydropathy **[standard]**; formal charge at
pH 7.4, with histidine treated as neutral **[standard]**.

Normalisers are the largest span on each scale: 167.7 Å³ is W−G, 9.0 is I−R,
2 is D→K. The 0.5745 divisor is the raw score of G→W, the most disruptive swap
available; dividing by it makes the output span a true 0–1.

`WEIGHTS = {volume: 0.5, hydropathy: 0.3, charge: 0.2}` is **[judgement]**, and
is the weakest part of the method. Two consequences are documented and measured:

1. **The weights do not mean what they look like.** Because real substitutions
   approach the hydropathy maximum routinely and the volume maximum almost
   never, hydropathy dominates in practice despite the smaller weight. For
   L→R, hydropathy contributes 0.277 of a 0.397 raw total (70%) while volume
   contributes 0.020, because leucine and arginine are nearly the same size.
2. **The charge term is anti-correlated with measured resistance** on the
   available benchmark (Spearman −0.21 alone, −0.33 on reachable variants,
   n = 40/34). See `experiments/EXP-003`.

Direction is discarded: the terms are absolute magnitudes, so losing bulk and
gaining bulk score identically. Experimental data suggests this is wrong —
volume *loss* correlates better than absolute volume change — but not at a
sample size that justifies changing it.

**Naming note.** This module's output field is still called `disruption`, which
collides with the composite quantity of the same name in `scoring.py`. The
module was renamed from `features.py` to `property_change.py` at `a2cadce`; the
field rename has not been done. The CSV export column `disruption` carries the
composite, not this value.

### 2.3 anchor_factor and the covalent branch — `analysis/scoring.py`

Covalent inhibitors are handled as a fork, not a multiplier.

```
# mutation hits the residue the drug is bonded to
score = COVALENT_BASE + (1 − COVALENT_BASE) × property_change
        # contact_weight and anchor_factor are discarded

# every other case
anchor = ANCHOR_FACTOR if the drug is covalent else 1.0
score  = contact_weight × property_change × anchor
```

| Constant | Value | Justification |
|---|---|---|
| `COVALENT_BASE` | 0.6 | Losing the bonded cysteine always hurts, so the score starts high; the remaining 0.4 × property_change stops all 19 substitutions at that position from tying. **[judgement]** |
| `ANCHOR_FACTOR` | 0.5 | A drug held by a covalent bond depends less on any single other contact. **[judgement]** |

**Known generalisation hazard.** `ANCHOR_FACTOR` halves every non-anchor pocket
residue for any covalent drug. This is defensible for EGFR/osimertinib and
BTK/ibrutinib, where anchor-cysteine mutation is the dominant escape route
(C797S was 6–7% of FLAURA progressions; BTK C481S is >90% of BTK mutations in
ibrutinib-treated patients) **[verified via RESEARCH.md §7]**. It is backwards
for KRAS G12C, where resistance concentrates in second-shell switch-II residues
(Y96D, H95x, R68S) that this rule would suppress. Not a defect today; it
becomes one the day a second covalent drug is added. See `CHANGELOG.md`.

### 2.4 codon_factor — `analysis/reachability.py`

DNA mutates one base at a time, so the number of bases that must change inside
the codon bounds how often a substitution can arise.

```
REACH_FACTOR = {1: 1.0, 2: 0.2, 3: 0.02}
```

**[judgement]** in magnitude; the ordering is the confident part. Computed from
the *actual* codon in the MANE transcript, not the best case across synonymous
codons: threonine has four codons and only ACG reaches methionine in one step.
Taking the best case would call many two-base changes reachable and silently
disable the filter. EGFR 790 is ACG, which is part of why T790M is common.
**[verified]**

### 2.5 viability_factor — `analysis/viability.py`

A mutation is only a *resistance* mutation if the protein still works.
Positions where any substitution abolishes catalysis carry a ×0.1 penalty.

**These positions are detected, not curated.** `analysis/motifs.py` reads them
off the target's own sequence and structures, so a new protein kinase needs no
table entry written by hand. For EGFR, detection reproduces the hand-checked
list exactly and changed no score (EXP-004).

| Position | Motif | Role |
|---|---|---|
| K745 | β3 lysine | positions ATP phosphates; K745M/R are standard kinase-dead constructs |
| E762 | αC glutamate | salt bridge to K745, required for the active conformation |
| D837 | HRD aspartate | the catalytic base |
| D855 | DFG aspartate | chelates the Mg²⁺ ion ATP requires |

All four residue identities **[verified]** against P00533, and **[verified]**
as the positions the detector independently returns.
`VIABILITY_FACTOR = 0.1` is **[judgement]**.

#### How detection works

| residue | basis | rule |
|---|---|---|
| HRD aspartate | sequence | `H[RGCKA]D`, paired with DFG |
| DFG aspartate | sequence | `D[FLWY]G`, paired with HRD |
| β3 lysine | sequence | `[LIVMFYCA]A[LIVMFYCA]K`, anchored off the confirmed HRD |
| αC glutamate | structure | glutamate carboxylate within `SALT_BRIDGE_MAX` 4.0 Å of the β3 lysine NZ |

No pattern is used on its own. Each is ambiguous in a full-length protein —
EGFR contains `HKD` at 805 as well as the real `HRD` at 835 — so what
identifies the real pair is kinase-domain architecture: the HRD→DFG gap is
exactly 20 residues in 14 of 15 kinases tested and 23 in ALK, so
`HRD_TO_DFG = (15, 40)` admits one pair and rejects the rest. **[verified]**
`B3_TO_HRD = (60, 260)` is wide because KIT and FLT3 carry a kinase-insert
domain (170 and 168 residues, against 93 in EGFR). **[verified]**

**Accuracy: 15 of 15 kinases, 44 of 45 residues** (EGFR, ABL1, BRAF, ALK, ERBB2,
FGFR1, FLT3, RET, KIT, JAK2, MET, SRC, PDGFRA, BTK, MEK1), none tuned against
beyond EGFR. `scripts/check_motifs.py` asserts all of it. MEK1's β3 lysine is
the one miss: its context is `VMARK`, an arginine where the pattern wants a
hydrophobic.

**It corrected two numbers we had written down by hand** — SRC K295→**K298**
(K295 is the chicken Src numbering) and PDGFRA D842→**D836** (D842 is DFG+6, the
imatinib-resistance mutation, the opposite of catalytically essential). A
curated table inherits whichever number the source paper used; reading the
sequence cannot. **[verified, EXP-004]**

**Every step abstains rather than guesses.** The αC glutamate is the clearest
case: 6JXT is in the αC-out conformation, where the K745–E762 salt bridge is
broken and E746 is the *nearest* glutamate at 12.3 Å. A nearest-neighbour rule
would return E746 confidently and wrongly, so the rule is a hard 4 Å threshold
with abstention, polled across every structure the target has — 1M17 (3.05 Å)
and 4WKQ (2.78 Å) vote E762, 6JXT abstains. **[verified, EXP-004]**

**Scope: protein kinases only.** Serum albumin, and anything else without a
kinase domain, yields nothing — the detector abstains, `viability_factor` is 1.0
everywhere, and the axis is simply absent rather than wrong. This is most of the
targeted-therapy resistance problem, not all of drug resistance.

**That abstention has now fired on a real target.** RpoB is a bacterial RNA
polymerase subunit with no kinase domain at all. The detector returned nothing,
`viability_factor` is 1.0 at all 323 scored substitutions, and **0 positions were
discounted**. Designed-in abstention and observed abstention are different
claims, and until EXP-008 only the first was true here. **[verified, EXP-008]**
The consequence is also real rather than cosmetic: on RpoB the reachability axis
reduces to codon distance alone, so nothing in the score asks whether the mutant
polymerase still transcribes. For *this* target that gap is partly covered from
outside the method — the WHO catalogue only grades mutations seen in clinical
isolates, which are by construction viable — but the method itself is silent.

#### Planned: a protein language model

Motif detection answers a narrow question — is this residue part of the
canonical catalytic machinery — and answers it well. The broader question,
*would the mutant protein still fold and function*, covers residues with no
motif and targets with no kinase domain, and a protein language model is the
natural instrument for it.

It is named as future work rather than attempted, because it has the same
confound that sank AlphaMissense here (§3): a general fitness or likelihood
score cannot separate "the protein is dead" from "the protein works differently
in a way the tumour likes". T790M scores as firmly pathogenic and leaves a
perfectly functional kinase. Any PLM adopted for this slot has to be evaluated
against that specific failure — on known resistance mutations, not on
pathogenicity benchmarks — before it is multiplied into a score.

**The glycine-rich loop (G719, G721, G724) is deliberately excluded.** G719S/A/C
are activating EGFR mutations found in patients: damaging to catalysis is not
the same as non-viable. A sweep of "all conserved motifs" would bury real hits.
This exclusion is supported experimentally — G719S enriches +3.02 and G721A
+2.83 under osimertinib in the benchmark data. **[verified, EXP-001]**

D837 and E762 are not drug contacts in any of the three structures, so they
never affect output; they are listed to state intent.

### 2.6 Labels

```
risk  > 0.30          broken    ✕
0.15 ≤ risk ≤ 0.30    weakened  ∼
risk  < 0.15          holds     ·
```

Both thresholds **[judgement]**. They are not calibrated to any measured
probability, and the output is presented as a label and an ordering, never as a
probability. A glyph accompanies every colour so the output does not depend on
colour vision.

---

## 3. What is deliberately not in the score

**AlphaMissense.** Tested as a tolerance prior and rejected. It predicts
pathogenicity, which is neither "does the protein still fold and function" nor
"does the drug stop binding". The two notions conflict here: a resistance
mutation is pathogenic *and* keeps the protein working. Measured failure:
AlphaMissense calls 402 of 418 pocket substitutions damaging, which cannot
rank. It is displayed as per-position context in the UI and never multiplied
into a score. Reasoning preserved in `analysis/tolerance.py`. **[verified]**

It also has no coverage outside the human proteome. AlphaMissense DB returns no
`amAnnotationsUrl` for P9WGY9, because AlphaMissense is trained on and predicts
for human variants only. The lookup now **abstains** — caching the absence and
returning `None`, with every consumer guarding on it — rather than raising. This
was a genuine bug the third target exposed: before the fix, opening any RpoB
position crashed the page. **[verified, EXP-008]**

**Hydrogen bonding.** Not in the score, and the clearest known cost of leaving it
out. The score measures *buried surface area*, which is a good proxy for packing
and a poor one for a single directional polar contact. RpoB S450 hydrogen-bonds
to rifampicin and is the closest residue in the entire pocket at 2.43 Å, yet it
buries only 12.2 Å² because serine is small — so S450L, the single mutation
behind roughly 70% of clinical rifampicin resistance, is flagged but ranks **26**.
Nothing about the structure or its resolution explains that; the missing term
does. **[verified, EXP-008]**

---

## 3a. Scope: what this method can and cannot reach

Established by adding a second target (EXP-006), tested prospectively by adding
a third (EXP-008), and the most important single statement in this document.

APOLLO prioritises substitutions that break a drug **by disrupting a contact the
drug makes**. Where resistance works that way it finds it: EGFR T790M (a
gatekeeper blocking the drug sterically), EGFR C797S (loss of the covalent
anchor), ABL1 T315I (rank 4 of 399, untuned). Where resistance works by any
other mechanism it is blind, and will stay blind however its constants are set.

The measurement:

| target / drug | known-answer set | in the 4.0 Å contact set | flagged |
|---|---|---|---|
| EGFR / osimertinib | 40 well-powered DMS variants at pocket positions | — | precision 0.80 (n = 5) |
| ABL1 / imatinib | 89 published imatinib-insensitive mutations | 13 of 89 | **4 of 89**, or **4 of 13** in-pocket |
| RpoB / rifampicin | 25 WHO high-confidence rifampicin mutations | **22 of 25** | **13 of 25**, or **13 of 22** in-pocket |

The RpoB row is the one **pre-stated prediction** in this document that was
tested rather than explained after the fact. The scope claim says the method
reaches resistance that works by breaking a drug contact. Rifampicin resistance
is overwhelmingly of that kind — the mutations cluster in a 27-codon stretch of
the gene, the rifampicin resistance-determining region (RRDR, H37Rv 426–452),
which is the drug's binding site. So the prediction was: same code, same
constants, much higher in-contact fraction than ABL1. **88% against 15%**, and
conditional recall 0.59 against 0.31. **[verified, EXP-008]** Pocket selection
independently recovered the RRDR: 11 of the 17 contact residues fall inside it.

**What that row is not.** It is evidence about *scope* — that this target's
resistance is the kind a contact model can see — and not evidence that the
scoring works. There is no baseline figure for RpoB and no continuous
measurement to correlate against, so limitation 3 in §4 stands unchanged. The two informative
failures are H445 (§1.2, a resolution artefact) and S450L (§3, the missing
hydrogen-bond term), and the second of those is a scoring failure on a mutation
the method *can* see, which is the only kind that counts against it.

**The negative class exists for this target and is not yet used.** The same WHO
catalogue grades **107 mutations as consistent with susceptibility**. ABL1 had
no negative class at all, which is why EXP-006 could only measure recall. With
graded resistant and susceptible mutations at overlapping positions, the open
question from EXP-007 — does the score *separate* them, and does it beat plain
distance at separating them — becomes answerable. That is the highest-value
unused dataset in the project.

76 of the 89 ABL1 mutations lie outside the 4.0 Å contact set, several 9–17 Å
from imatinib. They are not weakly scored, they are **unscoreable**: imatinib
binds the DFG-out inactive
conformation, and the dominant mechanism of imatinib resistance is a mutation
that shifts the conformational equilibrium back toward the active state, which
confers resistance without touching the drug.

**EGFR flattered the method.** Its resistance landscape is dominated by exactly
what this score models, which made a contact-disruption model look like a
general approach to drug resistance. It is not one. It is a contact-disruption
model, which is a narrower claim and a testable one.

Read the **conditional** figure rather than the raw recall. Raw recall mixes
two different failures: substitutions this method cannot see in principle, and
substitutions it can see and scores badly. Only the second is a scoring problem.
Inside the pocket the recall is 4 of 13, and the misses there are conservative
swaps (F317L 0.048, F317I 0.059, V289I 0.073, F317V 0.092) that the
direction-blind property term under-weights — which is fixable. The 76 outside
the pocket are not.

The ABL1 reference set is Table 1, row 1 of Soverini et al., *J Hematol Oncol*
12:131 (2019), doi:10.1186/s13045-019-0815-5 (open access, PMC6894351),
compiled there from published studies 2001–2018. It is transcribed from the
source, and `scripts/check_abl1.py` asserts that all 89 reference residues match
P00519 and all 89 positions lie inside the kinase domain the paper defines as
"amino acids 235 through 498 of the ABL1 **1a** protein isoform" — which is also
independent confirmation of the isoform convention this project uses.
**[verified]**

Mechanisms outside scope, in rough order of how much they cost:

1. **Conformational equilibrium / allostery** — the ABL1 result above.
2. **Fold destabilisation** — a core substitution far from the drug.
3. **Expression and pharmacokinetics** — amplification, efflux, bypass
   signalling. Not structural at all.

## 4. Stated limitations

1. **On-target point mutations only.** Gene amplification, bypass-pathway
   activation and lineage plasticity are invisible to the method. In FLAURA,
   MET amplification caused more osimertinib resistance (16%) than C797S (6%) —
   the largest route in our own flagship case is out of scope. **[verified]**
2. **No fitted constants.** Every number is hand-set. Thresholds do not
   correspond to measured probabilities.
3. **The ranking is unvalidated, and loses to a one-line baseline.** Pocket
   selection has measurable signal; the ordering within the pocket does not, on
   the data available. Worse, on the reachable subset of the benchmark a ruler
   that scores purely by distance to the drug (Spearman +0.171) and one that
   counts contacting atoms (+0.202) both beat the full score (−0.040). At
   n = 34 nothing is significant, the baselines included — the fair statement is
   that **nothing tested shows a reliable relationship, and the simplest
   baseline does at least as well as everything built on top of it**. No
   constant was changed in response. See `experiments/EXP-002` and
   `experiments/EXP-007`. **[verified]**
4. **No folding-stability term.** `viability.py` catches dead-by-no-catalysis
   at four positions and is blind to dead-by-not-folding anywhere.
5. **8 Å hard cutoff.** Second-shell and allosteric resistance sites beyond the
   pocket cannot be scored. Most of the strongest measured hits in the
   benchmark fall outside it.
6. **Direction-blind property term.** Volume and hydropathy changes are
   absolute magnitudes.
7. **Three targets, two of them human kinases.** EGFR, ABL1 and RpoB run
   through the same code with the same constants, and RpoB is deliberately far
   from the other two — a bacterial RNA polymerase, a non-kinase, a
   non-eukaryote, a non-ATP-competitive drug. That is enough to show the
   pipeline is not EGFR-specific. It is not enough to characterise it: three
   targets and five drugs is a demonstration, not a survey.
8. **No hydrogen-bond or electrostatic term.** The score reads buried surface
   area and physicochemical difference; a directional polar contact lost by
   mutation is invisible to it. RpoB S450L is the demonstrated cost (§3).
9. **Structure quality is assumed, not assessed.** Nothing in the code looks at
   resolution, B-factors or occupancy. At 3.8 Å, RpoB H445 is modelled with its
   side chain pointing away from rifampicin and is scored as a weak contact on
   that basis; six of its seven catalogue variants are missed (§1.2). The
   method cannot currently tell "this residue does not touch the drug" from
   "this residue's side chain is poorly resolved".

---

## 5. Reproducibility

Python 3.13, virtual environment at `.mutenv`, run as
`.mutenv/Scripts/python.exe` from the project root. Pinned: streamlit 1.66.1,
plotly 7.1.0, pandas 3.1.0, biopython 1.88, requests 2.34.2, numpy 2.5.4,
kaleido (static image export). There is no matplotlib and no scipy; Spearman's
rho is implemented by hand in `analysis/benchmark.py`.

All structures and sequences are cached under `data/` after first download, so
runs are offline and deterministic. Sixteen check scripts under `scripts/`
assert the invariants; `scripts/snapshot.py` freezes the full ranking with the
constants in force, and `--diff` between two snapshots is how a change is shown
to have altered nothing it should not have (adding RpoB changed 0 rows across
all four pre-existing target/drug pairs).

Two of the checks guard documents rather than code.
`scripts/check_equation.py` re-derives the published score equation from the
printed constants alone — importing nothing from `analysis/scoring.py` — and
asserts it reproduces the real scorer across all five target/drug pairs: **1,596
substitutions, 0 mismatches, largest gap 0.00084** (the code rounds to three
decimals). Its pair list is derived from `targets.py`, so a new target is
covered without editing the check. `scripts/check_rpob.py`
asserts the numbering offset, the pocket, and the WHO recall figures quoted in
§3a. If a constant is changed and a document is not, a check fails.
`scripts/make_figures.py` rebuilds every figure in `docs/figures/` from the live
pipeline, so no figure is hand-drawn or stale.

---

## 6. References

Every published claim this project tests itself against, with the paper whose
abstract was checked for it. Found via PubMed.

**EGFR resistance — the known-answer scorecard in `scripts/check_scoring.py`**

1. Kobayashi S, Boggon TJ, Dayaram T, et al. "EGFR mutation and resistance of
   non-small-cell lung cancer to gefitinib." *N Engl J Med* 352(8):786–92, 2005.
   [doi:10.1056/NEJMoa044238](https://doi.org/10.1056/NEJMoa044238) · PMID 15728811
   — T790M confers gefitinib resistance.

2. Pao W, Miller VA, Politi KA, et al. "Acquired resistance of lung
   adenocarcinomas to gefitinib or erlotinib is associated with a second
   mutation in the EGFR kinase domain." *PLoS Med* 2(3):e73, 2005.
   [doi:10.1371/journal.pmed.0020073](https://doi.org/10.1371/journal.pmed.0020073) · PMID 15737014
   — T790M against **erlotinib** as well as gefitinib. Reference 1 is a
   gefitinib case report and does not cover the erlotinib claim.

3. Cross DAE, Ashton SE, Ghiorghiu S, et al. "AZD9291, an irreversible EGFR
   TKI, overcomes T790M-mediated resistance to EGFR inhibitors in lung cancer."
   *Cancer Discov* 4(9):1046–61, 2014.
   [doi:10.1158/2159-8290.CD-14-0337](https://doi.org/10.1158/2159-8290.CD-14-0337) · PMID 24893891
   — osimertinib (AZD9291) inhibits T790M. This is the source for the one row
   in the scorecard where the same substitution has **opposite** outcomes
   against different drugs, which is the behaviour per-drug scoring exists for.

4. Thress KS, Paweletz CP, Felip E, et al. "Acquired EGFR C797S mutation
   mediates resistance to AZD9291 in non-small cell lung cancer harboring EGFR
   T790M." *Nat Med* 21(6):560–2, 2015.
   [doi:10.1038/nm.3854](https://doi.org/10.1038/nm.3854) · PMID 25939061
   — C797S confers osimertinib resistance.

5. Yang Z, Yang N, Ou Q, et al. "Investigating Novel Resistance Mechanisms to
   Third-Generation EGFR Tyrosine Kinase Inhibitor Osimertinib in Non-Small
   Cell Lung Cancer Patients." *Clin Cancer Res* 24(13):3097–3107, 2018.
   [doi:10.1158/1078-0432.CCR-17-2310](https://doi.org/10.1158/1078-0432.CCR-17-2310) · PMID 29506987
   — L718, L792 and G796/C797 as osimertinib-resistance **positions**; L718Q
   individually, as conferring the greatest resistance. Note the scope limit
   recorded in `check_tolerance.py`: the abstract names residue groups, so
   L718M, L792H, L792F, G796S and G796R are verified at the position level
   only.

**ABL1 / imatinib — the reference set in `scripts/check_abl1.py`**

6. Soverini S, Abruzzese E, Bocchia M, et al. "Next-generation sequencing for
   BCR-ABL1 kinase domain mutation testing in patients with chronic myeloid
   leukemia: a position paper." *J Hematol Oncol* 12:131, 2019.
   [doi:10.1186/s13045-019-0815-5](https://doi.org/10.1186/s13045-019-0815-5) · PMID 31801582 · PMC6894351
   — Table 1, row 1: 89 mutations poorly sensitive to imatinib, compiled from
   published studies 2001–2018. Also the source for the **isoform 1a**
   numbering convention ("amino acids 235 through 498 of the ABL1 1a protein
   isoform").

7. Soverini S, Hochhaus A, Nicolini FE, et al. "BCR-ABL kinase domain mutation
   analysis in chronic myeloid leukemia patients treated with tyrosine kinase
   inhibitors: recommendations from an expert panel on behalf of European
   LeukemiaNet." *Blood* 118(5):1208–15, 2011.
   [doi:10.1182/blood-2010-12-326405](https://doi.org/10.1182/blood-2010-12-326405) · PMID 21562040
   — the canonical ELN recommendations. **Not used**: paywalled, not in PMC,
   and both the publisher and ScienceDirect refuse automated access, so its
   table could not be read. Reference 6 supplied the equivalent table.

**RpoB / rifampicin — the reference set in `scripts/check_rpob.py`**

8. Walker TM, Miotto P, Köser CU, et al. "The 2021 WHO catalogue of
   Mycobacterium tuberculosis complex mutations associated with drug
   resistance: a genotypic analysis." *Lancet Microbe* 3(4):e265–e273, 2022.
   [doi:10.1016/S2666-5247(21)00301-3](https://doi.org/10.1016/S2666-5247(21)00301-3) · PMID 35373160 · PMC7612554
   — 38,215 isolates with paired whole-genome sequencing and phenotypic drug
   susceptibility testing, from 45 countries. 15,667 mutation–drug associations
   were computed for 13,211 unique mutations; **1,149 (7.3%) were graded
   associated with resistance and 107 (0.7%) consistent with susceptibility**. The 25 high-confidence rifampicin mutations in
   `check_rpob.py` are from this catalogue, in H37Rv numbering. The 107
   susceptible-graded mutations are the **negative class this project has never
   had** and has not yet used (§3a). **[verified]**

9. Pei S, Song Z, Yang W, et al. "The catalogue of Mycobacterium tuberculosis
   mutations associated with drug resistance to 12 drugs in China from a
   nationwide survey: a genomic analysis." *Lancet Microbe* 5(11):100899, 2024.
   [doi:10.1016/S2666-5247(24)00131-9](https://doi.org/10.1016/S2666-5247(24)00131-9) · PMID 39353459 · PMC11543636
   — 9,071 isolates analysed from 70 counties across 31 Chinese provinces, with
   mutations graded on the same five-group scheme. **Not used, recorded as the
   obvious second dataset**: it grades mutations independently of reference 8,
   so agreement between the two is a check on the reference set rather than on
   this method. 33 of 34 of its group-1 mutations also appear in groups 1 or 2
   of the WHO catalogue. **[verified]**

10. Lin W, Mandal S, Degen D, et al. "Structural Basis of Mycobacterium
   tuberculosis Transcription and Transcription Inhibition." *Mol Cell*
   66(2):169–179.e8, 2017.
   [doi:10.1016/j.molcel.2017.03.001](https://doi.org/10.1016/j.molcel.2017.03.001) · PMID 28392175 · PMC5438085
   — PDB 5UHC and the rest of the series. The abstract gives the resolution
   range as **3.8–4.4 Å**, which is the source of the resolution caveat in §1.2,
   and establishes that rifampicin works by **steric occlusion** blocking
   extension of the RNA rather than by competing at the catalytic site — a
   mechanism of exactly the contact-disrupting kind §3a says this method can
   reach. **[verified]**

**Structures**

11. Nagar B, Bornmann WG, Pellicena P, et al. "Crystal structures of the kinase
   domain of c-Abl in complex with the small molecule inhibitors PD173955 and
   imatinib (STI-571)." *Cancer Res* 62(15):4236–43, 2002. — PDB 1IEP.
   *(Citation recorded from the structure's deposition; not independently
   verified against the paper.)*

**Scales and methods**

12. Tien MZ, Meyer AG, Sydykova DK, et al. "Maximum allowed solvent
   accessibilites of residues in proteins." *PLoS ONE* 8(11):e80635, 2013. —
   the per-residue maximum accessible surface areas in `analysis/burial.py`
   (theoretical values). *(Citation recorded as the standard source for these
   values; not independently verified against the paper.)*

Kyte–Doolittle hydropathy, Zamyatnin side-chain volumes and NCBI translation
table 1 are cited inline in `analysis/property_change.py` and
`analysis/reachability.py`.

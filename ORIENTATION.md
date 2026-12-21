# APOLLO — orientation

A map of the codebase, written by me (Kiran) after reading it, with answers
filled in. My own description of each module is kept as I wrote it; the
**A:** blocks are the answers to the questions I left, and Appendix A has the
actual equations.

## The read path

| File | Lines | The one question it answers |
|---|---|---|
| `analysis/targets.py` | 43 | What are EGFR, erlotinib, 1M17? Just a data table — start here, it's easy. |
| `analysis/structure.py` | 163 | How do we load a protein structure and trust its residue numbering? |
| `analysis/contacts.py` | 65 | Which residues actually touch the drug? |
| `analysis/features.py` | 110 | How different are two amino acids? (`WEIGHTS` on line 38 is the thing the research doc attacks) |
| `analysis/scoring.py` | 256 | How do those combine into one risk number? |
| `analysis/reachability.py` + `viability.py` | 243 | Can DNA even reach this mutation, and is the mutant protein alive? |

Then `service.py` (418 lines) is just plumbing — it calls the above and shapes
the output for the screen. Everything in `ui/` is presentation; you can ignore
it entirely while learning the science.

Read them with `scripts/check_*.py` open alongside. Each check script is a
worked example of its module with real printed numbers — `check_features.py`
will show you what L→R actually scores and why.

---

## The modules

### targets.py

it has all the data about the target and the drug. like the target protein, the
uniprot and the pdb id. so it can fetch its structure and sequence. question is
do we fetch both the pdb and uniprot for all the targets and drug.

**A: they sit at different levels. One UniProt per _target_, one PDB per _drug_.**

- `uniprot` and `transcript` are properties of the **target**. EGFR has exactly
  one: P00533 and ENST00000275493. They describe the protein, which does not
  change when you switch drug.
- `pdb` and `ligand` are properties of the **drug**, because a PDB entry is a
  structure of a *complex* — this drug sitting in this protein. Erlotinib in
  EGFR is 1M17; gefitinib in EGFR is 4WKQ. Same protein, different crystals.

So EGFR today costs 1 UniProt fetch + 1 transcript fetch + 3 PDB fetches. Add a
fourth EGFR drug and you add one PDB, nothing else. Add BCR-ABL and you add a
whole new UniProt + transcript + one PDB per drug.

`covalent_residue` is also per-drug: only osimertinib has one (797).

---

### structure.py

a pdb strcutre and uniprot can number the same protien differently. a specific
amino acid in the chain can be one number and anohter number between the uniprot
and the pdb. so we find the difference and get a number so when we compute we
compute by aligning this gap or keeping this in condiseraiton. my question would
be why do we need both the uniprot and the pdb. where is the each one used if
both of them. my guess would be pdf for 3d sturcure and uniprot for aa seq info.
but dosent the pdb also have aa seq info.

**A: your guess is right, and the reason the PDB's own sequence isn't enough is
that it is partial, sometimes mutated, and numbered however the depositor felt.**

The PDB does carry sequence. But:

1. **It's a fragment.** 6JXT is EGFR residues 696–1022. The real protein is
   1210 residues. If you asked the PDB "what is residue 1100?", there is no
   answer. UniProt defines the full coordinate system.
2. **Crystals are often engineered.** Constructs carry stabilising mutations.
   `check_numbering` exists precisely to catch this — it reports mismatches in
   the form `E866A`, meaning UniProt has E at 866 and the crystal has A.
3. **Residues go missing.** Disordered loops don't diffract, so they are simply
   absent from the model even though they exist in the protein. `residue_at`
   returns `None` for those.
4. **Numbering is arbitrary.** 1M17 counts from the mature protein after the
   signal peptide is cut, which runs 24 lower than UniProt.

So the division of labour is exactly as you guessed:

- **UniProt = the ruler.** It is the authoritative sequence, and every number
  this project reports is a UniProt number. `find_offset` literally slides the
  structure against the UniProt string and keeps the shift where the most
  residues agree; `check_numbering` then audits every residue at that shift.
- **PDB = the geometry.** It is the only source of 3D coordinates, and the only
  place the drug exists at all.

**There is a third sequence you should know about:** the Ensembl CDS
(`reachability.py`). UniProt gives amino acids; the CDS gives the DNA codons
behind them. All three must agree, and the code refuses to proceed if they
don't — `fetch_cds` rejects a transcript unless it translates to exactly the
1210-residue P00533.

---

### contacts.py

so this computes the contact area between the drug and the target. so basically
the binding pocket of the target to the drug. since there is not a defined length
which means the contact area. we have it at 4 to 4.5 A. its more of a parameter
then a textbook defined length. now that i think about it. how do we compute this
contact stuff. where does the data come form. like how far off from the target is
the drug suspeneded in space. we compute how far off they are to find the binding
by the cutoof number but the inital data of how far off data betwen the drug and
the target are, where do we get it form. is it uniprot or pdb or am i missing sth
here. so question is where we get distance form drug data. form which data we
compute how many atoms are in contact.

**A: from the PDB file, and it is measured, not computed. This is the best
question in this document.**

The drug is not "suspended in space" by any calculation of ours. A
crystallographer grew a crystal of EGFR with gefitinib bound in it, fired X-rays
at it, and solved where every atom physically sits. The mmCIF file we download
from RCSB contains, for every single atom in both the protein and the drug, an
explicit **(x, y, z) coordinate in angstroms**. That table is the `_atom_site`
block — which is why `fetch_structure` passes `must_contain="_atom_site"` as its
sanity check: no coordinate table, no usable file.

So the distance is just **Euclidean distance between two coordinate triples**:

```
d = sqrt((x1-x2)^2 + (y1-y2)^2 + (z1-z2)^2)
```

In the code that's the line `d = pa - la`. Biopython overloads subtraction on
`Atom` objects to return exactly that distance, which is why the comment says
`# Bio.PDB: atom - atom = distance`. Nothing is inferred; we are reading a
measurement someone else made.

Two details:

- **`NeighborSearch` is only a speed trick.** Comparing every protein atom to
  every drug atom would be ~2,600 × 30 = 78,000 comparisons. `NeighborSearch`
  bins the atoms into a 3D grid so "what lies within 4 Å of this point" is a
  cheap local lookup. Same answer, faster.
- **Atom count is counted, not estimated.** `atoms` is literally how many of that
  residue's heavy atoms fell inside the cutoff. Hydrogens are excluded
  throughout (`_heavy`) because X-ray crystallography usually cannot see them.

On your `4 to 4.5 Å`: correct, and the code is at the bottom of that range —
`CUTOFF = 4.0`. You're also right that it's a convention rather than a law.
Note that **two different distance numbers exist** and they are easy to confuse:
`CUTOFF = 4.0` decides *whether a residue is in the pocket at all*, while
`NEAR = 3.5` and `FAR = 8.0` in `scoring.py` decide *how much a residue counts*
once you have its distance. A residue at 6 Å is not a "contact" but still gets
partial weight.

---

### features.py

this check the swap of the protien. how different is the new amino acid swap form
the old one. its computed in three ways.
* side chain volume change
* water-affinity change
* charge change

all three are computed for the new aa swap. so do we compute this only for the
binding pocket or the whole protein. i assume this is the disruption part.

**A: the module knows nothing about position at all — and yes, this is the
disruption part, but only one factor of it.**

`substitution_features(ref, alt)` takes two letters and nothing else. There is
no position argument, no structure, no drug. It answers "how different is T from
M", which has the same answer at residue 790 as it does anywhere else. There are
only 20 × 20 = 400 possible answers in the whole universe of this function.

**Where it gets applied** is decided elsewhere: `scan_matrix` calls it only for
positions in `pocket_positions()` (the union of contact residues across the
drugs being scanned), so in practice it runs for ~15 positions × 19 substitutions.
But that's a choice made by the caller, not a property of this module.

**The naming trap — and a real problem in the code.** The word "disruption"
means two different things in this repo, and you will trip on it:

| Where | What it means | T790M vs gefitinib |
|---|---|---|
| `features.substitution_features()["disruption"]` | the property change **alone** | 0.394 |
| `scoring.py:244`, the ranked row, the CSV column | property change **× contact weight × anchor** | 0.315 |

The second one matches the axis docstring at the top of `scoring.py`
(`disruption = contact_weight × property_change × anchor_factor`), so
`features.py` is the odd one out — it is really computing *property change*, not
disruption. Nothing computes a wrong number, but a CSV column labelled
`disruption` holding a different quantity from the field of the same name in
`features.py` is a trap worth renaming away. **Candidate fix:** rename the
`features.py` output to `property_change` and leave `disruption` to mean the
composite. (Not done yet.)

---

### reachability.py

how vialbel is the amino acid change. the amino acid change can happen dofmr one
codon chagne two codon change and theree codon change. and one condone chagne are
more viabel then mutiple codneo chage in order 1 coddon > 2 codon > 3 codon. so
1 codon contributes greater number in the final scorign, less by 2 and even less
by 3. and i would think this is the reachability part.

**A: right idea, wrong unit — it's base changes _within_ one codon, not codon
changes. And "reachable" rather than "viable".**

A codon is a block of 3 DNA letters coding one amino acid. The mutation always
happens inside **one** codon; the question is **how many of that codon's 3
letters have to change** to spell a different amino acid.

```
T790M:  ACG -> ATG    1 base changed (C->T)        factor 1.0
C797S:  TGC -> AGC    1 base changed (T->A)        factor 1.0
```

DNA mutates one base at a time, so a swap needing two simultaneous changes is
rare and three is essentially nonexistent as a single event — hence
`REACH_FACTOR = {1: 1.0, 2: 0.2, 3: 0.02}`. Your ordering is exactly right.

Also worth keeping separate in your head: **reachable ≠ viable**. Reachability
is "can DNA get there" (this module). Viability is "is the protein still alive
when it arrives" (`viability.py`). They are multiplied together to form the
reachability *axis*, but they are different claims.

**The subtlety this module exists for:** the answer depends on the *actual
codon in the real gene*, not on the amino acid. Threonine has four codons
(ACT, ACC, ACA, ACG) and **only ACG reaches methionine in one step** — the other
three need two. EGFR position 790 happens to be ACG, which is a large part of
why T790M is the famous mutation and not a theoretical curiosity. If the code
took the best case across all four threonine codons it would call masses of
two-base changes "reachable" and the filter would quietly stop filtering. That
is why we fetch the real CDS instead of guessing.

---

### viability.py

this is the one i dont properly understand. but its essentally asking does the
mutataion prevent the protein form functioning properly.

**A: that's the right one-liner. Here is the whole of it.**

The logic is a trade-off that the research doc calls the **resistance–function
trade-off**: a mutation only counts as *drug resistance* if two things are true
at once.

1. The drug stops binding.
2. **The protein still works.**

Point 2 is the one the tool used to miss. A dead kinase is not a resistance
problem — the cancer cell that produces it has disabled the very enzyme it
depends on, so that cell dies and never becomes a clinical problem. But to the
scoring, a dead kinase looks *fantastic*: huge property change, drug can't bind,
top of the list. Before this module existed, erlotinib's top 8 was led by
**D855V, D855Y** and had **K745T** near the top. Those are not resistance
mutations; D855N and K745M are the constructs biologists deliberately use to
make EGFR dead.

So the module is a hand-written list of four positions where any substitution
kills catalysis, each carrying a ×0.1 penalty:

| Position | Motif | Why it's fatal |
|---|---|---|
| K745 | β3 lysine | positions the ATP phosphates for transfer |
| E762 | αC glutamate | salt bridge to K745; defines the active conformation |
| D837 | HRD aspartate | the catalytic base |
| D855 | DFG aspartate | chelates the Mg²⁺ ion ATP needs |

**The trap, and the reason this is a curated list rather than "all conserved
motifs":** the glycine-rich loop (G719, G721, G724) is deliberately **excluded**.
G719S / G719A / G719C are famous *activating* EGFR mutations found in patients.
Damaging to catalysis is not the same thing as non-viable, and a careless
sweep of "all the conserved motifs" would bury real mutations. Only the four
classic catalytic residues are listed.

**Where it is weak, and it matters:** four hand-picked positions is a crude
stand-in for a continuous per-residue score. It catches dead-by-no-catalysis and
is blind to dead-by-not-folding. The research doc's #1 recommendation is to
replace it with a protein-language-model or ΔΔG term that scores every residue.

Two notes on honesty here. D837 and E762 are not drug contacts in any of the
three structures, so they never actually appear in output — they are listed to
state intent. And the ×0.1 is heavy enough that a discounted substitution can
*never* reach the flagged band (the highest any reaches is 0.035 against a 0.15
threshold), which is why the UI reports them as a count in the dark bar rather
than as rows. The research doc's §8 calls that out as hand-tuned, and it is
right: calibration against real data would make it principled.

---

### scoring.py

this takes all the inital factors of disructipiton and dreachibitlit and comptues
the final scoring. or does it do more then that for the final scoring.

**A: it does three more things, and they are where most of the real judgement
lives.**

1. **`contact_weight()` — turns geometry into a 0–1 number.** `contacts.py` gives
   raw measurements (3.38 Å, 2 atoms, side chain). This converts them into "how
   much does this residue matter to this drug". Full weight at ≤3.5 Å, fading
   linearly to zero at 8 Å, scaled down by how few atoms touch, and cut to 30% if
   only the backbone is in contact (because a missense mutation swaps the *side
   chain* and leaves the backbone where it was).
2. **The covalent branch.** This is a fork in the road, not a multiplier. If the
   mutation hits the residue the drug is chemically bonded to, the geometry is
   thrown away entirely and the score starts at 0.6. See Appendix A.
3. **The labels.** `> 0.30` broken, `0.15–0.30` weakened, `< 0.15` holds, plus
   the glyphs (`✕ ∼ ·`) so the output never depends on colour alone.

What it *doesn't* do: it never sees codons or catalytic motifs. Both arrive
pre-multiplied as one `factor` from `service._matrix_for`. That's deliberate —
it keeps this module testable without a network connection.

---

### tolerance.py

this is the alphamissense fetching. this was for whether the protien mutates and
breaks. but it provides only that mutataion is pathogenic. not the info about
whether the protien breaks or retaisn its and still pathogenic. we tried this and
it failed miserably. so we dropped it. its just thrre as a historic peice to
remind what failed.

**A: substance is right. Sharpening the wording, because this is the most
credible thing in the repo and worth being able to state precisely.**

AlphaMissense predicts whether a substitution is **pathogenic** — whether it
causes disease. That is not the same question as either of ours:

- It is **not** "does the protein still fold and function", which is what
  `viability.py` needs.
- It is **not** "does the drug stop binding", which is what `scoring.py` needs.

Worse, the two notions actively conflict here. A resistance mutation is
pathogenic *and* keeps the protein working — in fact it makes the cancer cell
fitter. So "pathogenic" lumps together exactly the cases we need to separate.

And it failed on measurement, not just on theory: AlphaMissense calls **402 of
418** pocket substitutions damaging. A score that says yes to 96% of candidates
cannot rank them. `viability.py` names 4 positions. That contrast is the whole
argument for the curated list.

It stays in the repo for two reasons, and your "historic piece" is one of them:

1. A documented negative result is worth more than a silently dropped idea.
2. It **is** still displayed — as per-position context in the UI, so a user can
   see the population-level evidence for a position. It is never multiplied into
   a score.

One correction to make out loud: the bottom heatmap is **not** AlphaMissense.
It is coloured by our own combined risk. Colouring it by tolerance inverted the
reading, so that was changed.

---

### explain.py

this is the plain langague explaiantion off thats used in the ranking part where
it kinda says where and how it was computed. this is rule based. three is defined
language sturcurre for how it is said.

**A: correct, with one thing worth adding.** It is template-based, no model
involved: `describe_cell` assembles a sentence from the measured fields
(distance, atom count, which part touches, volume change, codon distance), and
`summarise_ranking` writes the one-line summary for the dark bar.

The thing worth adding: **this module is the reason the project can claim to be
interpretable at all.** Every clause in the output traces to a specific measured
number. That constraint is what forced the recent `volume_change` bug fix —
`describe_cell` was reading a field `vulnerability()` never passed it, so the
"adds N cubic angstroms" clause had never once fired in the tool's life. A
template engine fails *silently*, which is why `check_ranking.py` now asserts
that every row has a non-empty reason.

---

### service.py

so we have the scripts that do their own function. this python script/file takes
all these and puts them all together inot one fucntioning app.

**A: exactly right.** Three things to know about it:

- `triage(target, drug)` is the single entry point the page calls. Everything
  else in the file supports it.
- It owns the **seam** where drug-independent factors enter: the `reach_for`
  closure, where codon distance and viability are multiplied together. That is
  the one place to look when adding a new per-mutation term.
- It **flattens** evidence onto each row before dropping the heavy dicts, which
  is what makes the CSV export possible. An earlier version threw that evidence
  away as soon as the sentence had been written, so distance and contact part
  were gone before export could see them.

It holds no science. If a number looks wrong, it came from somewhere else.

---

## Appendix A — the actual math

Every constant is hand-set from structural reasoning. **None is fitted to data**,
because there is no validation set yet. That is the single biggest open problem.

### The whole chain

```
risk = disruption × reachability

disruption   = contact_weight × property_change × anchor_factor     (per drug)
reachability = codon_factor × viability_factor                      (per protein)
```

Either axis near zero sends risk to zero. That is the design: a mutation that
would destroy the drug but needs three base changes, or that leaves a dead
kinase, is not a route anyone will meet.

### Stage 1 — contact_weight (`scoring.py`)

```
NEAR = 3.5    FAR = 8.0    BACKBONE_FACTOR = 0.3
ATOM_FLOOR = 0.6    ATOM_STEP = 0.1

if   dist <= 3.5:  w = 1.0
elif dist >= 8.0:  return 0.0
else:              w = (8.0 - dist) / (8.0 - 3.5)

if part == "backbone":  w *= 0.3
w *= min(1.0, 0.6 + 0.1 × atoms)      # saturates at 4 atoms
```

### Stage 2 — property_change (`features.py`, called `disruption` there)

```
norm_volume     = |VOLUME[alt]     - VOLUME[ref]|     / 167.7    # W - G
norm_hydropathy = |HYDROPATHY[alt] - HYDROPATHY[ref]| / 9.0      # I - R
norm_charge     = |CHARGE[alt]     - CHARGE[ref]|     / 2        # D -> K

raw = 0.5 × norm_volume + 0.3 × norm_hydropathy + 0.2 × norm_charge

property_change = raw / 0.5745
```

The `0.5745` divisor is the raw score of G→W, the most disruptive swap that
exists. No swap maxes all three scales at once, so dividing by the *actual*
maximum makes the output span a true 0–1.

**This is the block the research doc attacks, and it is right.** Although volume
carries the larger weight (0.5 vs 0.3), hydropathy dominates in practice,
because the normalisers differ wildly in how often they're approached. For L→R:

```
volume:     |173.4 - 166.7| / 167.7 = 0.040  ->  × 0.5 = 0.020
hydropathy: |-4.5 - 3.8|    / 9.0   = 0.922  ->  × 0.3 = 0.277   <- 70% of the total
charge:     |1 - 0|         / 2     = 0.500  ->  × 0.2 = 0.100
                                        raw  =         0.397
                            property_change  = 0.397 / 0.5745 = 0.69
```

Leucine and arginine are nearly the same size, so the volume term contributes
almost nothing, while the greasiness swing is almost the largest possible. This
is why →R substitutions crowd the top of every non-covalent ranking and why
T790M sits mid-list. **Fixing this is the highest-value change available.**

### Stage 3 — the fork (`scoring.py`)

Two branches, not a formula with a switch:

```
# ordinary case
anchor = 0.5 if the drug is covalent else 1.0        # ANCHOR_FACTOR
score  = contact_weight × property_change × anchor

# the mutation hits the covalently bonded residue (C797 for osimertinib)
score  = 0.6 + 0.4 × property_change                 # COVALENT_BASE = 0.6
         # contact_weight and anchor are discarded entirely
```

The 0.6 floor exists so that losing the bonded cysteine always scores high, but
the `+ 0.4 ×` tail keeps the 19 substitutions at that position from all tying.

`ANCHOR_FACTOR = 0.5` halves *every other* pocket residue when the drug is
covalent, on the reasoning that a drug held by a chemical bond depends less on
any single contact. **The research doc flags this as unsafe to generalise:**
right for EGFR/osimertinib and BTK/ibrutinib, backwards for KRAS G12C, where
resistance lives in second-shell residues (Y96D, H95x, R68S) that this rule
would suppress. Not a bug today; a bug the day a second covalent drug is added.

### Stage 4 — reachability

```
codon_factor     = {1: 1.0, 2: 0.2, 3: 0.02}[base changes needed]
viability_factor = 0.1 if position in {745, 762, 837, 855} else 1.0

reachability = codon_factor × viability_factor
```

### Stage 5 — labels

```
risk >  0.30          ->  broken     ✕
0.15 <= risk <= 0.30  ->  weakened   ∼
risk <  0.15          ->  holds      ·
```

### Two worked examples, end to end

**T790M vs gefitinib** — the gatekeeper mutation, non-covalent drug:

```
measured:  dist 3.38 A, 2 atoms, side chain, codon ACG

contact_weight  = 1.0            (3.38 <= 3.5)
                × 0.8            (min(1, 0.6 + 0.1×2))
                = 0.80

property_change = 0.394          (T->M: volume 0.279, hydropathy 0.289, charge 0)
anchor          = 1.0            (gefitinib is not covalent)

disruption      = 0.80 × 0.394 × 1.0  = 0.315

codon_factor    = 1.0            (ACG -> ATG, one base)
viability       = 1.0            (790 is not catalytic)
reachability    = 1.0

risk            = 0.315          ->  BROKEN,  rank 32 of 51 flagged
```

**C797S vs osimertinib** — the covalent branch:

```
measured:  dist 1.80 A, 3 atoms, both, codon TGC

contact_weight  —  computed, then DISCARDED (covalent direct hit)

property_change = 0.293          (C->S: volume 0.116, hydropathy 0.367, charge 0)

score           = 0.6 + 0.4 × 0.293  = 0.717

codon_factor    = 1.0            (TGC -> AGC, one base)
viability       = 1.0
reachability    = 1.0

risk            = 0.717          ->  BROKEN,  rank 6
```

Note what the second example shows: C797S scores high **because of the covalent
rule**, not because the physicochemical term worked. C→S is a mild swap (0.293).
Osimertinib's ranking looks correct for a structural reason that is hard-coded,
which is worth remembering before claiming the scoring is validated.

---

## Appendix B — open problems, in the order I'd tackle them

1. **No validation set.** Nothing here has been scored against measured data, so
   "is this good?" currently has no answer. A deep mutational scan of the EGFR
   kinase domain under osimertinib (~17,000 measured variants, 2025) is the
   obvious target. Metric should be precision@k and Spearman, not AUROC — true
   resistance mutations are a tiny minority.
2. **The hydropathy imbalance** (Appendix A, stage 2). Highest-value code change.
   A burial / solvent-accessibility term would stop scoring a surface L→R like a
   buried one.
3. **`disruption` means two things** (see features.py above). Rename.
4. **`viability.py` is four hand-picked positions.** Replace with a continuous
   per-residue score eventually; keep the catalytic list as a hard floor.
5. **`ANCHOR_FACTOR` is not safe to generalise** (stage 3). Make it per-drug-family
   before adding a second covalent drug.
6. **Reachability is flat per step.** Transition/transversion bias and COSMIC SBS
   mutational signatures would make it context-aware — the research doc notes
   almost no tool lets you say "this is a smoker's lung tumour, reweight
   accordingly". Genuine niche.
7. **Thresholds are hand-set.** 0.15 and 0.30 are judgement calls. Calibration
   against (1) would make them mean something.

**The limit to state out loud:** this scores on-target point mutations only. It
cannot see gene amplification, bypass-pathway activation, or lineage plasticity.
In the FLAURA trial, MET amplification caused more osimertinib resistance (16%)
than C797S did (6%) — so the single largest resistance route in the tool's own
flagship case is invisible to it.

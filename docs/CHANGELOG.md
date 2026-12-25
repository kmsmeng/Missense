# Changelog

Every change that affects a score, newest first. Entries that changed no score
are marked *(no score change)*. Each points at its experiment entry and
snapshots.

Format: date — what changed — measured effect — reference.

---

## 2026-12-25 — Documentation brought in line with the third target *(no score change)*

Code was finished first; the documents lagged, and `METHODS.md` was the worst of
them — it still said *"Single target. Everything is EGFR."*

- `METHODS.md` §1.1 now lists all three targets with their coding sequences, and
  documents the RpoB `ALT_INIT` start-codon offset and the `NNN` padding it
  produces. §1.2 lists all five structures and states the 3.8 Å caveat where it
  belongs. New §1.3a covers literature numbering and the three rulers.
- §2.5 records that the non-kinase abstention has now **fired on a real target**
  (0 of 323 RpoB substitutions discounted), which is a different claim from
  having designed it to abstain.
- §3 adds the AlphaMissense human-only abstention and the **missing
  hydrogen-bond term**, with S450L as the measured cost.
- §3a adds the RpoB row to the scope table, and states plainly that it is
  evidence about *scope*, not evidence that the scoring works.
- §4 limitation 3 now carries the EXP-007 baseline numbers instead of only
  pointing at EXP-002; limitation 7 is rewritten from "single target"; new
  limitations 8 (no hydrogen-bond term) and 9 (structure quality not assessed).
- §6 adds the WHO catalogue, the China-wide catalogue, and the 5UHC structure
  paper. The second of those was initially written up as "the second edition of
  the WHO catalogue" and is not — it is an independent nationwide survey. Caught
  by checking it against PubMed rather than from memory.
- Project-root `README.md`: three targets, the real module list, all 16 check
  scripts, and a Limits section that leads with the baseline result.

**`scripts/check_equation.py` had stopped covering the newest target.** Its pair
list was written by hand and still named four pairs, so RpoB was never compared
against the documented equation. The list is now derived from `targets.py`. The
equation holds on RpoB too: **1,596 substitutions, 0 mismatches, largest gap
0.00084** (was 1,273 across four pairs).

All 16 checks pass. No constant was touched, so no snapshot was taken.

---

## 2026-12-25 — Third target: M. tuberculosis RpoB / rifampicin

The first target that is neither human nor a kinase.

**Why it was chosen:** EXP-006 showed imatinib resistance is mostly
conformational, which a contact model cannot see. Rifampicin is the opposite -
it sits in a pocket on RpoB and its resistance mutations line that pocket. If
the method is right about anything it should be right here, so the direction of
the result was predicted before running it.

**Numbering was the trap, and it has three rulers.** The same residue is S531L
(E. coli), **S450L (H37Rv, what every TB lab says)** and S456L (UniProt, what we
compute in). UniProt starts six residues earlier because the gene has an
alternative start codon. Verified at +6 against eight literature positions.
UniProt stays our internal ruler; every ranked row and CSV row now also carries
the H37Rv name.

**Result, against the 2021 WHO catalogue:**

| | RpoB / rifampicin | ABL1 / imatinib |
|---|---|---|
| inside the contact zone | **22 of 25 (88%)** | 13 of 89 (15%) |
| flagged | 13 (0.52) | 4 (0.04) |
| flagged among those scored | **0.59** | 0.31 |

**Two real failures, both informative:**

- **H445** - six of seven catalogue variants missed. It buries only 3.5 A2 at
  3.42 A, so its side chain is modelled pointing away from the drug. At 3.8 A
  resolution that is the least certain thing in the structure. First time a
  structure's quality has visibly changed our answer.
- **S450L** - flagged, but rank 26, for the mutation behind ~70% of clinical
  rifampicin resistance. It is the closest residue in the pocket (2.43 A) and
  buries just 12.2 A2 because serine is tiny. **S450 makes a hydrogen bond to
  rifampicin and we have no hydrogen-bond term at all.** The clearest case yet
  for adding one.

**Two features correctly went quiet**, both for the first time: the viability
filter found no kinase motifs and discounted nothing, and AlphaMissense (human
proteome only) now abstains instead of raising.

**This is not evidence the scoring works** - only that the method's scope fits
this target. No baseline has been run here. The catalogue's 107 mutations graded
*consistent with susceptibility* are a negative class, the thing ABL1 lacked,
and using them is the most valuable unused dataset we have.

**Measured effect on existing targets: none.** 0 rows changed across all four
previous pairs.

-> `experiments/EXP-008-third-target-rpob.md`,
snapshot `snapshots/2026-12-25-third-target-rpob`

## 2026-12-21 — Distance baseline added to the benchmark *(no score change)*

The benchmark had been comparing each new version of the score against the
previous version of the score. It never asked whether the score beats the
simplest possible alternative: **how close is the residue to the drug?** A
ruler, with no chemistry and nothing to tune.

`analysis/benchmark.py` now reports two baselines before our own numbers —
`distance` and the `atoms` count retired in EXP-005 — plus a one-line verdict.

**The result is negative:**

```
  population              n  distance   atoms  |  property  disruption    risk
  all                    40    +0.111  +0.078  |    +0.066      +0.144  +0.053
  reachable (1 nt)       34    +0.171  +0.202  |    -0.068      +0.000  -0.040
```

On the reachable row — the only variants DNA can actually produce in one step,
so the only ones a patient can present — **both baselines beat everything we
built.** Distance +0.171 and the retired atom count +0.202, against disruption
+0.000 and risk −0.040.

Stated carefully: at n = 34 nothing here is significant, distance included. The
honest wording is *no measure tested shows a reliable relationship with the
experiment, and the simplest baseline does at least as well as the elaborate
score.*

**Why six experiments missed it.** Each asked "is this better than what we had?"
and several times it was — EXP-005 moved disruption +0.128 → +0.144 and raised
flagged precision 0.70 → 0.80. None asked "is this better than nothing?" A
benchmark that only compares you to your previous self reports progress forever.

**Not overturned:** pocket selection (75% vs 58%), catalytic-residue detection
(EXP-004, checked against 15 kinases, not against this benchmark), and the ABL1
scope finding (EXP-006). Separate claims, separate evidence.

**No constant was changed in response.** Tuning until the comparison looks
better is the exact failure this baseline exists to catch.

→ `experiments/EXP-007-distance-baseline.md`

## 2026-12-21 — Scope statement shown in the app *(no score change)*

EXP-006 established that APOLLO only sees mutations that contact the drug. That
was written in `METHODS.md` §3a and nowhere a user would look. The app showed a
47-row list for ABL1/imatinib with no indication that 76 of 89 published
resistance mutations are invisible to it by construction.

New `scope` field on `service.triage()`, rendered by a new
`ui.ranking.scope_html()` directly beneath the ranked list:

> Only residues that touch the drug are scored, so a mutation that causes
> resistance without contacting it — by shifting the protein's shape, or
> through expression — cannot appear here at all. **Absence from this list is
> not evidence of safety.**

Placed under the list rather than in a help page because the dangerous reading
of this tool is the *absent row*: "not on the list" reads naturally as "probably
safe", and for a contact-based score it often means "invisible to this method".

**Two bugs found while doing it:**

- **The `limitation` text was never displayed.** `ui.heatmap.caption()` took it
  as a *truthiness flag* and rendered a hardcoded sentence of its own, so the
  text `service.triage()` composed reached no one — and the two had drifted, the
  hardcoded copy still describing the property term in words the service had
  stopped using. Fixed: `caption()` now renders what it is passed.
- **`check_page.py` was asserting the wrong thing.** It tested
  `'does not check ' in body`, which matched the hardcoded caption, so it would
  have passed with the service's text entirely absent. Now it compares against
  `html.escape(r["scope"])` and `html.escape(r["limitation"])` — the escaping
  matters, since `protein's` renders as `protein&#x27;s`.

**Also fixed:** `limitation` said "the four catalytic residues". That count is
per-target since EXP-004 — four for a textbook kinase, three for MEK1, zero for
a non-kinase — so it is now read from the scan. The claim about the property
term was also reworded from "scores any greasy-to-charged swap as severe" to
the accurate "scores a swap by how big the change is, not by which direction it
goes".

**Measured effect: none.** 0 rows changed across all four target/drug pairs.

→ snapshot `snapshots/2026-12-21-scope-statement`

## 2026-12-21 — Second target added: ABL1 / imatinib

The first target added since the tool was built, and therefore the first real
test of every generalisation claim in it. New `ABL1` entry in `targets.py`
(P00519, MANE `ENST00000318560`, 1IEP + STI, non-covalent) and a
`KNOWN_MISMATCHES` table. `scripts/snapshot.py` now snapshots every target, and
`diff()` compares whatever two snapshots share. New `scripts/check_abl1.py`.

**Measured effect on EGFR: none.** 0 rows changed, all three drugs.

**It worked on the first run.** 269/274 residues align, the five mismatches are
a cloning scar at 225–228 plus a non-contacting N336S, and **T315I ranks 4 of
399** with no tuning. All four catalytic residues were detected with no curated
entry for this target — the payoff from the motif work.

**Three things one target could not have shown:**

- **The viability filter mattered for the first time.** Three of the four
  catalytic residues are inside imatinib's pocket; in all three EGFR structures
  D837 and E762 are not drug contacts, so the filter had never reached a ranked
  row.
- **F382 reproduced the glycine-rich-loop trap independently.** The DFG
  phenylalanine heads the ranking and looks like something a "conserved motifs"
  filter should catch — but F382L is a reported clinical resistance mutation, so
  the position is viable and must not be filtered. The same judgement EXP-001
  made about G719, reached on different biology.
- **Recall against the published imatinib-insensitive spectrum is 0.04** — 4 of
  89 (Soverini et al. 2019, Table 1). Inside the pocket it is 4 of 13: T315I
  (rank 4), L370P (12), V289A (39), Y253H (40).

**The recall result is a finding, not a defect to tune away.** 76 of 89 are
outside the 4.0 Å contact set entirely, several at 9–17 Å — unscoreable, not
under-scored. Imatinib binds the DFG-out inactive conformation, and the dominant
resistance mechanism shifts the conformational equilibrium back toward the
active state, conferring resistance **without touching the drug**. No setting of
any constant here can reach that.

**EGFR flattered the method.** EGFR resistance is dominated by exactly what
APOLLO models — a gatekeeper blocking the drug sterically (T790M) and loss of a
covalent anchor (C797S). The second target establishes the real scope: APOLLO
prioritises substitutions that break a drug *by disrupting a contact it makes*,
and is blind to conformational, allosteric and expression mechanisms however its
constants are set. Narrower than "general tool against all drug resistance", and
honest.

→ `experiments/EXP-006-second-target-abl1.md`
→ snapshot `snapshots/2026-12-21-second-target`

## 2026-12-21 — Buried surface area replaces the atom-count proxy

The disruption axis gained real interface geometry. `contact_weight` now scales
on **buried surface area** — SASA(protein) − SASA(protein + drug) — instead of
counting heavy atoms inside a 4 Å sphere, and a new **exposure** term asks how
much solvent is left around the residue after the drug binds.

New `analysis/burial.py`. New constants `AREA_FULL` 40 Å², `AREA_FLOOR` 0.3,
`RSA_FREE` 0.30, `EXPOSURE_WEIGHT` 0.6. `ATOM_FLOOR`/`ATOM_STEP` kept, marked
superseded, as the fallback when no structure-derived area is available.
Exposure is deliberately **not** applied on the covalent branch.

Justified without the benchmark: the atom count measured how a side chain
happens to be oriented relative to an arbitrary sphere, not contact. In 1M17,
M793 has 6 atoms inside the cutoff and buries 13 Å²; L844 has 1 atom and buries
36 Å².

**Measured effect:**

- The spurious erlotinib head is gone. L788R / L792R / M793R left the top 8 —
  those residues bury 5.8 and 4.8 Å² against erlotinib. L718 (57.8 Å², the
  largest interface) took rank 1 in stage 1; L718Q reached rank 5, from 17
  before any of this work.
- **D800Y, a measured false positive (enrichment −6.58), fell from risk 0.365
  "broken" to 0.182 "weakened"** — predicted before the number was looked at,
  because D800 is the clearest rim residue in the pocket.
- Flagged precision **0.70 → 0.80** (n = 10 → 5); false positives 3 → 1.
- Rank correlation did **not** meaningfully move: `disruption` Spearman +0.128 →
  +0.144 at n = 40, which is noise. The ranking still has no measurable
  rank-order signal; what improved is which positions reach the head.
- Flagged counts: erlotinib 37 → 28, gefitinib 51 → 41, osimertinib 32 → 25.

**Not fixed:** L844R / L844P / L844Q now dominate the heads — the same shape of
problem as the old arginine dominance, moved to a better-justified position. The
cause is the direction-blind property term, which is the next change.

→ `experiments/EXP-005-buried-surface-area.md`
→ snapshots `snapshots/2026-12-21-burial-area` (stage 1),
  `snapshots/2026-12-21-burial-full` (stage 2)

## 2026-12-21 — Catalytic residues detected from sequence *(no score change)*

The viability filter's list of catalytically essential positions is no longer
hand-curated per target. `analysis/motifs.py` reads it off the protein's own
sequence and structures: HRD and DFG by motif, disambiguated by the near-fixed
spacing between them (exactly 20 residues in 14 of 15 kinases); the β3 lysine
anchored off the confirmed HRD; the αC glutamate, which has no motif, from its
salt bridge to that lysine.

`viability.ESSENTIAL` → `viability.CURATED`, demoted to a test fixture. New
`viability.resolve()`; `viability.factor()` now takes the resolved mapping.
New `scripts/check_motifs.py`.

**Measured effect on scores: none.** 0 rows changed, all three drugs —
detection reproduces the curation exactly on EGFR.

**What it buys:** a new protein kinase target no longer needs a biologist to
write a table entry first. 15 of 15 kinases correct, 44 of 45 residues, none
tuned against beyond EGFR.

**Two curated numbers it corrected:** we had SRC K295 (that is the *chicken* Src
numbering; human P12931 has `VAIK` at 295–298, so it is **K298**) and PDGFRA
D842 (the `DFG` is 836–838, so it is **D836**; D842 is DFG+6 in the activation
loop — the imatinib-resistance mutation, the opposite of catalytically
essential). Reading the sequence cannot inherit a numbering error from a paper.

**It abstains rather than guesses.** 6JXT is αC-out, so the K745–E762 salt
bridge is broken and E746 is the *nearest* glutamate; a nearest-neighbour rule
would have returned the wrong residue. Hard 4 Å threshold, abstain, poll every
structure — two of three vote, consensus E762. Albumin yields nothing.

**Limit:** this generalises to protein kinases, not to any protein. Elsewhere
the detector abstains and the viability axis is simply absent.

→ `experiments/EXP-004-motif-detected-viability.md`
→ snapshot `snapshots/2026-12-21-motif-detection`

## 2026-12-20 — Experimental benchmark added *(no score change)*

Built the first validation against measured data: Wang et al. 2025 deep
mutational scan of the EGFR kinase domain under osimertinib (GEO GSE305057).

New: `scripts/make_dms_reference.py`, `analysis/benchmark.py`,
`scripts/check_benchmark.py`, `scripts/snapshot.py`, and
`analysis/service.scores()` — a public accessor returning every scored
substitution rather than only the flagged ones, without which the ranking
cannot be measured.

**Measured effect on scores: none.** No constant or formula was touched.

**First measurement of the tool:**

- Pocket selection has signal: 75% of measured variants at pocket positions are
  resistant, against a 58% background (n = 40 / 468).
- The risk ranking has no measurable signal: Spearman ≈ 0 for `property_change`,
  `disruption` and `risk` alike, on both all variants and the
  single-nucleotide subset.
- Flagged precision 0.70 against an in-pocket base rate of 0.75 (n = 10).

→ `experiments/EXP-002-dms-benchmark.md`
→ snapshot `snapshots/2026-12-20-baseline`

## 2026-12-20 — Property reweighting evaluated and rejected *(no score change)*

Tested seven alternative property-term formulations plus an exhaustive weight
grid against the new benchmark. Best candidate reached Spearman +0.190 versus
the current +0.066, at volume 0.5 / hydropathy 0.5 / charge 0.0. The charge
term measured anti-correlated (−0.21 overall, −0.33 reachable).

**No change made.** At n = 40, p ≈ 0.24 and the grid was optimised on the same
points it was scored on. Fitting noise and reporting it as an improvement is
the failure mode this changelog exists to prevent.

→ `experiments/EXP-003-property-weight-reweighting.md`

## 2026-12-20 — `features.py` renamed to `property_change.py` *(no score change)*

Commit `a2cadce`. File-only rename plus import updates in `scoring.py`,
`check_features.py` and `check_scoring.py`. Resolves half of a naming collision
documented in `ORIENTATION.md`: "disruption" meant both the bare property
change and the composite `contact_weight × property_change × anchor`. **The
returned field is still named `disruption`**, so the collision survives inside
the module and in the CSV export column. Verified no behavioural change:
`WEIGHTS` and all returned field names are untouched.

## 2026-12-16 — Single-drug ranking replaces the mutation × drug matrix

Commit `71f6c66`. The matrix carried one global sort order,
`(-breaks, -worst_risk)`, which belonged to no individual drug: osimertinib's
own top threats are six C797 substitutions, but D855V and L718R sat at global
rows 3 and 5. Replaced with a per-drug ranked list sorted on that drug's own
risk, plus CSV export.

**Measured effect:** per-drug ranking now intentional rather than incidental.
Funnel counts changed because a single-drug scan covers only that drug's
pocket, not the three-drug union — osimertinib 15 residues / 285 substitutions
/ 32 flagged (8 broken); erlotinib 37 flagged; gefitinib 51 flagged.

Removed: `ui/matrix.py`, `scripts/check_matrix.py`, and the unreachable
`rank`, `scan`, `scan_all`, `heatmap`, `parse_mutation`, `rank_drugs`,
`scan_drug`, `verdicts`, `program_risk`.

## 2026-12-16 — Catalytic viability filter added

Commit `71f6c66`. New `analysis/viability.py`: ×0.1 at K745, E762, D837, D855.
`reachability` becomes `codon_factor × viability_factor`.

**Measured effect:** dead-kinase substitutions left the flagged heads of all
three rankings. D855V/Y/G and K745T removed from the tops; L718Q rose 17→11,
20→15, 18→14; broken counts fell 41→28, 48→36, 10→8.

Since confirmed experimentally (2026-12-20): K745M +0.36 and D855N −0.77 show
no enrichment, while the deliberately excluded G719S (+3.02) and G721A (+2.83)
do. Both halves of the design decision are supported.

→ `experiments/EXP-001-catalytic-viability-filter.md`

## 2026-12-16 — `volume_change` bug fix

Commit `71f6c66`. `vulnerability()` returned `substitution: {disruption, notes}`
but `explain.describe_cell` read `substitution.volume_change`, which was always
`None`. The "adds N cubic angstroms" clause had therefore **never once fired**
in the tool's history.

**Measured effect on scores: none** — the field was only ever read by the
explanation layer. Effect on output: T790M now reads "adds 47 cubic angstroms";
C797S (−19.5 Å³) and L788R (+6.7 Å³) correctly stay silent, both under the
30 Å³ threshold.

`scripts/check_ranking.py` now asserts every row has a non-empty reason, because
a template engine fails silently.

---

## Known hazards not yet addressed

Carried forward so they are not rediscovered. See `METHODS.md` for detail.

| Hazard | Where | Why it matters |
|---|---|---|
| `ANCHOR_FACTOR = 0.5` applied to all covalent drugs | `scoring.py` | Correct for EGFR/osimertinib and BTK/ibrutinib; backwards for KRAS G12C, where resistance sits in second-shell residues the rule would suppress. Becomes a defect when a second covalent drug is added. |
| `disruption` names two quantities | `property_change.py` vs `scoring.py`, and the CSV export | Half-resolved by the `a2cadce` rename; the field name still collides. |
| Property term is direction-blind | `property_change.py` | Volume loss and gain score identically. **Now the main cause of the remaining head problem:** with burial in place (EXP-005), L844R/P/Q dominate all three rankings. Next change. |
| Viability axis absent for non-kinases | `motifs.py` | Detection abstains outside protein kinases, so `viability_factor` is 1.0 everywhere. Absent rather than wrong, but the tool's claim narrows to kinases. |
| Burial measured on the wild-type residue | `burial.py` | The mutant's own interface is not modelled and the backbone is assumed unchanged. |
| 8 Å hard cutoff | `scoring.py` | Most strong measured hits fall outside the pocket entirely. |
| Thresholds 0.15 / 0.30 uncalibrated | `scoring.py` | Hand-set; correspond to no measured probability. |
| 4.0 Å contact cutoff may be too tight | `contacts.py` | T790 is not in osimertinib's contact set, so T790I scores as out-of-pocket. |
| **Score not shown to beat distance alone** | the whole score | **Inside the pocket, our ranking is not demonstrably better than sorting by proximity** (reachable row, n = 34). Pocket *selection* still has signal. Any future change must beat both baselines, now enforced by the benchmark report. EXP-007. |
| **No hydrogen-bond term** | `property_change` | S450L, behind ~70% of rifampicin resistance, ranks 26th: it is the closest residue in the pocket but buries only 12.2 A2, and its hydrogen bond to the drug is invisible to an area-based model. EXP-008. |
| **Structure resolution is not accounted for** | `burial.py` | `AREA_FULL=40` was set from 1.85-2.6 A EGFR structures. RpoB's is 3.8 A, where side-chain orientation is least certain - and H445's missed variants trace exactly to that. EXP-008. |
| **No conformational term** | the whole method | **The principal limitation.** 15 of 21 clinical imatinib-resistance mutations lie 9–17 Å from the drug and act by shifting the DFG-out/DFG-in equilibrium. Unscoreable by a contact model at any cutoff. EXP-006. |
| ~~Tool presents itself as general in the UI~~ | ~~`triage.py`~~ | **Resolved 2026-12-21** — scope statement now shown under the ranked list. The project-root `README.md` was brought in line 2026-12-25: three targets, the baseline result, and the missing hydrogen-bond and resolution terms are now stated there too. |

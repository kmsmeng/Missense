# APOLLO

Finds the mutation that breaks your drug, before the lab does.

Given a drug target and one inhibitor, APOLLO scores every substitution in that
drug's binding pocket and returns the ones most likely to cause resistance,
ranked worst first, with the measured reason on every row.

> **Prioritisation, not prediction of exact effects.** It helps choose what to
> send to the lab first. It does not replace wet lab validation.

Originally built for the USM Hackathon, Bio track; now continued as a research
project. The original plan is in `UPDATED_PROJECT_PLAN.md`. **The documents that
describe what it actually does, and what it has been shown not to do, are in
`docs/`** - start with `docs/Findings.md` for the results and
`docs/METHODS.md` for every constant and caveat.

## How it works

1. **Input:** a target (EGFR, ABL1 or RpoB) and one of its drugs.
2. **Structure:** each drug has a crystal structure of it bound to the wild-type
   protein. Residue numbers in each file are mapped to UniProt numbering and
   checked, never assumed. 1M17 numbers residues 24 lower than UniProt, and
   unchecked that would make every number downstream wrong.
3. **Sequence:** the coding sequence is refused unless it translates to exactly
   the UniProt protein, so codons are never read from the wrong frame or a
   different isoform. The wrong accession for RpoB fails this check, which is
   how it was caught.
4. **Score:** every substitution at every pocket residue, on two axes:

   ```
   risk = disruption × reachability

   disruption   = contact_weight × property_change × anchor × exposure  (per drug)
   reachability = codon_factor × viability_factor                     (per protein)
   ```

   - *contact_weight* — how close the residue is to the drug, how many of its
     atoms touch, and whether it touches through its side chain or only its
     backbone (a substitution leaves the backbone in place)
   - *property_change* — side-chain volume, water affinity and charge
   - *anchor_factor* — a drug held by a covalent bond depends less on any one
     other contact; mutating the bonded residue itself is a direct hit, and
     overrides the geometry entirely
   - *codon_factor* — how many DNA base changes the substitution needs, read
     from the real wild-type codon
   - *exposure* — how solvent-exposed the residue is; a contact on an already
     exposed side chain contributes less
   - *viability_factor* — whether the mutant would still be a working kinase.
     The catalytic positions are **detected from the sequence and structure**,
     not listed by hand, and the detector abstains on anything without a kinase
     domain - on RpoB it discounts nothing at all
   The fully expanded equation, with every constant written out, is in
   `docs/Findings.md`, and `scripts/check_equation.py` asserts that the printed
   equation is the one the code computes (1,596 substitutions, 0 mismatches).
5. **Rank and explain:** sorted worst first and labelled *binding broken*,
   *weakened* or *holds*, each with a reason built from the measured numbers by
   template (no language model).

Every constant is hand-set from structural reasoning, not fitted, and gathered
at the top of the module that uses it.

### Why one drug at a time

Resistance is not a property of a mutation. It is a property of a mutation
paired with a specific molecule. T790M wrecks gefitinib and erlotinib and leaves
osimertinib alone; C797S does the reverse. The tool used to show a mutation ×
drug matrix, but a matrix has to pick one row order for every candidate at once,
and that order belongs to no single drug — osimertinib's own worst threats are
six substitutions at the cysteine it bonds to, and a shared ordering buried them.
One drug, one ranking.

### What is deliberately not in the score

**AlphaMissense.** It predicts damage to the protein's own function, which is a
different question. All eight known EGFR resistance mutations score as likely
pathogenic (T790M 0.966, C797S 0.740, L718Q 0.996), as do 402 of 418 pocket
substitutions, so as a filter it would discard every real case. It is also
drug-independent, so it cannot reorder a single drug's list at all. It is
reported as per-position context beside the selected residue, never scored.
The evidence is `scripts/check_tolerance.py`. It also has no coverage outside
the human proteome, so for RpoB the lookup abstains and the panel is simply
absent.

The pocket heatmap is coloured by **combined risk**, not by tolerance: dark
always means danger, with nothing for the reader to invert.

## Targets and drugs

All defined in `analysis/targets.py`.

| Target | UniProt | Drug | Structure | Ligand | Resolution | Covalent residue |
|---|---|---|---|---|---|---|
| EGFR (human) | P00533 | Erlotinib | 1M17 | AQ4 | 2.6 Å | none |
| EGFR (human) | P00533 | Gefitinib | 4WKQ | IRE | 1.85 Å | none |
| EGFR (human) | P00533 | Osimertinib | 6JXT | YY3 | 2.3 Å | C797 |
| ABL1 (human) | P00519 | Imatinib | 1IEP | STI | 2.1 Å | none |
| RpoB (*M. tuberculosis*) | P9WGY9 | Rifampicin | 5UHC | RFP | 3.8 Å | none |

**RpoB reports two residue numbers.** Clinical TB literature and the WHO
catalogue number this gene from the H37Rv start codon, six residues later than
UniProt: the famous `S450L` is `S456L` in UniProt numbering. APOLLO computes in
UniProt numbering and shows the clinical name beside it on every row and in
every CSV, because otherwise correct output looks wrong to a TB lab.

## Setup

Developed on Python 3.13 on Windows.

```bash
python -m venv .mutenv
# Windows: .mutenv\Scripts\activate      macOS/Linux: source .mutenv/bin/activate
pip install -r requirements.txt
```

## Run

From the project root:

```bash
streamlit run triage.py
```

The first run downloads the structures (RCSB), the sequence (UniProt), the
coding sequence (Ensembl) and the AlphaMissense table into `data/`; later runs
reuse them and need no network.

Pick a target and a drug, press **Scan pocket**, and the ranked list appears on
the right. Selecting a row moves the 3D marker and outlines the cell in the
pocket heatmap. **Download** gives a CSV with every number behind the ranking.

## Checks

Each script prints its results; run from the project root.

| Script | What it checks |
|---|---|
| `scripts/check_structures.py` | Every structure loads, the drug is found, numbering lines up with UniProt |
| `scripts/check_contacts.py` | Which pocket residues each drug touches |
| `scripts/check_features.py` | The property-change score behaves sensibly |
| `scripts/check_reachability.py` | The genetic code, real codons, and symmetry |
| `scripts/check_scoring.py` | Scoring against cases with a known published outcome |
| `scripts/check_viability.py` | The catalytic filter removes dead kinases and buries nothing real |
| `scripts/check_motifs.py` | Catalytic-motif detection across 15 kinases, 44 of 45 residues |
| `scripts/check_tolerance.py` | Whether AlphaMissense helps as a tolerance prior (it does not) |
| `scripts/check_abl1.py` | The 89 published imatinib-insensitive mutations, against P00519 |
| `scripts/check_rpob.py` | The WHO rifampicin set, the numbering offset, and the RRDR |
| `scripts/check_benchmark.py` | The DMS benchmark, including the distance baselines |
| `scripts/check_equation.py` | The equation printed in the docs is the one the code computes |
| `scripts/check_service.py` | The whole pipeline through one call, plus input errors |
| `scripts/check_ranking.py` | The ranked list: order, invariants, per-drug verdicts, the export |
| `scripts/check_viewer.py` | The 3D viewer marks the right residue |
| `scripts/check_page.py` | The page runs headless: scan, ranking, CSV, one-screen layout hooks |

Not checks, but run the same way: `scripts/snapshot.py` freezes every ranking so
a change can be shown to have altered nothing it should not have (`--diff`
between two snapshots), and `scripts/make_figures.py` rebuilds the figures in
`docs/figures/` from the live pipeline.

## Project structure

```
triage.py               Streamlit page (presentation only)
analysis/               No Streamlit code; usable from scripts and notebooks
  targets.py            Built-in targets and drugs
  structure.py          Load structures, map residue numbering to UniProt
  contacts.py           Residues touching the drug
  property_change.py    Substitution property-change score
  burial.py             Solvent accessibility, for the exposure term
  reachability.py       Codon distance from the real coding sequence
  motifs.py             Detects catalytic residues from sequence + structure
  viability.py          Catalytic residues: is the mutant still a live kinase?
  scoring.py            Vulnerability, risk, labels, the pocket scan
  tolerance.py          AlphaMissense lookup (context only)
  benchmark.py          DMS benchmark and the distance baselines
  explain.py            Template explanations
  service.py            The functions the page calls
ui/                     Streamlit-facing rendering
  theme.py              Colours and CSS, including the one-screen layout
  viewer.py             3D view (3Dmol.js)
  heatmap.py            Pocket-wide risk heatmap (Plotly)
  ranking.py            The ranked list and the dark bar
  scatter.py            The two-axis scatter
scripts/                Check scripts, snapshots, figures
docs/                   METHODS, Findings, CHANGELOG, experiments, figures
data/                   Downloaded files (not committed)
```

## Limits

Read `docs/METHODS.md` §3a and §4 for the full version. The short one:

- **The ranking is not validated, and a one-line baseline does at least as
  well.** On the reachable subset of the benchmark, scoring purely by distance
  to the drug (Spearman +0.171) and by number of contacting atoms (+0.202) both
  beat the full score (-0.040). At n = 34 nothing is significant, the baselines
  included - so the honest statement is that *nothing tested shows a reliable
  relationship*. No constant was changed in response. `docs/experiments/EXP-007`.
- **What does have measurable signal is pocket selection** - deciding which
  residues are worth looking at. That is a narrower and more defensible claim
  than ranking them.
- **It only sees resistance that works by breaking a drug contact.** Where
  resistance works that way it finds it; where it works by shifting a
  conformational equilibrium it is blind and will stay blind however the
  constants are set. 76 of 89 published imatinib-resistance mutations are
  outside the contact set entirely - not weakly scored, unscoreable.
- **No hydrogen-bond term.** RpoB S450L causes roughly 70% of clinical
  rifampicin resistance and ranks 26, because serine is small and the score
  reads buried surface area rather than the hydrogen bond it makes.
- **Structure quality is assumed, not assessed.** Nothing reads resolution or
  B-factors. At 3.8 Å the RpoB H445 side chain is modelled pointing away from
  rifampicin, and six of its seven catalogue variants are missed as a result.
- Prioritisation only; wet lab validation is still needed.
- Covers resistance from mutations in the target only, not drug pumps, bypass
  pathways or drug metabolism.
- Catalytic positions are discounted, but nothing checks whether the mutant
  protein still **folds**, and on a non-kinase target nothing is discounted.
- The property term is direction-blind, so any greasy-to-charged swap scores as
  severe wherever it lands. Arginine substitutions crowd the top of the
  non-covalent rankings, and T790M sits mid-list rather than first.
- Requires a structure with the drug bound; a novel compound would need docking
  first, which is not implemented.
- We claim an order and a bucket, not calibrated numbers.

## Data licenses and citations

Check each source's current license and citation terms before publishing or
presenting: RCSB PDB, UniProt, Ensembl, ENA, AlphaMissense (its data license
may restrict commercial use), and the WHO mutation catalogue. Papers this
project tests itself against are cited in full in `docs/METHODS.md` §6.

## Author

Kiran Malla, University of Southern Mississippi

# APOLLO

Finds the mutation that breaks your drug, before the lab does.

Given a drug target and one inhibitor, APOLLO scores every substitution in that
drug's binding pocket and returns the ones most likely to cause resistance,
ranked worst first, with the measured reason on every row.

> **Prioritisation, not prediction of exact effects.** It helps choose what to
> send to the lab first. It does not replace wet lab validation.

Originally built for the USM Hackathon, Bio track. The full plan and reasoning
are in `UPDATED_PROJECT_PLAN.md`.

## How it works

1. **Input:** a target (EGFR for now) and one drug.
2. **Structure:** each drug has a crystal structure of it bound to wild-type
   EGFR. Residue numbers in each file are mapped to UniProt numbering and
   checked, never assumed. 1M17 numbers residues 24 lower than UniProt, and
   unchecked that would make every number downstream wrong.
3. **Sequence:** the coding sequence is refused unless it translates to exactly
   the 1210-residue P00533 protein, so codons are never read from the wrong
   frame or a different isoform.
4. **Score:** every substitution at every pocket residue, on two axes:

   ```
   risk = disruption × reachability

   disruption   = contact_weight × property_change × anchor_factor   (per drug)
   reachability = codon_factor × viability_factor                    (per protein)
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
   - *viability_factor* — whether the mutant would still be a working kinase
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
The evidence is `scripts/check_tolerance.py`.

The pocket heatmap is coloured by **combined risk**, not by tolerance: dark
always means danger, with nothing for the reader to invert.

## Targets and drugs

| Drug | Structure | Ligand code | Covalent residue |
|---|---|---|---|
| Erlotinib | 1M17 | AQ4 | none |
| Gefitinib | 4WKQ | IRE | none |
| Osimertinib | 6JXT | YY3 | C797 |

Target: human EGFR, UniProt P00533, transcript ENST00000275493. Defined in
`analysis/targets.py`.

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
| `scripts/check_tolerance.py` | Whether AlphaMissense helps as a tolerance prior (it does not) |
| `scripts/check_service.py` | The whole pipeline through one call, plus input errors |
| `scripts/check_ranking.py` | The ranked list: order, invariants, per-drug verdicts, the export |
| `scripts/check_viewer.py` | The 3D viewer marks the right residue |
| `scripts/check_page.py` | The page runs headless: scan, ranking, CSV, one-screen layout hooks |

## Project structure

```
triage.py               Streamlit page (presentation only)
analysis/               No Streamlit code; usable from scripts and notebooks
  targets.py            Built-in targets and drugs
  structure.py          Load structures, map residue numbering to UniProt
  contacts.py           Residues touching the drug
  features.py           Substitution property-change score
  reachability.py       Codon distance from the real coding sequence
  viability.py          Catalytic residues: is the mutant still a live kinase?
  scoring.py            Vulnerability, risk, labels, the pocket scan
  tolerance.py          AlphaMissense lookup (context only)
  explain.py            Template explanations
  service.py            The functions the page calls
ui/                     Streamlit-facing rendering
  theme.py              Colours and CSS, including the one-screen layout
  viewer.py             3D view (3Dmol.js)
  heatmap.py            Pocket-wide risk heatmap (Plotly)
  ranking.py            The ranked list and the dark bar
  scatter.py            The two-axis scatter
scripts/                Check scripts
data/                   Downloaded files (not committed)
```

## Limits

- Prioritisation only; wet lab validation is still needed.
- Covers resistance from mutations in the target only, not drug pumps, bypass
  pathways or drug metabolism.
- Substitutions at the four catalytic residues are discounted, but nothing
  checks whether the mutant protein still **folds**.
- The property term scores any greasy-to-charged swap as severe wherever it
  lands, because water affinity swings nearly the full Kyte-Doolittle range for
  those. Arginine substitutions therefore crowd the top of the non-covalent
  rankings, and T790M sits mid-list rather than first. A side-chain burial term
  is the next thing to try.
- Requires a structure with the drug bound; a novel compound would need docking
  first, which is not implemented.
- We claim an order and a bucket, not calibrated numbers.

## Data licenses and citations

Check each source's current license and citation terms before publishing or
presenting: RCSB PDB, UniProt, Ensembl, AlphaMissense (its data license may
restrict commercial use).

## Author

Kiran Malla, University of Southern Mississippi

# Resistance Triage

Given a drug target, a mutation in it, and a set of drug candidates, the tool
predicts which drugs are likely to lose effectiveness against the mutant and
ranks them by how well they hold up. A second mode, scan, tries every
substitution at one drug's pocket residues and ranks the likeliest resistance
routes.

> **Prioritisation, not prediction of exact effects.** It helps choose which
> candidates to send to the lab first. It does not replace wet lab validation.

Built for the USM Hackathon, Bio track. The full plan and reasoning are in
`PROJECT_PLAN.md`; the target screen design is `UI_v3.png`.

## How it works

1. **Input:** a target (EGFR for now), a single amino-acid substitution such as
   `T790M`, `p.T790M` or `Thr790Met`, and one or more drugs.
2. **Check:** the reference residue must match the UniProt sequence at that
   position, or the tool stops with a message.
3. **Structure:** each drug has a crystal structure of it bound to wild-type
   EGFR. Residue numbers in each file are mapped to UniProt numbering and
   checked, never assumed.
4. **Score:** for each drug,
   `vulnerability = contact_weight x disruption x anchor_factor`
   - *contact_weight*: how close the mutated residue is to the drug, and
     whether it touches through its side chain or only its backbone
   - *disruption*: how different the new amino acid is (size, water affinity,
     charge)
   - *anchor_factor*: a drug held by a covalent bond depends less on any one
     other contact; mutating the bonded residue itself is a direct hit
5. **Rank and explain:** drugs are sorted and labelled *Holds up*,
   *Uncertain* or *Likely weakened*, each with a reason built from the
   measured numbers by template (no language model).

Every constant is hand-set and documented at the top of `analysis/scoring.py`.

**AlphaMissense is context, not a score input.** It predicts damage to the
protein's own function, not drug binding. Tested on EGFR, all known resistance
mutations score as likely pathogenic, so it is shown in the heatmap and never
multiplied into the ranking. The evidence is in `scripts/check_tolerance.py`.

## Targets and drugs

| Drug | Structure | Ligand code | Covalent residue |
|---|---|---|---|
| Erlotinib | 1M17 | AQ4 | none |
| Gefitinib | 4WKQ | IRE | none |
| Osimertinib | 6JXT | YY3 | C797 |

Target: human EGFR, UniProt P00533. Defined in `analysis/targets.py`.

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

The first run downloads the structures (RCSB), the sequence (UniProt) and the
AlphaMissense table into `data/`, and later runs reuse them.

## Checks

Each script prints its results; run from the project root.

| Script | What it checks |
|---|---|
| `scripts/check_structures.py` | Every structure loads, the drug is found, numbering lines up with UniProt |
| `scripts/check_contacts.py` | Which pocket residues each drug touches |
| `scripts/check_features.py` | The disruption score behaves sensibly |
| `scripts/check_scoring.py` | Scoring against cases with a known published outcome |
| `scripts/check_tolerance.py` | Whether AlphaMissense helps as a tolerance prior (it does not) |
| `scripts/check_service.py` | The whole pipeline through one call, plus input errors |
| `scripts/check_viewer.py` | The 3D viewer marks the right residue |
| `scripts/check_page.py` | The page runs headless: rank, scan, errors, one-screen layout hooks |

## Project structure

```
triage.py               Streamlit page (presentation only)
analysis/               No Streamlit code; usable from scripts and notebooks
  targets.py            Built-in targets and drugs
  structure.py          Load structures, map residue numbering to UniProt
  contacts.py           Residues touching the drug
  features.py           Substitution disruption score
  scoring.py            Vulnerability, labels, scan mode
  tolerance.py          AlphaMissense lookup (context only)
  explain.py            Template explanations
  service.py            The functions the page calls
ui/                     Streamlit-facing rendering
  theme.py              Colours and CSS, including the one-screen layout
  viewer.py             3D view (3Dmol.js)
  heatmap.py            Tolerance heatmap (Plotly)
scripts/                Check scripts
data/                   Downloaded files (not committed)
```

## Limits

- Prioritisation only; wet lab validation is still needed.
- Covers resistance from mutations in the target only, not drug pumps, bypass
  pathways or drug metabolism.
- Predicting binding changes is noisy; the tool claims an order and a label,
  not exact numbers.
- Scan mode does not yet filter out substitutions that would destroy the
  protein, so some high scorers are not plausible resistance routes.

## Data licenses and citations

Check each source's current license and citation terms before publishing or
presenting: RCSB PDB, UniProt, AlphaMissense (its data license may restrict
commercial use).

## Author

Kiran Malla, University of Southern Mississippi

# Missense

Application Name Idea: Varient Lens, ....

This is an bioinformatics application useful for research and educational purposes.





more features to add:

input tp53(thats the gene that encodes for protein 'p53'(a critical tumor suppressor transcription factor))
-----> it outputs the whole genetic code sequence


## How the pipeline works

You enter a protein-level variant such as `TP53 R175H`: a gene, the original amino acid, its position along the protein, and the new amino acid. This is not DNA-level notation. The app first asks **UniProt**, a protein database, for the reviewed human protein belonging to that gene. UniProt returns the protein's ID (P04637 for TP53) and its amino-acid sequence, which we use to confirm that the original amino acid you typed really sits at that position. If it does not, the app stops and says what the residue actually is.

The UniProt ID is then used to query the **AlphaFold Protein Structure Database**, which returns the predicted 3D structure of the normal, unmutated protein, plus **pLDDT**, a per-residue score from 0 to 100 showing how confident AlphaFold is in the local structure. The same response links to the **AlphaMissense** file for that protein, which holds a predicted pathogenicity score (0 to 1) and a class (likely benign, ambiguous, likely pathogenic) for every possible single amino-acid substitution at every position. From it we take the score for your variant and all 19 possible substitutions at that residue, which feed the chart. These scores are model predictions, not lab measurements, and the score is not a confidence value. The 3D view shows the original protein with your residue highlighted. It does not show a mutated structure, because predicting how one substitution changes the fold is not something AlphaFold is reliable at.

We then check **ClinVar**, a public archive of variant classifications submitted by clinical laboratories, research groups and expert panels. It contains every category: pathogenic, likely pathogenic, uncertain, conflicting, likely benign and benign. Evidence behind entries varies a lot, so we also report each entry's review status, and an absent entry means only that ClinVar has no record, not that the variant is harmless. ClinVar is read from a local, slimmed copy of its bulk file, not queried live.

All of this is gathered into one JSON **evidence object**, with a status for every source (`ok`, `timeout`, `no_record`, `not_queried`) and labels computed in code. The object, without the chart data, is the only thing sent to the language model, which writes a plain-language explanation constrained to it. The same object is shown in the app so every sentence can be checked against its source.

## Audience and features

**Intended audience:** students and early-career researchers who meet a variant name in a paper, lecture or report and want to see what public evidence exists and how to read it. VariantLens is an educational and exploratory tool. It is not designed for patients, clinicians or any medical decision.

**Built:**
- Variant input in one-letter, three-letter and `p.` formats, with validation and clear error messages
- Reference-residue check against the canonical UniProt sequence
- Evidence from UniProt, AlphaFold, AlphaMissense and ClinVar, with honest per-source status
- Interactive AlphaFold structure colored by pLDDT, with the residue highlighted
- Chart of AlphaMissense scores for all 19 substitutions at the position
- Plain-language explanation constrained to the evidence, plus an expandable view of the exact evidence

**Planned for now:**
- Sample-variant buttons and a short "how to read this" legend
- Protein domain and region context from UniProt annotations
- A whole-protein view of average AlphaMissense score per position, with the variant marked
- Cached AlphaMissense data and separate failure statuses for AlphaFold and AlphaMissense
- Automated tests for parsing and evidence building

## Possible features for researchers

These would make the tool useful for actual research work. Their order reflects value for effort, and each should only ship if it can be verified.

- **Export:** download the evidence object as JSON or CSV, with source names and data versions and dates, for reproducibility.
- **Batch mode:** upload a list of variants and get a table of evidence, with the explanation optional.
- **gnomAD population frequency:** a strong additional signal, but it needs genomic coordinates, so it requires a protein-to-genome mapping step.
- **DNA-level input:** accept HGVS `c.` notation, with transcript selection.
- **Compare variants:** show two or more variants side by side.
- **Experimental structures:** show PDB structures alongside the AlphaFold prediction, including ligand and DNA context where present.
- **Literature links:** point to PubMed or ClinVar submissions for the variant.
- **Stability predictions:** use a dedicated stability tool for the effect of a substitution on folding. This needs careful validation, and we will not claim it without that.

==================================================================================================
==================================================================================================
==================================================================================================
==================================================================================================

# VariantLens

Type a protein mutation such as `TP53 R175H` and get a plain-language explanation
built from public evidence, next to the protein's 3D structure and a chart of every
possible substitution at that position.

> **Research and education tool. Not clinical advice.** Nothing here is a diagnosis
> or a risk estimate.

[Screenshot of the app here]

## What it does

For a single amino-acid substitution in a human protein, VariantLens:

1. Checks that your input is valid (the gene exists and the reference residue really
   is what you typed at that position).
2. Collects evidence from four public sources.
3. Shows the AlphaFold structure, colored by prediction confidence, with the
   mutated residue highlighted.
4. Plots the AlphaMissense score for all 19 possible substitutions at that residue.
5. Writes a short explanation from the collected evidence, with an expander that
   shows the exact data it was written from.

## Data sources

| Source | What we use it for |
|---|---|
| UniProt | Resolves the gene to the reviewed human protein, its ID, and its sequence |
| AlphaFold DB | Predicted structure, per-residue confidence (pLDDT), and the link to AlphaMissense scores |
| AlphaMissense | Model-predicted pathogenicity score and class for the variant and its alternatives |
| ClinVar | Clinical classification, review status, associated conditions, oncogenicity |

gnomAD (population frequency) is **not queried yet**. The app reports it as
"not checked", never as "no record".

## How the explanation stays honest

The language model never sees raw databases and never answers from memory.
The pipeline has two stages:

1. **`build_evidence`** gathers the facts into one JSON object, the *evidence object*.
2. **`explain`** sends only that object to the model, with rules to use nothing
   outside it.

Design decisions that follow from this:

- **Every source has a status**: `ok`, `timeout`, `no_record`, or `not_queried`.
  Each means exactly what it says. A source that failed is described as unavailable,
  never as having no record or as evidence the variant is harmless.
- **One failing source never breaks the page.** Each source is wrapped separately.
  If the explanation service fails, the evidence still shows.
- **Interpretation happens in code, not in the model.** Labels like `plddt_band`
  and `burial` are computed from documented thresholds, so the model repeats a
  fact instead of making a judgment.
- **Misleading fields are removed before the model sees them.** For example,
  ClinVar conditions are dropped for benign variants, since they list what the
  variant was evaluated against, not what it causes. Placeholder entries such as
  "not provided" are filtered out.
- **Low structure confidence overrides the burial estimate.** Where pLDDT is low,
  the burial label becomes "not reliable".
- **Truncated model output is never shown.** A cut-off response raises an error
  that the app turns into a warning.
- **Input errors stop before any model call.** A wrong reference residue, an
  unknown gene, or an out-of-range position produces a direct message, because
  explaining a variant that does not exist would be worse than no explanation.

## Setup

Developed on Python 3.13 on Windows.

### 1. Install

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate      macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Add your API key

Create a file named `.env` in the project root:

```
GEMINI_API_KEY=your_key_here
```

No quotes and no spaces around `=`. `.env` is listed in `.gitignore`. Never commit it.

### 3. Prepare the ClinVar data (once)

The full ClinVar file is large, so the app loads a slimmed copy.

1. Download `variant_summary.txt.gz` from
   https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
   and put it in `data/`.
2. Run the slimming script (takes about a minute):

```bash
python scripts/slim_clinvar.py
```

This writes `data/clinvar_slim.parquet`, filtered to GRCh38 single-nucleotide
variants. Re-run it when you want newer ClinVar data.

### 4. Run

```bash
streamlit run app.py
```

Run it from the project root. The first lookup for a protein downloads its
structure, and later lookups reuse the copy in `data/cache/`.

To test the data pipeline without the web page, run `python main.py`.

## Using it

Enter a gene and a protein change. These all work:

- `TP53 R175H`
- `TP53 p.R175H`
- `TP53 Arg175His`

Good variants to try:

- `TP53 R175H`: a well-known cancer hotspot. Every substitution at this position
  scores as likely pathogenic.
- `TP53 P72R`: a common variant that ClinVar classifies as benign, with a low
  AlphaMissense score. Structure confidence is very low at this residue, so the
  burial estimate is reported as not reliable.
- `TP53 K175H`: deliberately wrong. The app reports that position 175 is R.

## Project structure

```
app.py                  Streamlit page
main.py                 Command-line test of the pipeline
core/
  parse.py              Variant text -> gene, reference, position, alternate
  evidence.py           Collects and labels evidence from each source
  explain.py            Sends evidence to the language model, handles failures
  viewer.py             Builds the 3D structure view
  aa.py                 Amino-acid code and name table for the chart
scripts/
  slim_clinvar.py       One-time ClinVar preprocessing
data/                   Downloaded and generated files (not committed)
  cache/                Cached AlphaFold structures
```

## Reading the results

- **pLDDT** is AlphaFold's confidence per residue, from 0 to 100. Bands used here:
  above 90 very high, 70 to 90 confident, 50 to 70 low, below 50 very low.
- **Burial** comes from relative solvent accessibility, computed from the AlphaFold
  structure. Our cutoffs: below 0.2 buried, 0.2 to 0.5 partly exposed, above 0.5
  exposed. These cutoffs are our own choices, not standards.
- **AlphaMissense** scores run from 0 (likely benign) to 1 (likely pathogenic). The
  zone boundaries on the chart (about 0.34 and 0.56) are approximate.
- **ClinVar review status** matters. "Reviewed by expert panel" is far stronger
  evidence than a single submitter's classification.

## Limitations

- Single amino-acid substitutions only. Deletions, insertions, frameshifts, and
  stop codons are rejected with a message.
- Human proteins only, using the canonical UniProt sequence. A different isoform's
  numbering can trigger the reference-residue mismatch message.
- ClinVar coverage is limited to GRCh38 single-nucleotide variants in the slimmed
  file, so a variant that ClinVar records another way may show as `no_record`.
- The structure is one predicted chain on its own, without DNA, partner proteins,
  or ions. Solvent accessibility can therefore be overstated.
- The explanation is written by a language model constrained to the evidence
  object. It can still make mistakes, which is why the exact evidence is shown.
- No population-frequency data yet (gnomAD).
- AlphaMissense and ClinVar agreeing is not independent confirmation. [Verify and
  state precisely how AlphaMissense was calibrated before making this claim.]

## Roadmap

- gnomAD population frequency
- Separate failure statuses for AlphaFold and AlphaMissense
- Preprocessed AlphaMissense data for offline demos
- Automated tests for parsing and evidence building

## Data licenses and citations

Check each source's current license and citation requirements before publishing or
presenting. [Fill in: UniProt, AlphaFold Protein Structure Database, AlphaMissense
(its data license may restrict commercial use), ClinVar.]

## Authors

[KM, Univeristy of Southern Mississippi]

## License

[NA for now]
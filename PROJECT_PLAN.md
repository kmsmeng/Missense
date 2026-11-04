# Drug Resistance Triage Tool: Project Plan

Kiran Malla · USM Hackathon, Bio track ("Decode Life. From code to cure.") · Working draft

## One-liner

Given a drug target, a mutation in it, and a set of drug candidates, the tool predicts which drugs are likely to lose effectiveness against the mutant and ranks the rest by how well they hold up. It prioritizes candidates for lab validation; it does not replace the lab. A second mode scans every possible substitution at the pocket residues for one drug and ranks the mutations most likely to cause resistance.

## The problem

Mutations in a drug's target protein can make the drug work much worse. This is drug resistance, and it is a major issue in cancer, HIV, antibiotics, and flu. Resistance mutations are found late, and testing every candidate against every mutant in the lab is slow and expensive. Our tool predicts which drug candidates are likely to lose effectiveness against a mutated target, so teams send only the robust ones to the lab.

## Where we fit in the drug pipeline

1. Pick a target (the protein causing the disease)
2. Screen large compound libraries for hits
3. Narrow to leads and improve them (lead optimization, tens of compounds)
4. Preclinical testing
5. Clinical trials
6. Approval and real-world use, where resistance often appears

The tool sits in steps 2 to 3, before expensive resistance testing and well before patients. A later use (after a patient develops resistance, which next drug works?) is a roadmap item, not the focus.

## Who it's for

Computational and medicinal chemistry teams in drug discovery, and researchers studying resistance.

## How it works

1. **Input:** a target protein with a known drug-bound structure, a mutation, and a list of candidate drugs.
2. **Mutation in context:** place the mutation on the structure. Measure how close the residue is to each drug, whether it touches the drug, and whether the substitution changes size, charge, or water affinity.
3. **Predict the binding impact:** score how much each drug's grip is likely to weaken, mainly from the structural signals above.
4. **Rank and explain:** output a ranked list with a plain-language reason per drug (for example, which contact is lost).

**Two modes.** Single-mutation mode (the MVP): the user chooses a target, one mutation and the drugs to compare, and the tool returns a ranking. Scan mode: for one drug, the tool tries every substitution at the pocket residues and ranks the mutations most likely to cause resistance. The heatmap is then colored by that resistance risk.

**Inputs and scope.** The user picks the target and drugs from a built-in list, because each drug needs a prepared structure with the drug bound. Pasting in a new drug (which needs docking) is a later feature. The tool predicts the risk of reduced drug effectiveness only; mutations that increase sensitivity are out of scope.

**Drugs and the 3D view.** One drug is enough: the tool reports whether that drug is likely to hold up or weaken against the mutation, with the reason. Two or more drugs add the ranking. The protein and the drug appear together in one 3D view, with the drug sitting in the pocket and the mutated residue highlighted. With several drugs, the user switches which drug is shown in that same view.

## Role of the mutation heatmap (AlphaMissense-style)

AlphaMissense predicts whether a mutation damages the protein's own function. It does not predict drug binding, so it is **not** the effectiveness score. Resistance mutations often keep the protein working while blocking the drug, so a high pathogenicity score does not mean resistance.

Proposed use, as a tolerance prior: a mutation that touches the drug and that the protein tolerates is a strong resistance suspect. A mutation the protein cannot tolerate is a less likely resistance route. This is our own heuristic, so it must be tested. The heatmap, with the drug's contact residues overlaid, explains the decision visually rather than making it. AlphaMissense covers human proteins only.

In scan mode the heatmap is colored by predicted resistance risk for the chosen drug, with the tolerance prior acting as a filter.

## Proposed first target: EGFR (not yet locked)

EGFR is human, has several drug generations, and has well-documented resistance mutations such as T790M and C797S. Alternative: BCR-ABL, also human. HIV protease is a weaker fit because AlphaMissense does not cover it.

## Validation plan

Run the tool on the chosen target and check whether known resistance mutations score high and harmless ones score low. Report honestly how many known cases were tested and how it did. Dataset sources still need to be confirmed.

Scan mode gives a stronger test: check whether known resistance mutations (T790M, C797S) rank near the top of the scan for the relevant drug.

## Demo plan

- 3D view of the protein with the drug bound and the mutation highlighted
- Mutation heatmap (residue position by alternative amino acid) with the drug contact residues marked
- Ranked drug list with a plain-language explanation for each (explanation step uses Gemini for now)
- A few polished examples, framed as a validated prototype with a clear path to scale

Scan mode view: the heatmap colored by resistance risk for one drug, with the top-ranked mutations listed beside it.

## Honest limits

- Prioritization only; wet lab validation is still needed
- Covers resistance from target mutations only, not drug pumps, bypass pathways, or patient drug metabolism
- Predicting binding changes is noisy; we claim ranking, not exact numbers

## Building on VariantLens

Start a new project folder using the structure in Part 2 and port in the VariantLens pieces that already work: the evidence pipeline notebook, the AlphaMissense-style lookup, the heatmap, and the Gemini explanation step. The new work is the drug-bound structures, per-drug contact analysis, scoring and ranking, scan mode, and a drug-centered interface. If the existing code is not yet split into functions, treat the notebook as the reference and move the logic over piece by piece.

## Judging alignment

Problem-market fit (clear user and pain), prototype quality (working 3D and heatmap demo), innovation (tolerance prior plus structure), execution (validated on known cases), pitch delivery (simple pipeline story), and potential to become new technology (extends to more targets and mutations).

## Open decisions

- Lock the target (EGFR or BCR-ABL)
- Choose the drug-bound structure and drug set
- Finalize the scoring method
- Confirm validation data sources
- Decide how the build is split among teammates

* Decide whether scan mode is part of the core build or a stretch goal

# Part 2: Detailed Build Guide

This part extends the plan above with the full detail: workflow, architecture, every module, tools, build order, validation, risks and the pitch. The working target is EGFR. Items marked (verify) are things I recall but you should confirm before relying on them.

UI mockup (live design of the results and scan mode screens): https://claude.ai/artifact/9PjRXJwRVRtE1tNjuRnhC8

## 1. Biology primer: the terms you will see

- **Target protein:** the protein a drug is meant to act on (here EGFR, a kinase involved in some lung cancers).
- **Ligand / drug:** the small molecule that sits in the protein's pocket.
- **Binding pocket:** the cavity where the drug binds. Residues lining it are the ones that matter most.
- **Residue:** one amino acid in the protein chain, identified by a position number (for example 790).
- **Missense mutation:** a change that swaps one amino acid for another (T790M means threonine at position 790 becomes methionine).
- **Gatekeeper residue:** a residue at the entrance to the back of a kinase pocket. In EGFR it is T790. A bulkier residue there can crowd drugs out.
- **Hinge:** the strand many kinase drugs anchor to. In EGFR, M793 is a hinge residue.
- **Covalent inhibitor:** a drug that forms a permanent chemical bond with the protein. Osimertinib bonds to C797, which is why a C797S mutation (removing that cysteine) causes resistance to it.
- **Resistance mutation:** a mutation that keeps the protein working but weakens the drug's effect.
- **Delta-delta-G (ddG):** the change in binding energy caused by a mutation. Accurate ddG is the hard, expensive way to do this; we use simpler signals instead.
- **Pathogenicity score (AlphaMissense):** a 0 to 1 score for how likely a mutation is to damage the protein's function. Published cutoffs, to my knowledge: below about 0.34 likely benign, above about 0.564 likely pathogenic (verify).

## 2. The user workflow, screen by screen

1. **Choose a target** from a dropdown (EGFR first, BCR-ABL as the alternative).
2. **Enter a mutation**, for example T790M. The tool checks that position 790 really is a threonine in its sequence and shows a clear error if not.
3. **Tick drug candidates.** Each drug is linked to a structure of that drug bound to the target.
4. **Click Rank.** A short loading state, then results. For the demo, results for the example cases are precomputed so nothing depends on live compute or the network.
5. **Read the results:** the 3D view (protein, drug, mutated residue), the ranked list with a label and reason per drug, and the heatmap explaining why.
6. **Click a drug card:** the 3D view switches to that drug's structure and highlights the pocket residues.
7. **Hover a heatmap cell:** a tooltip shows the original and new amino acid, the AlphaMissense score, and its class.
8. **Export (stretch):** download the ranking as CSV or JSON.

States to design: empty (before the first run), loading, error (invalid mutation, numbering mismatch, no structure for a drug), and success.

Scan mode adds one screen state: the user picks a target and one drug, clicks Scan, and sees the heatmap colored by resistance risk plus a list of the highest-risk substitutions. Clicking a substitution loads it into the single-mutation view.

## 3. System architecture

Four layers:

1. **App (Streamlit):** input panel, 3D viewer, ranked list, heatmap.
2. **Service layer (plain Python functions):** receives a request, runs the analysis, returns structured results.
3. **Analysis modules (Python):** structure loader, contact analyzer, substitution features, tolerance lookup, scorer, explainer.
4. **Data store (plain files):** structures, the AlphaMissense extract for the target, the drug table, the validation table, cached explanations.

Request flow: the browser sends target, mutation and drugs; the API loads each drug's structure, computes contacts and substitution features, looks up tolerance, scores and ranks, asks the explainer for text, and returns one JSON object that the browser renders. A diagram of this appears below.

&#91;embedded content: system architecture · 4 layers, 6 modules\]

Each analysis step is its own module, so teammates can build and test them in parallel.

Design choice: keep the data layer as plain files, not a database. For a hackathon with one or two targets, files are faster to build, easy to inspect, and easy to ship.

## 4. The analysis pipeline, module by module

### 4.1 Offline data preparation (done once, before the app)

- **Structures:** download drug-bound EGFR kinase structures from the RCSB Protein Data Bank, one per drug. Structures I recall: 1M17 (erlotinib) and 4ZAU (osimertinib with the T790M mutation). For gefitinib, search RCSB for an EGFR kinase domain structure with gefitinib bound. Confirm every ID and ligand on RCSB before use (verify).
- **Sequence:** the UniProt entry for human EGFR is P00533 (verify). BCR-ABL's ABL1 is P00519 (verify).
- **AlphaMissense extract:** the full prediction file is large. Download it once and keep only the rows for EGFR as a small CSV (position, original amino acid, new amino acid, score, class). Check the data license terms before publishing anything derived from it.
- **Validation table:** a hand-curated sheet of drug and mutation pairs with a known outcome (resistant or still effective) and a citation for each. Details in section 10.

### 4.2 Structure loading and residue numbering

The common trap: structures, UniProt, and the literature can number residues differently (for example a signal peptide or a tag shifts everything). Build a check that confirms residue 790 is a threonine in the structure you load, and map between numbering systems explicitly. Never assume the number matches. Tools: Biopython (Bio.PDB) to parse structures and read residue names and numbers.

### 4.3 Contact analysis

For each drug's structure, find which residues touch the drug:

- Use Biopython NeighborSearch with the ligand's atoms.
- Count a residue as contacting if any of its heavy atoms is within a cutoff (a common starting point is about 4.0 to 4.5 angstroms; test a couple of values).
- Record for each residue: minimum distance to the drug, number of atoms in contact, and whether it is backbone or side chain contact.
- Output: a per-drug contact map used both for scoring and for the dots under the heatmap.

### 4.4 Substitution features

For the mutation (original to new amino acid) compute:

- **Size change:** difference in side-chain volume (use a published amino acid volume table).
- **Charge change:** from neutral, positive or negative to another class.
- **Hydrophobicity change:** for example with the Kyte-Doolittle scale.
- Combine into one **disruption** value between 0 and 1. Keep this transparent: a small hand-set weighting you can explain on a slide.

### 4.5 Tolerance prior (AlphaMissense)

Look up the score for the exact position and substitution. Convert it into a tolerance factor: a mutation the protein tolerates (low score) gets a high factor, a damaging one gets a low factor. Reason: a resistance mutation has to keep the protein alive. This is our heuristic and the main thing the validation must test.

### 4.6 Drug-specific logic

Each drug uses its own contact map, so the same mutation can hurt one drug and spare another. Add a covalent flag: if the drug bonds to a specific residue (osimertinib to C797), a mutation at that residue is flagged as a direct resistance route, and mutations elsewhere in the pocket matter less for that drug.

### 4.7 Scoring

A first version, kept deliberately simple:

```
vulnerability = contact_weight x disruption x tolerance_factor
```

- contact\_weight comes from distance and contact count at the mutated residue for that drug.
- disruption comes from section 4.4.
- tolerance\_factor comes from section 4.5.
- A covalent hit overrides to high vulnerability.

Set the weights by hand, look at the results on the validation table, and adjust a little. Do not tune until the scores match perfectly; that is overfitting and judges will notice. Report the untuned and tuned results honestly.

Scan mode reuses this score: for one drug, loop over each contacting residue and each of the 19 alternative amino acids, compute the vulnerability, and rank the results. A pocket has a few dozen contact residues, so this is hundreds of quick calculations.

### 4.8 Ranking and labels

Sort drugs by vulnerability, lowest first. Map to three labels using two thresholds: Holds up, Uncertain, Likely weakened. Show no fake precision: labels and a relative order, not decimal scores.

### 4.9 Explanation generation

For each drug, build a small JSON of evidence (contact distance, substitution change, tolerance class, covalent flag). Send it to Gemini with a strict instruction to explain only from that evidence, in two sentences, with no outside claims. Cache every explanation to a file so the demo never waits on an API call and never changes between runs. Alternative: write explanation templates with no LLM at all. This is more reliable and a fine fallback.

## 5. Function interface

The app calls these as plain Python functions, with the inputs and outputs below.

Functions:

- get\_targets() returns the available targets and their sequences.
- get\_drugs(target) returns the drug list and each drug's structure ID.
- rank(target, mutation, drugs) returns the ranking with evidence for one or more drugs.
- scan(target, drug) returns every pocket substitution ranked by resistance risk.
- get\_heatmap(uniprot, start, end) returns the tolerance grid for a residue window.

Example rank result shape:

```json
{
  "target": "EGFR",
  "mutation": {"position": 790, "from": "T", "to": "M"},
  "ranked": [
    {"drug": "osimertinib", "label": "holds_up", "order": 1,
     "evidence": {"contact_distance": null, "covalent_residue": 797,
                  "tolerance_class": "benign"},
     "explanation": "..."}
  ],
  "heatmap_window": {"start": 785, "end": 796}
}
```

Return plain dictionaries with this shape, so the Streamlit page and any test script can use the same results.

## 6. Frontend design

These components become sections of one Streamlit page: columns for the layout, a 3D component, and a Plotly chart.

Components:

- **App shell and state:** one page, a small amount of state (selected target, mutation, drugs, results).
- **InputPanel:** target select, mutation field with validation, drug checkboxes, Rank button.
- **StructureViewer:** the 3D view with protein, ligand and highlighted residue.
- **RankedList and DrugCard:** label, reason, click to focus the viewer.
- **Heatmap:** residue by amino acid grid with the mutated position outlined and contact dots.
- **API client:** one small module that calls the endpoints.

How the mockup maps to data:

- Input panel (left): targets, drugs and mutation from the API.
- 3D view (center): structure files plus the contact map and mutated residue.
- Ranked candidates (right): the ranked array with labels and explanations.
- Heatmap (bottom): the tolerance grid plus contact residues.

Library choices for the pieces:

- **3D:** py3Dmol through stmol shows the protein, the drug and the mutated residue in one view. Confirm what click handling it supports before promising it in the demo (verify).
- **Heatmap:** a Plotly heatmap gives hover tooltips with little code.
- **Layout and styling:** Streamlit columns and containers, plus a little CSS to get close to the mockup.
- **Accessibility:** real labels, enough text contrast, and do not rely on color alone for the heatmap classes (the mockup also uses text labels).

## 7. The full tech stack

The stack is Streamlit for the interface and Python libraries for the analysis, so everything runs in one language.

**Interface**

- Streamlit for the whole page: input panel, results and layout.
- py3Dmol through stmol for the 3D view (verify).
- Plotly for the heatmap.
- Streamlit caching for the precomputed demo results.

**Analysis**

- Python 3.11 for all the analysis modules.
- Biopython (Bio.PDB) for reading structures and finding contacts.
- RDKit for handling the drug molecule (identify ligand atoms, optional 2D drawing).
- NumPy and pandas for features, the AlphaMissense extract and the validation table.

**AI explanation layer**

- Gemini API through Google's Python SDK (your current choice, since no Claude API payment is set up). Alternative: no LLM at all, using explanation templates. Cache outputs in files.

**Data sources**

- RCSB Protein Data Bank for structures.
- UniProt for sequences and residue numbering.
- AlphaMissense predictions (Google DeepMind) for the tolerance prior.
- Literature (and optionally ChEMBL, BindingDB or CIViC) for the validation table. Check each source's license and access terms (verify).

**Stretch tools (only if time allows)**

- AutoDock Vina to dock a drug into the mutant pocket and compare with wild type.
- FoldX or Rosetta for ddG estimates (license terms apply, and they are heavy; verify).
- OpenMM for short simulations (very likely out of scope).
- scikit-learn to train a simple model on known resistant and sensitive pairs.

**Dev and delivery**

- Git and GitHub with a shared repo and branches per module.
- Jupyter for prototyping (your evidence-pipeline notebook already works).
- A Python virtual environment or uv for dependencies.
- Hosting: run locally for the demo, or deploy the Streamlit app if time allows (for example Streamlit Community Cloud; verify).

**Why Streamlit:** VariantLens is already built in it, so its code carries over directly and everything stays in Python. The cost is less layout control and limited click interaction, so the screen will approximate the mockup rather than match it exactly. Keep the analysis in plain Python modules and treat Streamlit as a thin layer on top.

## 8. Suggested project structure

```
project/
  app.py                   # Streamlit page: layout, inputs, calls the modules
  analysis/
    structure.py           # load structure, residue numbering map
    contacts.py            # contact analysis
    features.py            # size, charge, hydrophobicity
    tolerance.py           # AlphaMissense lookup
    scoring.py             # vulnerability score, labels, scan mode
    explain.py             # Gemini or templates, with cache
  data/
    structures/            # PDB files
    egfr_alphamissense.csv
    drugs.json
    validation.csv
    explanations_cache.json
  tests/
  notebooks/               # prototyping, including the VariantLens notebook
  README.md
```

Keep the analysis modules free of Streamlit code, so they can be tested in a notebook and called from app.py.

## 9. Build plan, in dependency order

The phases below are ordered by what depends on what. Stretch the time to fit the length of your event.

1. **Setup:** repo, environments, accounts, folder structure. Done when everyone can run a hello-world API and a hello-world page.
2. **Data preparation:** download structures, extract the EGFR AlphaMissense rows, draft the drug table and the validation table. Done when files load from code and residue 790 checks out as threonine.
3. **Core analysis:** contacts, substitution features, tolerance lookup, scoring. Done when T790M produces a ranking in a notebook.
4. **Validation pass:** run the validation table, record the results honestly. Done when you have a small results table and a one-sentence summary.
5. **API:** wrap the modules in one function the app calls, such as rank(target, mutation, drugs). Done when it returns the result for T790M.
6. **Frontend core:** input panel, ranked list, call the ranking function. Done when clicking Rank shows the list.
7. **3D viewer and heatmap:** the two visual pieces. Done when both react to the selected drug and mutation.
8. **Explanations and polish:** cached explanations, loading and error states, copy edits. Done when the demo path is smooth.
9. **Demo hardening:** precompute the demo cases, test offline, rehearse. Done when the demo runs without the network.
10. **Pitch:** slides, script, backup recording. Done when you can present in the time limit.

A flow diagram of this plan appears below.

&#91;embedded content: build flow · 5 stages, 4 gates\]

Each gate repeats the done-when test from the phase list above.

Splitting among teammates (adjust to your team): one person on data and analysis modules, one on API and integration, one on the frontend and viewers, one on validation, pitch and slides. Keep module boundaries clean so people can work in parallel.

## 10. Validation plan in detail

1. **Build the table:** for EGFR, list drug and mutation pairs with known outcomes from published literature. Examples to look for (verify each with a citation before including it): T790M against gefitinib and erlotinib (resistant), osimertinib against T790M (still effective), C797S against osimertinib (resistant).
2. **Include negatives:** add mutations that are not known to cause resistance, so the tool is tested for false alarms as well as hits.
3. **Run untuned first:** record how the hand-set scoring does before any adjustment.
4. **Report simply:** a small table of correct and incorrect calls, and the plain count. Small numbers are fine if you are honest about them.
5. **Hold out a case:** keep at least one pair out of any tuning and use it as a final check.
6. **Test the tolerance idea separately:** compare results with and without the AlphaMissense factor. If it helps, say so. If it does not, say that too and explain why; an honest negative finding is still a good result.

## 11. Other ways to design and implement this

- **Scoring:** (a) the transparent heuristic above, (b) a small machine learning model on known pairs (needs more data than you may have), (c) physics-based ddG or docking (more accurate in principle, much heavier). Start with (a) and mention (b) and (c) as the roadmap.
- **Mutant structure:** use an experimental mutant structure where one exists (such as the T790M osimertinib structure), or model the mutation in place with a tool like FoldX, Rosetta or PDBFixer.
- **Data layer:** files (recommended) versus SQLite versus a hosted database. Files win for speed here.
- **Front end:** Streamlit (chosen) versus a single static page with precomputed results, which is the safest demo backup.
- **Scope:** one target with several drugs (recommended), versus two targets to show generality. A second target is a good stretch goal if the first works.
- **Explanations:** LLM text versus templates. Templates are consistent and cannot hallucinate.

## 12. Risks and fallbacks

- **The scoring does not match the known cases.** Fallback: present it as a prioritization prototype with an honest accuracy statement, and show the evidence view (contacts and tolerance) as the real value.
- **Residue numbering mismatch.** Fallback: add the explicit mapping check early and a visible warning in the UI.
- **3D viewer takes too long.** Fallback: a static rendered image of the structure for the demo, with the live viewer as a bonus.
- **API or network fails during the demo.** Fallback: precomputed results bundled with the frontend and a recorded backup demo.
- **Gemini limits or errors.** Fallback: cached explanations or templates.
- **Data license questions.** Fallback: check terms early, cite sources on a slide, and ship only small derived extracts.
- **Overclaiming.** Keep the language to prioritization, and state the limits listed in the plan above.

## 13. Pitch and demo script, mapped to the judging criteria

A three-minute shape (adjust to the time limit):

1. **Problem (30 seconds):** resistance mutations make drugs fail, and testing candidates in the lab against every mutant is slow and costly. (Problem-market fit)
2. **Idea (30 seconds):** a computational triage step that flags fragile candidates before the lab. (Innovation)
3. **Live demo (90 seconds):** enter T790M, tick three drugs, click Rank, show the 3D view, the ranked list and the heatmap, and explain why osimertinib holds up while the first-generation drugs weaken. (Prototype quality, execution)
4. **Proof (20 seconds):** the validation result on known cases, stated honestly. (Execution)
5. **Path forward (10 seconds):** more targets, better scoring, partnership with drug discovery teams. (Potential to become new technology)

Teamwork: mention who built which module. Pitch delivery: rehearse the demo path until it takes the same time every run, and keep a backup recording.

## 14. Setup checklist

- GitHub repository with all teammates added
- Python 3.11 installed; environment created
- Gemini API key (store it in an environment variable, never in the repo)
- A Streamlit Community Cloud account (only if you will host the app; verify)
- Local copies of the PDB files and the EGFR AlphaMissense extract
- A shared folder or doc for the validation table and citations
- A short README with run instructions so any teammate can start the app

## 15. Questions to settle together next

- Confirm EGFR as the target and the three starting drugs
- Choose the exact structures for each drug and check their numbering
- Confirm Streamlit as the stack
- Decide whether to use Gemini or templates for the explanation step
- Agree who owns which module

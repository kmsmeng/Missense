# Drug Resistance Triage Tool: Project Plan

Kiran Malla · USM Hackathon 2026, Bio track ("Decode Life. From code to cure.") · v3, 8 Nov 2026

**Two days to the expo.** Scope is cut to match — see the Two-Day Build Plan below. The LLM explanation layer is removed in favour of deterministic templates.

UI mockup (single-screen layout, 3D hero, mutation × drug matrix): https://claude.ai/artifact/JLwe4ZhD1WuQg3C6G9EnBg

---

## What changed from v1

v1 was broadly right about the problem and wrong about several facts around it. The corrections below are load-bearing — a judge with pharma or computational chemistry background would catch each one.

| v1 said | Correct version |
| --- | --- |
| Labs test resistance with X-ray crystallography | Crystallography gives structure, not resistance. Resistance is measured by activity: enzymatic IC50 panels, cell assays, viral passaging. Crystallography explains a mechanism after the fact |
| Labs run all ~10,000 mutations; it takes months to years | Nobody attempts that. Teams test roughly 20 — the published ones plus the gatekeeper. Everything else goes unexamined until a patient relapses |
| The computational alternative is molecular dynamics, days to weeks on a cluster | Nobody uses plain MD for this. The method is alchemical free energy perturbation (FEP), roughly a GPU-day of compute per mutation. The problem is not duration, it is that you cannot run it hundreds of times |
| Single-mutation lookup is the MVP, scan is a stretch goal | Inverted. Scan is the product; single-mutation is the drill-down. A lookup tool requires the user to already know which mutation matters, which is the thing they do not know |
| One drug at a time, ranking as a bonus | The mutation × drug matrix is the primary output. Cross-drug comparison is where the decision lives |
| Tolerance prior (AlphaMissense) is the second signal | Tolerance is one of three components of a broader **reachability** axis, alongside codon distance and observed frequency |

**Positioning also changed.** v1 implicitly claimed to replace expensive simulation. v2 claims to decide where expensive simulation gets pointed. That is honest, defensible, and makes the incumbent a complement rather than a competitor we cannot beat.

---

## One-liner

Given a drug target and a set of candidate compounds, the tool scans every substitution in the binding pocket and returns a ranked shortlist of the mutations most likely to cause resistance — then shows which candidates survive them and which do not. It prioritises what goes to expensive validation. It does not replace validation.

---

## The problem

A targeted drug can work and then stop working, because the target itself changes. A single amino acid substitution in the binding site weakens the drug's grip and the patient relapses.

**Anchor case for the pitch.** Imatinib (Gleevec) turned chronic myeloid leukemia from fatal into manageable. Patients then began relapsing on a single substitution at the gatekeeper residue of BCR-ABL: T315I. It resists imatinib, nilotinib and dasatinib. Ponatinib, approved in 2012, was the first to cover it — roughly a decade and a second full development programme because one residue changed. The pattern repeats: gefitinib defeated by T790M, then osimertinib (designed to beat T790M) defeated by C797S.

**Why it is not caught earlier.** A 500-residue kinase has about 10,000 possible single substitutions; several hundred of them sit in or touching the pocket. FEP predicts resistance well — around 88% classification accuracy on a benchmark of 144 Abl kinase mutants — but at roughly a GPU-day each, and behind a licence most labs do not have. Deep mutational scanning can cover near-all single mutants in one pooled experiment, but it is months of specialist work per target-drug pair, not something run during a programme.

So the gap is not accuracy. It is coverage. Teams test the twenty mutations someone already published and get surprised by the rest.

---

## Scope

**v1 covers: ATP-competitive small-molecule kinase inhibitors in oncology.**

Say the boundary out loud in the pitch — naming it is what moves Problem Identification from the "vague or assumed" band to the top band.

Why this class:

- Resistance needs a replicating population under selection — tumour clones, viruses, bacteria. A drug hitting a host enzyme in a non-oncology indication has a pharmacogenomics problem, not a resistance problem.
- Kinases have the richest ground truth: known resistance mutations, solved co-crystal structures, published DMS data across the kinome.
- The existing VariantLens work is human-protein oriented and transfers directly.

**Explicitly out of scope:** allosteric and bypass resistance, efflux pumps, target amplification, pathway rewiring, multi-residue mutations, biologics, sensitising mutations, and everything outside oncology.

**Expansion line for the Impact criterion:** the same architecture applies to antimicrobial resistance and antivirals with a different structure set.

---

## Why the drug is required

Resistance is not a property of a mutation. It is a property of a mutation paired with a specific molecule.

The proof sits in the demo data: T790M destroys gefitinib and erlotinib and barely dents osimertinib, which was designed to bind past the gatekeeper. Same protein, same substitution, opposite verdicts.

This means a drug-free scan cannot answer the question. It can produce a weaker, drug-agnostic output — pocket residues that are both drug-contacting and mutation-tolerant are resistance-prone for any inhibitor binding there — and that is worth keeping as a fallback mode when no co-crystal exists. But it ranks positions, not candidates, and it cannot produce a decision.

**Demo beat built on this:** scan EGFR with gefitinib and osimertinib together, show T790M ranked 1st for one and far down for the other, and say: *same mutation, same protein, one drug dies and one survives — which is why this cannot be answered without naming the drug.*

---

## Scoring: two axes

```
resistance_risk(mutation, drug) = disruption(mutation, drug) × reachability(mutation)
```

Either factor near zero sends the risk to zero. A mutation that destroys binding but requires three nucleotide changes, or that kills the protein's own function, will never appear in a patient.

### Axis 1 — Disruption (drug-specific, recomputed per drug)

```
disruption = contact_weight × property_change
```

- `contact_weight` — from minimum distance to the ligand and heavy-atom contact count at that residue, for that drug's structure.
- `property_change` — side-chain volume difference, charge class change, hydrophobicity change (Kyte-Doolittle). Combined with a small hand-set weighting that can be explained on a slide.
- **Covalent override:** if the drug forms a covalent bond at a specific residue (osimertinib to C797), a mutation at that residue goes straight to maximum disruption.

### Axis 2 — Reachability (drug-independent, computed once per protein)

Three components, none of which require training:

- **Codon distance.** From the wild-type codon, how many nucleotide changes does this substitution need — one, two, or three? Single-nucleotide-reachable substitutions dominate what appears in patients; T315I and T790M are both one. This is a lookup table and about twenty lines of Python, and it is the cheapest real signal in the whole project.
- **Observed frequency.** Has this substitution been seen in tumour sequencing? A prior from public cancer mutation data.
- **Functional tolerance.** Would the protein still work? AlphaMissense score inverted — a mutation the protein tolerates scores high here, a damaging one scores low. This is the heuristic v1 already had, and it remains the main thing validation must test.

**Architecture consequence:** scanning four drugs is one reachability pass plus four disruption passes, not four full scans. Worth saying to a technical judge — it shows the structure of the problem was understood rather than looped over.

### Output shaping

Store results as `{mutation: {drug: score}}`, not a flat list per drug. All three views fall out of that one object:

1. **Per drug** — which mutations threaten this compound
2. **Across drugs** — which mutations threaten the most compounds
3. **Aggregated** — which compound survives best (the column totals)

### The cross-drug reading

Once every candidate is scanned, each high-reachability mutation falls into one of three buckets:

| Pattern | Meaning | Action |
| --- | --- | --- |
| Breaks **all** candidates | Shared escape route across the whole series | Programme-level warning: a different chemotype is needed, not a better analogue |
| Breaks **some** candidates | A discriminator | This is what picks the lead |
| Breaks **none** | Not a problem | Ignore, even though it is reachable |

The top row is the most valuable output the tool can produce. "All four of your candidates die to the same single-nucleotide change" is worth more than any ranking, and it should be the headline alert in the UI.

---

## Alternatives, and where we sit

Learn this table. The rubric rewards naming what people use today and punishes pretending alternatives do not exist.

| What exists | What it does | Where it stops |
| --- | --- | --- |
| Wet-lab mutant IC50 panels | Measures resistance directly | One mutant at a time; you must already know which to test |
| Deep mutational scanning | Near-all single mutants in one pooled experiment | Months of specialist work per target-drug pair |
| FEP / alchemical free energy | ~88% resistance classification on 144 Abl mutants | ~a GPU-day per mutation; licensed; cannot cover hundreds |
| Schrödinger's resistance workflow | Genetic model prioritises mutations, then FEP scores them | Commercial, enterprise-priced; the closest direct competitor |
| mCSM-lig and similar ML predictors | Fast structure-based ΔΔG, published since 2016 | Predicts binding change only; silent on whether a mutation can occur |

**Three honest claims, and no more than three:**

1. **The combination.** Most published predictors answer only "does this break binding." Schrödinger pairs physics with a genetic model — evidence the combination is right, not that ours is redundant, because theirs is behind an enterprise licence.
2. **The product shape.** Existing work returns a score for a mutation you already chose. Nothing takes "here is my target and my candidates" and returns "advance these, drop these, test these twenty first."
3. **Accessibility.** The accurate method needs a licence and a cluster. The free predictors answer half the question. The gap is a free, usable tool for people who currently do nothing systematic.

**When challenged:** "We are not claiming better physics than FEP — FEP is more accurate than anything we will build. We are claiming you cannot run FEP five hundred times, and today the alternative is testing the twenty mutations someone already published."

---

## Who it is for

**User:** a computational or medicinal chemist who has picked a target and is choosing between lead compounds. In big pharma that is a CADD group; in a 30-person biotech it may be the only computational person; in academia a postdoc in a kinase or structural biology lab.

**Buyer, in order of realism:**

- *Academic and non-profit labs* — no budget, but reachable, will actually try it, and generate papers that give credibility. The hackathon-realistic market.
- *Small and mid-size biotechs* — have money, no Schrödinger licence, and one resistance surprise can end the company. The best paying customer.
- *Large pharma* — already have FEP and a CADD team. Not the first customer, and claiming otherwise invites challenge.

---

## Business

"Sell it to pharma" is not plausible for a student team and an entrepreneurship judge knows it. Enterprise procurement for computational chemistry runs on validation dossiers and multi-year cycles.

**The wedge:** start where nobody is selling. Academic kinase labs do nothing systematic today — a free triage tool competes with nothing, not with an enterprise licence.

**Why that is strategically sound, not just easier:** every target a user runs produces a prediction, and some get tested experimentally. That feedback loop attacks the field's real bottleneck — the shortage of experimental data across diverse proteins. The asset being built is the dataset, not the model.

**Path to sustain:**

1. Free tool, academic labs, kinase targets. Goal is usage and prediction logs, not revenue.
2. Partner with one DMS lab: they generate ground truth at scale, we get validation data and a co-authored paper. This is the credibility unlock and it is achievable from a university.
3. Paid tier for biotechs: private targets, batch runs, compound libraries. Priced well below an enterprise licence.
4. Expand to antimicrobial resistance, where funding is public-health rather than commercial.

**Non-dilutive funding, worth naming:** NIH and NSF fund this kind of tool through SBIR/STTR, and AMR has dedicated lines. "We have a grant path, not just a sales path" is a credible sustainability answer from a student team.

**The honest risk, if asked:** ranking quality is unproven. Mitigation is that a wrong ranking costs a wasted FEP run, not a failed trial — the downside is bounded, which is exactly why triage is the right product shape for an unvalidated model.

---

## Validation

**Frame it as retrospective recovery, unprompted.** This is not a validated prospective predictor. Schrödinger's own published workflow is presented the same way — applied retrospectively to gefitinib and osimertinib, recovering 4 of 11 and 7 of 19 known binding-site mutations. Those numbers set a realistic bar: the state of the art with enterprise physics recovers a minority of known mutations and that is still considered useful.

**Demo cases — ground truth already famous, so a judge can verify on the spot:**

| Target | Drug | Must surface | Why it is a good demo |
| --- | --- | --- | --- |
| BCR-ABL | Imatinib | T315I | The textbook case; gatekeeper, single nucleotide |
| EGFR | Gefitinib | T790M | Same gatekeeper logic, different kinase — shows generality |
| EGFR | Osimertinib | C797S | A drug designed to beat T790M, then beaten itself |

**Method:**

1. Build the table: drug-mutation pairs with known outcomes from literature, each with a citation (verify every one before including it).
2. Include negatives — mutations not known to cause resistance — so false alarms are tested too.
3. Run untuned first and record it. Do not tune until scores match perfectly; that is overfitting and judges notice.
4. Hold out at least one pair from any tuning as a final check.
5. **Test the reachability axis separately.** Run with and without it. If it helps, say so. If it does not, say that too — an honest negative is still a result, and it is the most interesting experiment in the project.
6. Report plainly: a small table of correct and incorrect calls. Small numbers are fine if honest.

**For a technical judge, have ready:** why not just run FEP; what happens with no crystal structure; how you would validate prospectively given funding; and whether the score is symmetric (predicting A→B and B→A should give opposite signs — a cheap check that signals competence).

---

## Interface

Single screen, no page scroll. Scrolling happens inside cards. See the mockup link at the top.

- **Header + funnel strip:** 10,032 possible → 487 in the pocket → 14 flagged. The arithmetic is the pitch, so it is the first thing read. Programme-risk alert sits on this strip.
- **Left column:** scan setup (target, scope, candidate checkboxes) and the two-axis scatter — disruption against reachability, with a labelled threat zone and one annotated dot showing a mutation being filtered out for needing three DNA changes. Small, but it is the only place the differentiator is visible.
- **Centre, the hero:** the 3D structure, auto-rotating, drug in the pocket, selected mutation highlighted. Roughly 45% of the screen. This is what catches an eye at an expo table.
- **Right column:** the mutation × drug matrix. Mutations down, candidates across, a reachability chip on each row (it is a property of the mutation, not any drug). Cells are ✕ broken / ∼ weakened / · holds, with colour backing the glyph rather than carrying meaning alone. Verdict strip at the bottom turns columns into the candidate ranking. Rows scroll.
- **Bottom strip:** pocket-wide heatmap for the selected drug, coloured by **combined risk score** — not by protein tolerance. Dark red always means danger, with nothing to translate. (v1 coloured by tolerance, which inverted the meaning: green cells were the threats.)

**Streamlit reality check.** Layout control is limited, so the screen will approximate the mockup rather than match it. Keep analysis in plain Python modules and treat Streamlit as a thin layer. py3Dmol through stmol renders a real PDB structure with cartoon styling, residue highlighting by number, and a spin option — set an explicit pixel height for the component (verify click handling before promising it in the demo).

---

## Biology primer: terms you will see

- **Target protein** — the protein a drug acts on (EGFR, a kinase involved in some lung cancers).
- **Ligand / drug** — the small molecule sitting in the pocket.
- **Binding pocket** — the cavity where the drug binds; the residues lining it matter most.
- **Residue** — one amino acid, identified by position number (790).
- **Missense mutation** — one amino acid swapped for another. T790M = threonine at 790 becomes methionine.
- **Gatekeeper residue** — at the entrance to the back of a kinase pocket. T790 in EGFR. A bulkier residue there crowds drugs out.
- **Hinge** — the strand many kinase drugs anchor to; M793 in EGFR.
- **Covalent inhibitor** — forms a permanent bond. Osimertinib bonds to C797, which is why C797S resists it.
- **Resistance mutation** — keeps the protein working while weakening the drug.
- **ΔΔG** — change in binding energy from a mutation. Accurate ΔΔG is the expensive route; we use cheaper signals.
- **FEP** — alchemical free energy perturbation, the accurate computational method. Roughly a GPU-day per mutation.
- **DMS** — deep mutational scanning, the pooled wet-lab experiment covering near-all single mutants.
- **AlphaMissense score** — 0 to 1 for how likely a mutation damages the protein's function. Cutoffs roughly: below 0.34 likely benign, above 0.564 likely pathogenic (verify).

---

## Architecture

Four layers, same as v1:

1. **App (Streamlit)** — input panel, 3D viewer, matrix, heatmap.
2. **Service layer (plain Python functions)** — takes a request, runs the analysis, returns structured results.
3. **Analysis modules (Python)** — structure loader, contact analyser, substitution features, reachability, scorer.
4. **Data store (plain files)** — structures, AlphaMissense extract, codon table, drug table, validation table.

Files, not a database. For one or two targets, files are faster to build, easy to inspect, easy to ship.

### Module list

```
project/
  app.py                   # Streamlit page: layout, inputs, calls the modules
  analysis/
    structure.py           # load structure, residue numbering map
    contacts.py            # contact analysis per drug
    features.py            # size, charge, hydrophobicity → property_change
    reachability.py        # codon distance + tolerance  ← NEW
    scoring.py             # two-axis score, scan loop, matrix assembly
    reasons.py             # f-string templates over the evidence dict
  data/
    structures/            # PDB files
    egfr_alphamissense.csv
    codon_table.json       # ← NEW
    drugs.json
    validation.csv
    demo_cache.json        # precomputed scan results for the demo
  notebooks/
  README.md
```

### Why templates, not an LLM

The evidence *is* the explanation. Everything a reader needs is already computed:

```python
def reason(ev):
    bits = []
    if ev["covalent_hit"]:
        bits.append(f"removes the cysteine {ev['drug']} bonds to")
    elif ev["volume_delta"] > 20:
        bits.append(f"adds {ev['volume_delta']:.0f} Å³ at a residue "
                    f"{ev['contact_distance']:.1f} Å from the drug")
    else:
        bits.append(f"loses contact at {ev['contact_distance']:.1f} Å")
    bits.append(f"{ev['codon_changes']} nucleotide change"
                f"{'s' if ev['codon_changes'] > 1 else ''}")
    bits.append(f"protein {'tolerates' if ev['tolerance'] > 0.5 else 'struggles with'} it")
    return "; ".join(bits).capitalize() + "."
```

Deterministic, cannot hallucinate, no API key, no network on demo day, reads identically every rehearsal. An LLM layer here would be slower, riskier, and no clearer.

Keep analysis modules free of Streamlit code so they can be tested in a notebook.

### Function interface

- `get_targets()` → available targets and sequences
- `get_drugs(target)` → drug list with structure IDs
- `scan(target, drugs)` → the full mutation × drug matrix, ranked — **the primary call**
- `get_heatmap(target, drug, start, end)` → risk grid for a residue window

`scan()` carries the evidence dict and the templated reason inline on every cell, so there is no second call.

Example `scan` result shape:

```json
{
  "target": "EGFR",
  "scanned": 487,
  "flagged": 14,
  "drugs": ["gefitinib", "erlotinib", "osimertinib", "compound_7a"],
  "mutations": [
    {
      "name": "T790M", "position": 790, "from": "T", "to": "M",
      "reachability": {"score": 0.81, "codon_changes": 1, "observed": true,
                       "tolerance_class": "benign"},
      "by_drug": {
        "gefitinib":   {"disruption": 0.88, "risk": 0.71, "label": "broken"},
        "osimertinib": {"disruption": 0.12, "risk": 0.10, "label": "holds"}
      }
    }
  ],
  "verdicts": [
    {"drug": "compound_7a", "rank": 1, "breaks": 2, "label": "holds_up"}
  ],
  "program_risk": ["L718Q"]
}
```

---

## Two-day build plan

### Hour zero: build the stub first

Before any real analysis, write `scan()` returning **hardcoded, realistic data** in the exact final JSON shape. Thirty minutes of work, and it unblocks everything:

- The UI can be built against it immediately, in parallel with the analysis
- You have a demoable artefact from hour one, so you are never at risk of having nothing
- The data shape is locked, so the analysis and the UI cannot drift apart
- If the analysis slips, the demo still runs — honestly labelled as example data, which the mockup already does

This is the single highest-leverage half hour in the whole two days. Do it before anything else.

### Blocks

| Block | Hours | Work | Gate — do not move on until |
| --- | --- | --- | --- |
| **0** | 0.5 | Repo, env, `scan()` stub with fake data in final shape | Stub returns the matrix object |
| **A** | 3–4 | Data prep: 2 structures, numbering check, AlphaMissense extract for EGFR, codon table | **Residue 790 asserts as THR in the loaded structure** |
| **B** | 4 | Core scoring in a notebook: contacts → features → reachability → scan | T790M and C797S both land in the top 5 for the right drugs |
| **C** | 4 | Streamlit: setup panel, funnel strip, matrix, verdict row | Clicking Scan shows the real matrix |
| **D** | 3 | py3Dmol structure view + Plotly heatmap | Both render and react to selection |
| **E** | 3 | Precompute to `demo_cache.json`, test with wifi off, write and rehearse pitch | Five clean run-throughs under 3:00 |

Rough shape: Block 0 + A + B today, C + D + E tomorrow.

**Block E is not optional.** If the clock slips, cut Block D — the 3D viewer — not E. A rehearsed pitch with a 2D demo beats a beautiful spinning protein you present badly. The mockup's structure panel can show a static rendered PNG and almost nobody will notice.

### Cut for two days

Relative to the four-tier plan this replaces:

- **LLM explanations** → f-string templates (above)
- **Observed-frequency component** → drop the cBioPortal API call; use a small hardcoded list of known EGFR mutations as a binary flag, or run reachability on codon distance × tolerance alone and say so. The API integration is not worth half a day.
- **Second target (BCR-ABL / T315I)** → stretch goal only. Keep the Gleevec story in the pitch as the *problem* narrative; the demo stays EGFR.
- **Arbitrary PDB input, CSV export, tests folder, deployment** → all out. Run locally.
- **Ablation study** → run the one comparison (with and without the tolerance factor) only if Block B finishes early. Otherwise report the untuned result and say the ablation is next.

### Working with Claude Code

- **Fix the function signatures before generating any module.** Hand it `structure.py`, `contacts.py`, `features.py`, `reachability.py`, `scoring.py` as stubs with docstrings and type hints, then fill them one at a time. Modules generated independently against a fixed interface compose; modules generated conversationally drift.
- **One module per session**, tested in the notebook before moving on. Do not let it write the whole pipeline in one shot — you will not be able to debug it at 2 a.m.
- **Give it the real PDB file early.** Most of the pain in Block A is structure-specific (chain IDs, hetero records, altlocs, numbering offsets) and it cannot guess those.
- Keep analysis modules free of Streamlit imports so they stay notebook-testable.

### Reuse from VariantLens

Port in: the AlphaMissense lookup (this already works and saves real time — the full prediction file is large and you have already solved getting at it), the heatmap component, the Streamlit layout.

New work: drug-bound structures, per-drug contact analysis, codon distance, two-axis scoring, matrix assembly, the drug-centred interface.

### Demo-day engineering rule

Precompute results for the demo cases into `demo_cache.json`; the live app reads the cache. Nothing in the pitch depends on a computation finishing while a judge watches, or on conference wifi. Test the whole demo path with networking turned off.

---

## Tech stack

**Interface:** Streamlit; py3Dmol via stmol for 3D (verify click handling); Plotly for the heatmap; Streamlit caching for precomputed demo results.

**Analysis:** Python 3.11; Biopython (Bio.PDB) for structures and contacts; RDKit for ligand handling; NumPy and pandas.

**Explanations:** deterministic f-string templates over the evidence dict. No LLM, no API key, no network dependency.

**Data sources:** RCSB PDB for structures; UniProt for sequences (EGFR P00533, ABL1 P00519 — verify both); AlphaMissense for tolerance; literature for the validation table.

**Structures to confirm on RCSB before relying on them (verify every ID and its bound ligand):** 1M17 (erlotinib), 4ZAU (osimertinib with T790M), and an EGFR kinase domain structure with gefitinib bound.

**Stretch only if time allows:** AutoDock Vina for docking novel compounds, FoldX or Rosetta for ΔΔG, scikit-learn for a small trained model.

**Delivery:** Git and GitHub, branches per module; virtual environment or uv; run locally for the demo.

---

## Risks and fallbacks

- **Scoring does not match known cases.** Present as a prioritisation prototype with an honest accuracy statement; the evidence view (contacts, reachability) is the real value.
- **Residue numbering mismatch.** The classic trap — structures, UniProt and literature number differently. Build the check early: confirm 790 is a threonine in the loaded structure. Visible warning in the UI.
- **3D viewer eats too much time.** Static rendered image for the demo, live viewer as a bonus.
- **Network fails during the demo.** Precomputed results bundled locally, plus a recorded backup.
- **Block A overruns.** Structure wrangling is the most likely thing to eat the first day — chain IDs, hetero records, altlocs, numbering offsets. If it is still unresolved after four hours, fall back to one drug and one structure and build the matrix from the stub for the others, labelled as example data.
- **AlphaMissense licence.** The prediction set is released under non-commercial terms (verify). That is fine for a hackathon and for academic users, but it constrains the paid-tier story — check before claiming a commercial path on stage, and have a substitute tolerance signal in mind.
- **Overclaiming.** Keep the language to prioritisation. State the limits.

---

## Honest limits, stated in the pitch

- Prioritisation only; wet-lab validation is still needed
- Covers resistance from target binding-site mutations only — not efflux pumps, bypass pathways, target amplification, or patient drug metabolism
- Requires a structure with the drug bound; novel compounds need docking first, and the ranking inherits the docking's uncertainty
- We claim ranking, not calibrated numbers

---

## Pitch, mapped to the rubric

Six criteria, equally weighted, 60 points. Judges score every criterion including ones you skip, so a pitch that spends three minutes on technology scores near zero on four of six.

| Time | Beat | Criterion |
| --- | --- | --- |
| 0:00–0:20 | Team, one line each | Team |
| 0:20–0:50 | Gleevec worked, then T315I, then a decade | Problem Identification |
| 0:50–1:10 | What people do today: test twenty and hope; FEP costs a GPU-day each and needs a licence | Problem + Solution Innovation |
| 1:10–1:40 | Two axes — breaks binding × can actually happen — and why the second is the new part | Solution Innovation |
| 1:40–2:20 | Live demo: scan, matrix, T790M kills two drugs and spares two, L718Q breaks all four | Technical Execution + UX |
| 2:20–2:35 | "We showed this to N researchers; they asked for X; we built X" | User Experience |
| 2:35–2:50 | Free for academic labs → DMS partnership → paid biotech tier; grant path | Impact Potential |
| 2:50–3:00 | Close | — |

**Opening line, memorised:** *"Gleevec turned a fatal leukemia into a manageable condition. Then patients started relapsing, and the reason was one amino acid. We built a tool that finds that amino acid before the trial, not after."*

**Do not say:** molecular dynamics, X-ray crystallography, alchemical free energy, ΔΔG. Say "simulation that costs a GPU-day each," "lab testing," "how much the drug's grip weakens." Save the real vocabulary for Q&A, where using it correctly earns points.

**Rehearse with a timer until you finish at 2:45.** Decide in advance who takes technical versus business questions.

---

## Two criteria worth 20 points that cost almost no engineering

Most bio-track teams ignore both. This is the cheapest scoring opportunity available.

**User Experience** asks for evidence of user input. Show the app to two or three people in Dr. Rijal's department, write down what they said, change one thing because of it, and say so in the pitch. One sentence moves you from the middle band to the top band.

**Team** is 10 points and the first tie-breaker in the finale. If solo or near-solo, recruiting one wet-lab biology person and one design or business person is worth more points than a week of model tuning.

---

## Open decisions

Two days left, so these are now urgent rather than open.

- [ ] **Name the project.** Today. It is the largest blank on the screen and it is in the first line of the pitch. APOLLO - god of prophecy, foresight, intellectual persuit
- [ ] **Who is on the team?** Team is 10 points and the first finale tie-breaker. Even one teammate added today is worth more than any code written today.
- [ ] **Show it to two or three people in Dr. Rijal's department tomorrow**, write down what they say, change one thing. Worth several points for one conversation.
- [ ] Lock the EGFR structures and confirm their numbering — this is Block A and it gates everything
- [ ] Decide whether reachability ships with two components or three
- [ ] Check the AlphaMissense licence terms before saying anything commercial on stage

---

## Sources

- [Predicting Resistance to Small Molecule Kinase Inhibitors](https://chemrxiv.org/engage/chemrxiv/article-details/6734c88f7be152b1d0f72717) — Schrödinger's genetic model plus FEP workflow; retrospective recovery rates on gefitinib and osimertinib
- [Predicting resistance mutations using protein design algorithms and free energy calculations](https://www.doi.org/10.1038/S42003-018-0075-X) — FEP+ on 144 Abl mutants, ~88% classification accuracy
- [Prospective evaluation of structure-based simulations on kinase mutations](https://www.biorxiv.org/content/10.1101/2024.11.15.623861.full.pdf) — FEP protocol details, NanoBRET in-cell validation
- [mCSM-lig: quantifying the effects of mutations on protein-small molecule affinity](https://link.springer.com/10.1038/srep29575) — the Platinum database and the first structure-based ML predictor here
- [MdrDB: Mutation-induced drug resistance DataBase](https://www.nature.com/articles/s42004-023-00920-7.pdf) — 100,537 samples from 240 proteins; 1.36 kcal/mol resistance threshold
- [Defining the landscape of ATP-competitive inhibitor resistance residues in protein kinases](https://cris.bgu.ac.il/en/publications/defining-the-landscape-of-atp-competitive-inhibitor-resistance-re-2/) — deep mutational scanning across the kinome
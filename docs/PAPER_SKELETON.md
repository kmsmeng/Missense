# Paper skeleton and writing guide

You write the sections. This file says what goes in each one, which of our own
numbers back it up and where they live, and what *not* to claim.

Read this alongside `METHODS.md` (the technical detail) and the `experiments/`
folder (where every number came from).

---

## First: what kind of paper this is

This matters more than anything else here, so decide it before writing a word.

The obvious paper — *"we built a tool that predicts resistance mutations"* — is
**not supported by our own data**. EXP-007 showed our score does not beat
measuring distance to the drug. If we claim the tool works, a reviewer will test
that in ten minutes and the paper is finished.

The paper the evidence *does* support is:

> **Contact-based structural scoring captures only a minority of clinical
> kinase-inhibitor resistance, and EGFR makes methods of this kind look better
> than they are.**

That is a **scoping paper with a negative result at its centre**. It is less
flattering and much more defensible. It is also genuinely useful, because most
tools in this space are validated on EGFR alone and nobody has said this
plainly.

Everything below assumes that framing. If your lab wants the tool framing
instead, say so early — the structure changes completely and we would need a
lot more evidence first.

---

## Title

**What it's for:** states the finding, not the software.

**Write 3–5 candidates.** Aim for the *claim*, not the tool name. Compare:

- Weak: "APOLLO: a structural tool for triaging drug resistance mutations"
  (promises a working tool; invites the test we fail)
- Better: "Contact-based structural scoring reaches a minority of clinical
  kinase inhibitor resistance mutations"
- Also fine: "EGFR overstates the reach of structure-based resistance
  prediction"

**Don't:** put the tool name first. The tool is the method, not the result.

---

## Abstract (~200 words, written LAST)

**What it's for:** the whole paper in one paragraph.

**Write it in this order, one or two sentences each:**

1. The problem — resistance mutations appear faster than they can be tested.
2. What we did — built a structural score, tested it on three targets (two
   human kinases and a bacterial RNA polymerase) against measured and clinical
   data.
3. The positive result — pocket selection works (75% vs 58%).
4. The negative result — only 13 of 89 clinical imatinib-resistance mutations
   are even inside the drug's contact zone; and inside the pocket our score did
   not beat simple distance.
5. The boundary, stated as a prediction that held — where resistance *is*
   contact-based, the same code reaches 22 of 25 (RpoB/rifampicin). The method
   has a scope, and the scope is testable.
5. The interpretation — EGFR's resistance happens to be the kind this method
   models, so testing on EGFR alone hides the boundary.
6. What follows — the limits of contact-based scoring, and where the next gain
   has to come from.

**Don't:** write this first. You will promise something the results don't
deliver.

---

## 1. Introduction (~600 words)

**What it's for:** why anyone should care, and what question you're answering.

**Write, in order:**

- **The clinical problem.** A targeted drug works, then stops working, because
  the target mutates. Name the examples: EGFR T790M in lung cancer, BCR-ABL
  T315I in CML. *(Citations 1, 2 in `METHODS.md` §6 cover T790M. For T315I use
  reference 6.)*
- **Why you can't just test everything.** A kinase domain has thousands of
  possible single-amino-acid changes. Say roughly how many — our funnel number
  for EGFR is **22,990 possible substitutions** (1,210 residues × 19). You
  cannot put all of them in a lab assay. So you need to prioritise.
- **What people do now.** Structural reasoning: if a mutation sits where the
  drug touches the protein, and changes the chemistry there, it probably
  weakens binding. This is the standard intuition.
- **The gap you are addressing.** Two parts, and be explicit:
  1. These methods are nearly always demonstrated on EGFR.
  2. They are rarely compared against a trivial baseline.
- **Your question.** Something like: *how much of real, clinically observed
  resistance can a contact-based structural score actually reach, and does the
  score add anything over proximity alone?*

**Don't:** oversell what's new. The scoring approach is not novel. What's new is
testing it honestly on a second target and against a baseline.

---

## 2. Methods (~900 words)

**What it's for:** enough detail that someone could rebuild it.

Good news: this section is mostly already written. **`METHODS.md` is the source
— condense it, don't rewrite it.**

**Cover these, in order:**

### 2.1 Inputs
Three things that must agree, and why that matters:
- UniProt sequence — the numbering ruler
- A crystal structure of the drug bound to the target — geometry only
- The coding DNA (MANE transcript) — for codons

Say that we check the structure's numbering against UniProt and refuse to
proceed if they don't line up. *(`METHODS.md` §1.3.)* Mention the ABL1 isoform
trap — 1a vs 1b differ by 19 residues, and the clinical literature uses 1a.

### 2.2 The score
Write out the two axes and what multiplying them means:

```
risk = disruption x reachability

disruption   = contact_weight x property_change x anchor x exposure
reachability = codon_factor x viability_factor
```

Explain in words: *disruption* asks "would this change hurt the drug's grip",
*reachability* asks "can DNA produce this, and would the protein still work".
Either near zero makes the risk near zero.

Then one short paragraph per factor. **All constants and their justification
are in `METHODS.md` §2.1–2.6 with [verified]/[standard]/[judgement] tags —
carry those tags into the paper.** Honesty about which numbers are guesses is a
strength, not a weakness.

### 2.3 Catalytic residue detection
This is your cleanest methodological contribution, so give it real space.
- The three sequence motifs and the geometric rule *(`METHODS.md` §2.5)*
- **Why spacing is what makes it work**, not the motifs alone
- The validation: 15 kinases, 44 of 45 residues *(EXP-004)*

### 2.4 Validation data
- EGFR: the published deep mutational scan *(EXP-002; reference in
  `make_dms_reference.py`)*
- ABL1: the published imatinib-insensitive list, 89 mutations *(reference 6)*
- **The baselines: distance and atom count** *(EXP-007)* — explain why a
  baseline is necessary

**Don't:** hide the hand-set constants. Tag them and move on.

---

## 3. Results (~900 words)

**What it's for:** the numbers, with no interpretation. Interpretation goes in
the Discussion.

Write these as separate subsections. Put the sample size next to *every*
number — this is the single most important habit in this section.

### 3.1 Pocket selection has signal
Your strongest positive result.
- 75% of measured variants at pocket positions are resistant
- against 58% across all well-powered variants
- n = 40 / 468
- *(EXP-002)*

### 3.2 The score does not beat distance
Report the table as it stands. Do not soften it.

```
  population              n  distance   atoms  |  property  disruption    risk
  all                    40    +0.111  +0.078  |    +0.066      +0.144  +0.053
  reachable (1 nt)       34    +0.171  +0.202  |    -0.068      +0.000  -0.040
```

State plainly that on the reachable row the baselines do at least as well as
everything we built. **Then immediately state that at n = 34 none of these is
significant, including distance.** Both halves, or it's misleading. *(EXP-007)*

### 3.3 Most clinical resistance is outside the contact zone
The ABL1 result, your most important finding.
- 13 of 89 published imatinib-insensitive mutations are within 4 Å of the drug
- 4 of 89 are flagged; 4 of 13 among those reachable
- the missed ones sit 9–17 Å away
- *(EXP-006)*

### 3.4 Catalytic residues can be detected from sequence
- 15 kinases, 44 of 45 residues correct
- detection reproduced the hand-curated EGFR list exactly, changing no score
- **it corrected two positions we had taken from the literature** — SRC K295
  (chicken numbering; human is K298) and PDGFRA D842 (the DFG aspartate is
  D836; D842 is the resistance mutation)
- it abstains rather than guessing — the αC-out structure case
- *(EXP-004)*

### 3.5 Things we tried that didn't work
A short subsection, and worth having. It shows the method was tested, not just
built.
- AlphaMissense as a tolerance prior: calls 402 of 418 pocket substitutions
  damaging, so it suppresses every known resistance mutation *(check_tolerance)*
- Reweighting the property term on the DMS: best grid looked better but was
  fitted to the same 40 points it was scored on *(EXP-003)*

**Don't:** interpret here. Save "this means…" for the Discussion.

---

## 4. Discussion (~800 words)

**What it's for:** what the numbers mean, and what follows.

**Write these, in this order:**

### 4.1 EGFR flatters this class of method
Your central argument. Make it carefully:
- EGFR resistance is dominated by a gatekeeper blocking the drug (T790M) and
  loss of a covalent anchor (C797S) — both are *contact* mechanisms
- Imatinib resistance is dominated by mutations that change the protein's
  *shape* so the drug no longer fits the conformation it needs — these don't
  touch the drug at all
- A contact-based method therefore looks strong on EGFR and weak on ABL1, and
  **that difference is about the biology, not about the tool's quality**
- So validating on EGFR alone hides the boundary

This is the paragraph a reader will remember. Spend time on it.

### 4.2 What the method can and cannot reach
State the scope as a claim: it prioritises substitutions that break a drug *by
disrupting a contact the drug makes*. List what is outside: conformational
change, fold stability, expression and bypass signalling. *(`METHODS.md` §3a.)*

### 4.3 Why baselines matter
Our own case as the example: six experiments, each asking "better than last
time?", none asking "better than nothing?". Recommend baseline comparison as
standard practice. Short and non-preachy.

### 4.4 Where the next gain has to come from
Not from tuning weights. From modelling conformational change, or from methods
that see allosteric effects — a protein language model is one candidate, with
the caveat that a general damage score can't tell "protein is dead" from
"protein works differently in a way the tumour likes". *(`METHODS.md` §2.5,
*Planned*.)*

---

## 5. Limitations (~400 words)

**What it's for:** saying the weaknesses before a reviewer does.

List plainly. `METHODS.md` §4 and the hazards table in `CHANGELOG.md` have
these already:

- Small samples everywhere — 40 DMS measurements, 34 reachable, 13 in-pocket
  ABL1. **Say this first and say it clearly.**
- Three targets, five drugs. One of the three is outside protein kinases, which
  shows the pipeline is not EGFR-specific; it does not characterise it.
- No hydrogen-bond term. RpoB S450L — ~70% of clinical rifampicin resistance —
  is flagged but ranks 26 because of it. **The clearest single missing term.**
- Structure quality is never assessed. At 3.8 Å, RpoB H445's side chain is
  modelled away from the drug and 6 of 7 of its catalogue variants are missed.
- One drug for ABL1. The other TKIs have published spectra we haven't tested.
- Many constants are hand-set judgement, not fitted or measured.
- Burial is measured on the wild-type residue; the mutant's own shape is not
  modelled.
- The ABL1 reference list has no frequency weighting — finding only T315I
  scores the same recall as finding only F486S, which is clinically absurd.
- One reference paper (ELN 2011) could not be accessed; an equivalent
  open-access table was used instead.

**Don't:** bury these or soften them with "however". A clean limitations
section buys credibility for everything else.

---

## 6. Conclusion (~150 words)

Three or four sentences. No new information.

What you did, what you found (both the positive and the negative), and the one
sentence you want remembered — probably the EGFR-flatters-the-method point.

---

## 7. Methods availability

Say the code, the check scripts, the per-change snapshots and the experiment
write-ups are available. This is unusually strong for a paper of this kind —
every number has a script that regenerates it and a dated snapshot of the
ranking before and after each change. Mention it.

---

## Practical notes

**Order to write in:** Methods → Results → Discussion → Introduction →
Limitations → Abstract → Title. Never the order they're printed in.

**Every number needs its n.** No exceptions.

**When you don't know something, write `[CHECK]` and keep going.** Don't stall.
We can resolve them together afterwards.

**Figures to consider** (we can build these):
1. The funnel — 22,990 possible → in pocket → flagged
2. The ABL1 distance histogram — showing the 76 clinical mutations outside the
   contact zone. *This is probably your most persuasive figure.*
3. The baseline comparison table as a figure
4. A structure panel showing a contact mutation vs a distant one

**What to send me when you've drafted:** whatever you have, however rough.
Gaps, `[CHECK]` markers and wrong bits are all fine — that's what the pass
together is for.

---

## One honest warning

The temptation while writing will be to make the tool sound better than the
numbers say. It will feel like the paper is weak otherwise.

It isn't. A paper that says *"this approach reaches less than we expected, here
is exactly how much, and here is why testing on EGFR hid it"* is a real
contribution. A paper that claims a working predictor and gets caught is not.

If a sentence makes you slightly uneasy while writing it, flag it. Those are
usually the ones to fix.

So i built a tool called APOLLO.

This is where it stands, what it can do, what it cannot do, and the things i
want to ask about.

---

# Problem and our solution

A drug works by binding to a protein and inhibiting its function. But when a
protein mutates, the binding pocket or the structure of the protein might change
such that the drug can no longer bind to the protein. And this stops the drug
from working. This is known as drug resistance.

Knowing which mutations are most likely to break a drug is essential to prevent
sudden loss of a drug's effect, which can lead to various other problems.
Knowing this info also helps to modify a drug to better defend against
resistance. Because once a drug is out on the market, with millions invested,
losing it is a greater loss.

In a wet lab, testing against all possible mutations is impossible. EGFR's
kinase region is 1210 amino acids long, and each one can become any of the other
19. That is 1210 × 19 = **22,990 possible single mutations**. ABL1 gives 21,470.
Nobody can put that many through an assay. So we built APOLLO to rank the
mutations that are most likely to contribute to drug resistance, so the lab
tests the top of a list instead of guessing.

---

# How our solution works

The final score for a given mutation to contribute to drug resistance is given
by our function

```
risk = disruption × reachability
```

where,

```
disruption   = contact_weight × property_change × anchor × exposure
reachability = codon_factor × viability_factor
```

The two halves ask different questions. **Disruption** asks "if this mutation
happened, would it hurt the drug's grip?" **Reachability** asks "can this
mutation actually happen, and would the protein still work afterwards?" We
multiply them because if either one is near zero, the mutation does not matter.
A change that would destroy the drug's grip but needs three simultaneous base
changes is not a real threat. Neither is one that happens easily but does
nothing to the drug.

> **To answer my own question — yes, i had missed two parts.** `exposure` is its
> own term in disruption, not one of the property factors like i had it. And
> `contact_weight` has a third piece (buried area) that i had left out. Both are
> written out below.

### contact_weight

Converts geometry into a score of 0 to 1. Three things go into it.

**Distance.** Full weight at 3.5 Å, fading linearly to zero at 8 Å. Beyond 8 Å
the residue gets nothing.

**Which part touches.** An amino acid has a side chain and a backbone. The drug
may be in contact with either. In a mutation only the side chain changes, the
backbone stays the same. So we apply full weight (100%) for side-chain contact,
and 30% if the drug is only in contact with the backbone.

**How much surface it actually buries.** This is the part i had missed. Distance
alone says a residue is *near* the drug, not that it is doing any work. We
measure how much of the residue's surface gets covered when the drug binds. A
residue that buries 40 Å² or more keeps full weight; one that barely touches
drops to 30%. This matters more than it sounds — in one EGFR structure, M793 has
6 atoms inside the cutoff but buries only 13 Å², while L844 has 1 atom inside
the cutoff and buries 36 Å². Counting atoms gets that backwards.

### property_change

This is about *what kind* of amino acid replaces the old one. Three factors, not
four:

- **side-chain volume change** — weight 0.5. The biggest contributor. Swapping a
  small residue for a big one can physically collide with the drug.
- **water-affinity change** — weight 0.3. A greasy pocket that suddenly has a
  water-loving residue in it does not hold a greasy drug as well.
- **charge change** — weight 0.2. Introducing or removing a charge changes what
  the residue will sit next to.

The three are added with those weights, then divided so the biggest possible
change (glycine to tryptophan) comes out at 1.0.

**The honest weakness here:** we take the *size* of the change and ignore the
*direction*. Greasy → charged and charged → greasy score exactly the same, even
though in a greasy pocket only one of those should hurt. We know about this, it
is not fixed yet.

### exposure

A separate multiplier, not part of property_change. A residue sitting on the
outside of the protein, in open water, is already surrounded by whatever it
likes — so changing it disturbs less. A residue buried in the core has nowhere
to put a bigger side chain. So a fully exposed residue gets its disruption cut
to 0.4, and a buried one keeps the full 1.0.

### anchor

This is about covalently binding drugs. Osimertinib does not just sit in the
pocket, it forms an actual chemical bond to C797. That changes two things:

1. If the mutation is **at C797 itself**, the bond cannot form at all. That is
   not a contact being weakened, it is the drug losing its grip entirely. So we
   stop the normal calculation and score it directly, starting from a high base.
2. If the mutation is **anywhere else**, the covalent bond is still holding the
   drug on. So damage elsewhere matters less. We multiply by 0.5.

For a drug that does not bond covalently (erlotinib, gefitinib, imatinib) this
factor is just 1.0 and does nothing.

### codon_factor

How many base changes are required for the mutation to occur. Because one base
change is more reachable than two, and much more than three. So we weight 1-base,
2-base and 3-base mutations with **1.0, 0.2 and 0.02** respectively.

> **My question was: ACT, ACC, ACA, ACG all code for Threonine. Does this still
> get a weight of 1? Does this factor affect it?**
>
> It affects it a lot, and yes it is handled. We do not guess which codon the
> protein uses — we read the **actual** codon out of the reference gene sequence
> for that exact position. So if position 790 is ACG, we compute the distance
> from ACG specifically.
>
> Why it matters: from ACG, Threonine → Methionine (ATG) is **one** base change.
> From ACT it would be **two**. Same amino acid swap, completely different
> reachability. If we had averaged over all four Threonine codons we would have
> got T790M wrong.
>
> **What we do NOT model:** you also said "some mutations are more likely to
> occur". That is true and we do not handle it. Some base changes happen far more
> often than others for chemical reasons. We treat all one-base changes as
> equally likely, which is a simplification. Worth naming as future work.

### viability_factor

This is about whether the protein still works at all after the mutation. If it
doesn't, then the whole question of drug resistance never comes into play — a
dead protein is not a resistant protein, the cancer cell just dies. So those
positions get pushed down the ranking (multiplied by 0.1).

**How it is done:** we find the catalytic machinery by reading the sequence. All
protein kinases share three short motifs, and they sit a characteristic distance
apart from each other. We search for those patterns, then use the spacing
between them to decide which match is the real one, and we confirm one of them
geometrically in the structure. If the pattern is ambiguous, the tool **abstains**
rather than guessing.

It was checked against 15 different kinases and got 44 of 45 residues right. It
also caught two positions i had wrong from the literature. If you give it a
protein that is not a kinase, it finds nothing and says so, which is the correct
answer.

**The trap we had to avoid:** the glycine-rich loop is also highly conserved, but
mutations there (G719S and others) are well-known *activating* EGFR mutations
seen in real patients. "Important for catalysis" is not the same as "cannot be
mutated". So only the four classic catalytic residues are down-weighted, not
everything conserved.

### And at the end

The final risk becomes a label:

| risk | label | meaning |
|---|---|---|
| above 0.30 | **broken** | likely to stop the drug working |
| 0.15 – 0.30 | **weakened** | worth testing |
| below 0.15 | holds | probably fine |

---

# Validation

We tested against two different targets with two very different kinds of
resistance. That turned out to matter more than anything else we did.

## Target 1: EGFR

**Drugs:** erlotinib, gefitinib, osimertinib

| drug | pocket residues | mutations scored | flagged |
|---|---|---|---|
| erlotinib | 15 | 285 | 28 |
| gefitinib | 16 | 304 | 41 |
| osimertinib | 15 | 285 | 25 |

### Known clinical cases

| mutation | drug | rank | risk | label | correct? |
|---|---|---|---|---|---|
| T790M | erlotinib | 16 of 285 | 0.244 | weakened | yes, but low |
| T790M | gefitinib | 21 of 304 | 0.273 | weakened | yes, but low |
| C797S | osimertinib | **6 of 285** | 0.717 | **broken** | yes |
| L718Q | osimertinib | 14 of 285 | 0.224 | weakened | yes |
| L792F | osimertinib | not flagged | 0.032 | holds | **missed** |
| G796S | osimertinib | not flagged | 0.021 | holds | **missed** |

So it catches the famous ones but not all of them. C797S is the best result —
rank 6 out of 285, correctly called broken, and the reason it works is the
covalent anchor logic. T790M only reaching rank 16 is weaker than i would like.

### Against a published experiment

There is a published deep mutational scan on EGFR — a lab made thousands of
mutations and measured which ones survived the drug. We compared against it.

**The good result: being in the pocket matters.**

![pocket selection](figures/fig3-pocket-selection.png)

Across the whole screen, 58% of variants behaved as resistant. Among variants at
positions APOLLO picked as pocket positions, 75% did. So the geometry step is
doing real work — it concentrates the resistant ones.

Of the 5 mutations APOLLO flagged that the experiment also measured, 4 were
confirmed resistant. That is 80% precision against a 75% base rate.

## Target 2: ABL1

**Drug:** imatinib

| pocket residues | mutations scored | flagged | called broken |
|---|---|---|---|
| 21 | 399 | 47 | 21 |

**T315I came out at rank 4 of 399.** That is the single most important resistance
mutation in CML, the one that defeats imatinib, nilotinib and dasatinib all at
once. Getting it near the top with no tuning is the best single result we have.

### But then we checked against the full published list

There is a published table of **89 mutations** that make BCR-ABL1 insensitive to
imatinib. We checked how many APOLLO finds.

| | count |
|---|---|
| published imatinib-resistance mutations | 89 |
| close enough to the drug for APOLLO to score at all | **13** |
| APOLLO flagged | **4** |

The four it flagged: **T315I (rank 4), L370P (12), V289A (39), Y253H (40)**.

That looks like a bad result until you see where the other 76 actually are:

![ABL1 distance](figures/fig1-abl1-distance.png)

**76 of the 89 are not near the drug at all.** The median is 9.5 Å away, and the
furthest is 27.7 Å. They are not mutations APOLLO scored badly — they are
mutations APOLLO **cannot see**, because our whole method is built on disrupting
a contact, and these never touch the drug.

So the honest recall is 4 out of 13 among the ones we can actually reach, not 4
out of 89.

### Why the two targets disagree

This is the most interesting thing we found, and it is about biology, not about
the tool.

- **EGFR resistance** is mostly a residue physically blocking the drug (T790M) or
  the covalent anchor being lost (C797S). Both of those are **contact**
  problems.
- **Imatinib resistance** mostly works by changing the *shape* the protein
  folds into. Imatinib only fits one particular conformation, and these
  mutations push the protein into a different one — from far away, without ever
  touching the drug.

A contact-based method therefore looks good on EGFR and bad on ABL1. Almost
every tool in this space is demonstrated on EGFR. **We only found this because
we added a second target.**

## The check that matters most: is it better than nothing?

Every test above compared the new version of our score against the old version.
Then i realised we had never asked the more basic question:

> Is our score better than just measuring how close the residue is to the drug?

That is the simplest thing anyone could do. A ruler. No chemistry, no weights,
nothing to tune. If four multiplied factors cannot beat a ruler, the factors are
not earning their place.

![baseline](figures/fig2-baseline.png)

**It does not beat the ruler.** On the mutations that DNA can actually reach in
one base change — the only ones a real patient can present with — distance alone
scores +0.171 and our full score scores −0.040. The atom count we retired
earlier scores +0.202.

Two things have to be said together here:

1. We cannot show that the scoring adds anything over proximity.
2. **At n = 34 none of these numbers is significant, the ruler included.** So
   the fair statement is not "distance wins". It is: *nothing we tested shows a
   reliable relationship with the experiment, and the simplest possible method
   does at least as well as the complicated one.*

**Why we missed this for so long:** every experiment asked "is this better than
what we had?" and several times the answer was genuinely yes. None asked "is
this better than nothing?" A benchmark that only compares you against your own
previous version will report progress forever.

The baseline is now a permanent column in the benchmark, printed before our own
numbers, so this cannot happen again. **No constant was changed in response to
it** — tuning until the comparison looks better is exactly the failure the
baseline exists to catch.

---

# What the tool cannot do

Stating this plainly because it is the part that gets misread:

**Only residues that touch the drug are scored.** A mutation that causes
resistance without contacting the drug cannot appear in the ranking at all, at
any score. **Absence from the list is not evidence of safety.** On ABL1 that is
76 of 89 known mutations.

Also not handled:

- whether the mutated protein still folds properly
- the direction of a property change, only its size
- mutations that cause resistance by the cell making more protein, or by routing
  around the drug entirely
- how likely each base change is chemically — we treat all one-base changes as
  equal
- anything outside protein kinases. Nothing has been tested on another fold.

---

# Where this leaves us

What i think we can honestly say:

1. **Picking the pocket works.** 75% vs 58%. This is the part with real measured
   signal.
2. **The ranking inside the pocket is not proven.** It does not beat distance at
   the sample sizes we have.
3. **Contact-based scoring reaches only a minority of real resistance** — 13 of
   89 for imatinib — and there is a clear structural reason why.
4. **EGFR makes this class of method look better than it is.** One target hides
   the boundary.
5. **The catalytic detection is solid on its own** — 15 kinases, 44 of 45, and it
   corrected two errors i had taken from the literature.

Points 3 and 4 are the ones i did not expect and think are actually worth
something.

### What is written down

- every number above has a script that regenerates it
- 7 experiment write-ups, each with what we expected, what happened, and what we
  decided
- a saved snapshot of the full ranking before and after every single change, so
  any claim like "this change moved the ranking" can be checked
- 13 check scripts, all passing

---

# What i want to ask you

1. Is a negative result something worth publishing here, or do you want this
   pushed further until the score works?
2. If we write it up — is it a tool paper, or a paper about the limits of this
   approach? I think the evidence only supports the second.
3. Is there any more validation data available, in the lab or from anyone you
   know? Everything above rests on 40 measurements and one published table, and
   that is the main thing holding it back.
4. The published table also has spectra for dasatinib, nilotinib and ponatinib.
   Those lists are much shorter and more concentrated around T315. Would testing
   those be worth doing next?
5. Is this standalone, or should it fold into something larger?

---

# What i would do next

- **test the other three ABL1 drugs** — the data already exists in the same
  paper, and if recall is much higher on the short spectra that is a real and
  explainable result
- **make the property term direction-aware** — the clearest known weakness, but
  the bar it has to clear is now higher than it looked
- **a conformational term** — this is what would actually reach the 76 we are
  missing, and it is the hardest thing on the list
- **a non-kinase target** — to find out whether any of this generalises

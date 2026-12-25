"""AlphaMissense lookup: context for the user, NOT a factor in the score.

The plan proposed a "tolerance prior": a mutation the protein tolerates (low
AlphaMissense score) is a likelier resistance route, so the score would be
multiplied by (1 - am_score). We tested it on EGFR. Run
scripts/check_tolerance.py for the full evidence; the summary:

  - Its absolute claim fails. All 8 known EGFR resistance mutations score as
    likely pathogenic (T790M 0.966, C797S 0.740, L718Q 0.996, ...), as do 402
    of the 418 pocket substitutions. As a filter it would discard every real
    case.
  - A relative signal does exist: among pocket substitutions, the known
    resistance mutations rank higher than chance (mean rank 98 of 418,
    p = 0.003). But n = 8, the list is uncited and was not independently
    chosen, so selection bias could produce exactly that. A hypothesis, not
    a finding.
  - For drug ranking it is inert anyway: the factor depends only on the
    mutation, so it is the same for every drug and cancels out of the order.

The reason the absolute claim fails: AlphaMissense predicts whether a
substitution disrupts the protein's normal function. The EGFR drug pocket is
the ATP-binding site and is highly conserved, so almost everything there scores
as disruptive. Resistance mutations in tumours are selected for precisely
because they change function in a way that helps the cancer survive, so
"pathogenic" does not mean "will not happen". AlphaMissense is answering a
different question from ours.

So this module reports AlphaMissense as context the user can see (and as the
heatmap), and scoring.py never multiplies by it. The heatmap explains the
decision, it does not make it.
"""

import os
import requests
import pandas as pd

from analysis.structure import download

CACHE_DIR = "data/cache"

LABEL = {"LPath": "likely pathogenic", "Amb": "ambiguous", "LBen": "likely benign"}

# Published AlphaMissense cutoffs (approximate, per the paper).
BENIGN_BELOW = 0.34
PATHOGENIC_ABOVE = 0.564

_cache = {}


def fetch_scores(uniprot):
    """The AlphaMissense table for one protein, downloaded once and kept in memory.

    Columns: protein_variant, am_pathogenicity, am_class, plus ref/pos/alt split out.
    """
    if uniprot in _cache:
        return _cache[uniprot]

    path = f"{CACHE_DIR}/AM-{uniprot}.csv"
    if not os.path.exists(path):
        # AlphaFold DB's prediction record links to the AlphaMissense file
        r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}", timeout=15)
        r.raise_for_status()
        payload = r.json()
        url = payload[0].get("amAnnotationsUrl") if payload else None
        if not url:
            # AlphaMissense covers the human proteome and nothing else, so a
            # bacterial target lands here by design rather than by failure.
            # Cached as None so the panel abstains quietly instead of raising
            # on every repaint - the UI already renders "no prediction".
            #
            # This is the correct answer for M. tuberculosis rpoB, not a
            # degraded one: there is no AlphaMissense prediction to show.
            _cache[uniprot] = None
            return None
        download(url, path, must_contain="protein_variant")

    df = pd.read_csv(path)
    df["ref"] = df["protein_variant"].str[0]
    df["pos"] = df["protein_variant"].str[1:-1].astype(int)
    df["alt"] = df["protein_variant"].str[-1]
    _cache[uniprot] = df
    return df


def lookup(uniprot, ref, pos, alt):
    """AlphaMissense score and class for one substitution, or None if absent.

    Returned as context only. Nothing in scoring.py reads this.
    """
    df = fetch_scores(uniprot)
    if df is None:
        return None
    row = df[df["protein_variant"] == f"{ref}{pos}{alt}"]
    if row.empty:
        return None
    r = row.iloc[0]
    return {"score": round(float(r["am_pathogenicity"]), 3),
            "class": LABEL.get(r["am_class"], r["am_class"]),
            "source": "AlphaMissense (predicts damage to the protein's own "
                      "function, not drug binding)"}


def position_summary(uniprot, pos):
    """How conserved a position looks across all 19 substitutions.

    Useful context next to a mutation: "every substitution here scores as
    damaging" tells the user the position is intolerant in general, which is
    true of most drug-pocket residues.
    """
    df = fetch_scores(uniprot)
    if df is None:
        return None
    sub = df[df["pos"] == pos]
    if sub.empty:
        return None
    scores = sub["am_pathogenicity"]
    n_benign = int((sub["am_class"] == "LBen").sum())
    mean = float(scores.mean())
    return {"ref": sub.iloc[0]["ref"],
            "n": len(sub),
            "mean": round(mean, 3),
            "min": round(float(scores.min()), 3),
            "max": round(float(scores.max()), 3),
            "benign_count": n_benign,
            "conservation": ("highly conserved" if mean > 0.8 else
                             "moderately conserved" if mean > 0.5 else "tolerant")}


def matrix(uniprot, aa_order=None):
    """Amino acid x position grid of scores, for the heatmap.

    Returns (matrix, ref_seq): a DataFrame indexed by new amino acid with one
    column per position, and the original residue at each position.
    """
    df = fetch_scores(uniprot)
    if df is None:
        return None, None
    m = df.pivot(index="alt", columns="pos", values="am_pathogenicity")
    if aa_order:
        m = m.reindex(list(aa_order))
    ref_seq = df.drop_duplicates("pos").set_index("pos")["ref"].sort_index()
    return m, ref_seq

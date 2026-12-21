"""Score APOLLO against experimental data, so changes can be judged.

Reference: Wang et al., npj Precision Oncology 9:294 (2025), GEO GSE305057.
Built into data/validation/egfr_dms_resistance.csv by
scripts/make_dms_reference.py. Only osimertinib overlaps APOLLO's drugs.

WHICH QUANTITY TO COMPARE, AND WHY IT IS NOT `risk`
---------------------------------------------------
The obvious comparison -- our final `risk` against the measured enrichment --
is the wrong one, and getting this wrong cost us a false diagnosis once.

A deep mutational scan uses SATURATION MUTAGENESIS: every codon at every site
is synthesised deliberately. The genetic code is bypassed on purpose. So the
experiment can measure a variant that no patient will ever present, because
reaching it would need three simultaneous base changes.

APOLLO's `reachability` axis exists precisely to down-weight those. Comparing
`risk` to enrichment therefore penalises the tool for modelling something the
experiment deliberately removed. The clearest case is L718C: measured as the
single strongest escape route in the whole screen (+6.5, 1.9M reads), scored
0.0037 by APOLLO -- not because the chemistry is scored wrong, but because
L718's codon is CTG and CTG->TGC is a three-base change.

So we report three quantities against the same data:

  property_change  the amino-acid swap alone (analysis/property_change.py). No structure.
  disruption       property_change x contact_weight x anchor (scoring.py).
                   THIS is the axis a DMS can actually test.
  risk             disruption x reachability. Only meaningful on the
                   single-nucleotide subset, where reachability is ~1 anyway.

and on two populations:

  all        every substitution the library covers
  reachable  only those one base change away from the real codon, which is
             the filter the source paper itself applied before making any
             clinical claim

A change to property_change.py or scoring.py should move the `disruption` numbers.
A change to reachability.py or viability.py cannot be judged here at all --
this dataset has no information about which variants arise in patients.
"""

import csv
import os

from analysis import service
from analysis.property_change import substitution_features

REFERENCE = "data/validation/egfr_dms_resistance.csv"

# Below this many reads the enrichment ratio is noise. Matches the floor used
# when the reference was built.
DEPTH_FLOOR = 5


def load_reference(path=REFERENCE):
    """The experimental table, keyed by mutation name.

    Keeps only rows with enough reads in both conditions and with the two
    biological replicates agreeing on the direction. Everything else is not a
    measurement we can be judged against.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} not found. Build it first:\n"
            f"    .mutenv/Scripts/python.exe scripts/make_dms_reference.py")

    out = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["depth_ok"] != "True" or row["replicates_agree"] != "True":
                continue
            out[row["mutation"]] = {
                "mutation": row["mutation"],
                "position": int(row["position"]),
                "enrichment": float(row["osi_enrichment"]),
                "resistant": float(row["osi_enrichment"]) > 0,
                "reads": int(row["osi_reads"]),
            }
    return out


def _ranks(values):
    """Ranks with ties averaged, for Spearman."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        shared = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = shared
        i = j + 1
    return ranks


def spearman(xs, ys):
    """Rank correlation. Returns None when there is nothing to correlate."""
    if len(xs) < 3:
        return None
    rx, ry = _ranks(xs), _ranks(ys)
    n = len(rx)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = sum((a - mx) ** 2 for a in rx) ** 0.5
    dy = sum((b - my) ** 2 for b in ry) ** 0.5
    if dx == 0 or dy == 0:
        return None
    return round(num / (dx * dy), 3)


def evaluate(target="EGFR", drug="osimertinib", cutoff=4.0, reference=None):
    """Compare every scored substitution against the measurement.

    Returns a dict of metrics, all of them small-sample. `n` is reported
    beside every number because with n in the tens a difference of a few
    points is not a result.
    """
    ref = reference if reference is not None else load_reference()
    scored = service.scores(target, drug, cutoff)["scored"]

    paired = []
    for row in scored:
        measured = ref.get(row["name"])
        if measured is None:
            continue
        paired.append({**row,
                       "enrichment": measured["enrichment"],
                       "resistant": measured["resistant"],
                       "reads": measured["reads"],
                       "single_nt": row["reachability"]["codon_changes"] == 1})

    pocket = {r["position"] for r in scored}
    base_pool = [m for m in ref.values() if m["position"] in pocket]
    base_rate = (sum(1 for m in base_pool if m["resistant"]) / len(base_pool)
                 if base_pool else None)

    def population(rows, label):
        if not rows:
            return {"population": label, "n": 0}
        enr = [r["enrichment"] for r in rows]
        return {
            "population": label,
            "n": len(rows),
            "measured_resistant": sum(1 for r in rows if r["resistant"]),
            # THE BASELINES COME FIRST, deliberately.
            #
            # "Our score agrees with the experiment better than the previous
            # version of our score" is not evidence that the score works. The
            # question is whether it beats the dumbest thing that could
            # possibly work. Here that is: how close is the residue to the
            # drug? A ruler, no chemistry, no weights, nothing to tune.
            #
            # Negated because closer means more dangerous, and the
            # correlation is computed against enrichment, where higher means
            # more resistant.
            "spearman_distance": spearman([-r["distance"] for r in rows], enr),
            # The superseded atom count (EXP-005), kept as a second baseline.
            # It was replaced for good structural reasons, so if it still
            # tracks the experiment better than what replaced it, that is
            # worth seeing rather than burying.
            "spearman_atoms": spearman([r["contact_atoms"] for r in rows], enr),
            # ...then the things we actually built.
            "spearman_property": spearman([r["property_change"] for r in rows], enr),
            "spearman_disruption": spearman([r["disruption"] for r in rows], enr),
            "spearman_risk": spearman([r["risk"] for r in rows], enr),
        }

    # property_change is not carried on the row; recompute it from the swap.
    for r in paired:
        r["property_change"] = substitution_features(r["from"], r["to"])["disruption"]

    reachable = [r for r in paired if r["single_nt"]]

    flagged = [r for r in paired if r["label"] in ("broken", "weakened")]
    flagged_hits = sum(1 for r in flagged if r["resistant"])

    missed = sorted(
        (r for r in paired
         if r["resistant"] and r["label"] not in ("broken", "weakened")),
        key=lambda r: -r["enrichment"])

    wrong = sorted((r for r in flagged if not r["resistant"]),
                   key=lambda r: r["enrichment"])

    return {
        "target": target,
        "drug": drug,
        "reference": REFERENCE,
        "n_scored": len(scored),
        "n_measured": len(paired),
        "pocket_positions": sorted(pocket),
        "base_rate_in_pocket": round(base_rate, 3) if base_rate else None,
        "base_rate_n": len(base_pool),
        "flagged_n": len(flagged),
        "flagged_confirmed": flagged_hits,
        "flagged_precision": round(flagged_hits / len(flagged), 3) if flagged else None,
        "populations": [population(paired, "all"),
                        population(reachable, "reachable (1 nt)")],
        "missed": [{"mutation": r["name"], "enrichment": r["enrichment"],
                    "risk": r["risk"], "disruption": r["disruption"],
                    "codon_changes": r["reachability"]["codon_changes"],
                    "reads": r["reads"]} for r in missed[:10]],
        "false_positives": [{"mutation": r["name"], "enrichment": r["enrichment"],
                             "risk": r["risk"], "label": r["label"]} for r in wrong],
    }


def format_report(m):
    """The metrics as plain text, for a snapshot file or the terminal."""
    out = []
    w = out.append
    w(f"APOLLO vs experiment — {m['target']} / {m['drug']}")
    w(f"reference: {m['reference']}")
    w("")
    w(f"scored substitutions          {m['n_scored']}")
    w(f"with a usable measurement     {m['n_measured']}")
    w(f"base rate of resistance       {m['base_rate_in_pocket']} "
      f"(n={m['base_rate_n']}, all measured variants at pocket positions)")
    w("")
    w("DOES THE SCORE AGREE WITH THE EXPERIMENT? (Spearman rank correlation:")
    w("+1 = same order, 0 = no relation, -1 = opposite order)")
    w("")
    w("  The two BASELINES are listed first on purpose. `distance` is just")
    w("  how close the residue sits to the drug - a ruler, no chemistry and")
    w("  nothing to tune. `atoms` is the heavy-atom count this project")
    w("  retired in EXP-005. Anything we built has to beat both, or it is")
    w("  not earning its complexity.")
    w("")
    w(f"  {'population':<20}{'n':>5}"
      f"{'distance':>10}{'atoms':>8}  |"
      f"{'property':>10}{'disruption':>12}{'risk':>8}")
    for p in m["populations"]:
        if not p["n"]:
            continue
        w(f"  {p['population']:<20}{p['n']:>5}"
          f"{_num(p['spearman_distance']):>10}"
          f"{_num(p['spearman_atoms']):>8}  |"
          f"{_num(p['spearman_property']):>10}"
          f"{_num(p['spearman_disruption']):>12}"
          f"{_num(p['spearman_risk']):>8}")
    w("")
    w("  `risk` is only interpretable on the reachable row: the library is")
    w("  synthetic, so it contains variants the genetic code cannot reach.")
    w("")
    # Spelled out rather than left for a reader to work out from the numbers,
    # because this is the comparison that decides whether the method has
    # earned anything, and it currently does not come out in our favour.
    for p in m["populations"]:
        if not p["n"] or p["population"].startswith("all"):
            continue
        baseline = max(p["spearman_distance"], p["spearman_atoms"])
        ours = max(p["spearman_disruption"], p["spearman_risk"])
        verdict = ("BEATS both baselines" if ours > baseline
                   else "DOES NOT BEAT the baselines")
        w(f"  VERDICT on '{p['population']}' (n={p['n']}): our score {verdict}")
        w(f"    best baseline {_num(baseline)}  vs  our best {_num(ours)}")
    w("")
    w(f"FLAGGED SET   {m['flagged_confirmed']}/{m['flagged_n']} confirmed "
      f"= {m['flagged_precision']} precision (base rate {m['base_rate_in_pocket']})")
    if m["false_positives"]:
        w("  flagged but measured as NOT resistant:")
        for f in m["false_positives"]:
            w(f"    {f['mutation']:<8} enrichment {f['enrichment']:+7.2f}  "
              f"risk {f['risk']:.3f}  ({f['label']})")
    w("")
    w("BIGGEST MISSES — measured resistant, not flagged by us:")
    w(f"  {'mutation':<9}{'enrich':>8}{'risk':>8}{'disrupt':>9}{'nt':>4}{'reads':>10}")
    for r in m["missed"]:
        w(f"  {r['mutation']:<9}{r['enrichment']:>+8.2f}{r['risk']:>8.3f}"
          f"{r['disruption']:>9.3f}{r['codon_changes']:>4}{r['reads']:>10,}")
    return "\n".join(out)


def _num(v):
    return "n/a" if v is None else f"{v:+.3f}"


if __name__ == "__main__":
    print(format_report(evaluate()))

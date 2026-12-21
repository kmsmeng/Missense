"""Build a plain CSV of which mutations actually broke each drug, from real data.

Source: Wang et al., npj Precision Oncology 9:294 (2025), "Deep mutational
scanning reveals EGFR mutations conferring resistance to the 4th-generation
EGFR tyrosine kinase inhibitor BLU-945". Data: GEO accession GSE305057.
    https://www.nature.com/articles/s41698-025-01086-2

What the experiment did: a saturation library of the EGFR kinase domain was
expressed in Ba/F3 cells, which were then grown for 14 days under osimertinib,
under BLU-945, or under DMSO as a control. Cells carrying a mutation that keeps
EGFR signalling AND stops the drug survive and multiply; everything else dies
off. So a variant that is MORE common after drug than after DMSO is one that
broke the drug. That ratio is the enrichment score computed here.

This is the experimental ground truth APOLLO can be checked against. It is not
a prediction and owes nothing to our scoring.

NUMBERING. The deposited files number their sites 1-268 with no statement of
where that sits in EGFR. We derive it: translate their wild-type codons and
align to P00533. The alignment is exact apart from one position, UniProt 858,
where their construct has R and wild type has L -- which is the L858R background
the paper says it used. One mismatch in 268 is the check that the offset of
+711 is right; the script asserts it rather than trusting it.

HONEST LIMITS, because they decide how far the output can be pushed:

  * Coverage is UniProt 712-979 only. Nothing outside the kinase domain.
  * The background is L858R, not wild-type EGFR. Every number is "on top of
    L858R", and APOLLO scores against wild type.
  * Read depth per variant is thin. Ba/F3 plus IL-3 withdrawal over 14 days
    selects hard for the parental L858R, so the surviving pool is >99.9%
    wild-type by read count and most variants are gone before they are counted.
    Roughly 16% of possible substitutions clear 5 reads in the control. A row
    built on 2 reads is noise. Use the depth_ok and agree columns.
  * A stop codon or a dead kinase scores LOW here, because the cell stops
    growing. That is the point: it is the same filter viability.py applies, and
    it is why this dataset can check that filter rather than just the ranking.

Usage:  .mutenv/Scripts/python.exe scripts/make_dms_reference.py
Writes: data/validation/egfr_dms_resistance.csv
"""

import csv
import gzip
import io
import math
import os
import sys
import tarfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from analysis.reachability import GENETIC_CODE          # noqa: E402
from analysis.structure import download, fetch_sequence  # noqa: E402

RAW_DIR = "data/validation/raw"
OUT_PATH = "data/validation/egfr_dms_resistance.csv"
TAR_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/"
           "GSE305057/suppl/GSE305057_RAW.tar")
TAR_PATH = f"{RAW_DIR}/GSE305057_RAW.tar"

# GEO sample -> condition. Two biological replicates of each.
SAMPLES = {
    "dmso": ["GSM9161531_DMSO-A", "GSM9161532_DMSO-B"],
    "osi":  ["GSM9161533_Osi-A", "GSM9161534_Osi-B"],
    "blu":  ["GSM9161527_BLU945-A", "GSM9161528_BLU945-B"],
}

# their site 1 is this UniProt position
SITE_OFFSET = 711
EXPECTED_BACKGROUND = {858: ("L", "R")}   # UniProt pos: (wild type, construct)

# Below this many reads in a condition the ratio is noise, not measurement.
DEPTH_FLOOR = 5


def fetch_counts():
    """Download the 60 KB archive once, return {sample_name: [row dicts]}."""
    if not os.path.exists(TAR_PATH):
        os.makedirs(RAW_DIR, exist_ok=True)
        print(f"downloading {TAR_URL}")
        r = _get(TAR_URL)
        tmp = TAR_PATH + ".part"
        with open(tmp, "wb") as f:
            f.write(r)
        os.replace(tmp, TAR_PATH)

    out = {}
    with tarfile.open(TAR_PATH) as tar:
        for member in tar.getmembers():
            name = member.name.replace("_codoncounts.csv.gz", "")
            raw = gzip.decompress(tar.extractfile(member).read()).decode()
            out[name] = list(csv.DictReader(io.StringIO(raw)))
    return out


def _get(url):
    """Bytes from a URL. requests is already a dependency via structure.py."""
    import requests
    r = requests.get(url, timeout=180)
    r.raise_for_status()
    return r.content


def check_numbering(rows, sequence):
    """Confirm SITE_OFFSET by aligning their wild-type codons to UniProt.

    Raises if the alignment is not the single expected L858R mismatch, because
    a silently wrong offset would make every row in the output wrong.
    """
    mismatches = {}
    for row in rows:
        pos = int(row["site"]) + SITE_OFFSET
        theirs = GENETIC_CODE[row["wildtype"]]
        ours = sequence[pos - 1]
        if ours != theirs:
            mismatches[pos] = (ours, theirs)
    if mismatches != EXPECTED_BACKGROUND:
        raise AssertionError(
            f"alignment check failed: expected only {EXPECTED_BACKGROUND}, "
            f"got {mismatches}. The site offset is wrong; do not use the output.")
    return {int(r["site"]): GENETIC_CODE[r["wildtype"]] for r in rows}


def amino_counts(rows):
    """Collapse 64 codon columns to 20 amino acids per site.

    Synonymous codons are summed: this asks about the protein change, which is
    what APOLLO scores. Returns ({(site, aa): reads}, {site: total reads}).
    """
    counts, depth = {}, {}
    for row in rows:
        site = int(row["site"])
        total = 0
        for codon, value in row.items():
            if codon in ("site", "wildtype"):
                continue
            value = int(value)
            total += value
            aa = GENETIC_CODE[codon]
            counts[(site, aa)] = counts.get((site, aa), 0) + value
        depth[site] = total
    return counts, depth


def enrichment(treated, control, t_depth, c_depth):
    """log2 fold change in this variant's share of its own site's reads.

    Normalised per site, not per file, because sequencing depth varies between
    sites; a variant is compared against its own neighbourhood. The +1 is a
    pseudocount so a variant wiped out by the drug gives a finite number
    instead of negative infinity.
    """
    a = (treated + 1) / t_depth
    b = (control + 1) / c_depth
    return math.log2(a / b)


def build():
    data = fetch_counts()
    missing = [n for group in SAMPLES.values() for n in group if n not in data]
    if missing:
        raise SystemExit(f"archive is missing samples: {missing}")

    sequence = fetch_sequence("P00533")
    wild_type = check_numbering(data[SAMPLES["dmso"][0]], sequence)
    print(f"numbering checked: site 1 = UniProt {1 + SITE_OFFSET}, "
          f"site 268 = UniProt {268 + SITE_OFFSET}, "
          f"one mismatch at 858 (the L858R background) as expected")

    # per replicate, so reproducibility can be reported per row
    per_rep = {}
    for condition, names in SAMPLES.items():
        for i, name in enumerate(names):
            per_rep[(condition, i)] = amino_counts(data[name])

    # and pooled, which is what the headline score uses
    pooled = {}
    for condition, names in SAMPLES.items():
        counts, depth = {}, {}
        for name in names:
            c, d = amino_counts(data[name])
            for k, v in c.items():
                counts[k] = counts.get(k, 0) + v
            for k, v in d.items():
                depth[k] = depth.get(k, 0) + v
        pooled[condition] = (counts, depth)

    rows = []
    for site, ref in sorted(wild_type.items()):
        pos = site + SITE_OFFSET
        for alt in sorted(set(GENETIC_CODE.values())):
            if alt == ref or alt == "*":
                continue

            reads = {c: pooled[c][0].get((site, alt), 0) for c in SAMPLES}
            depth = {c: pooled[c][1][site] for c in SAMPLES}

            osi = enrichment(reads["osi"], reads["dmso"], depth["osi"], depth["dmso"])
            blu = enrichment(reads["blu"], reads["dmso"], depth["blu"], depth["dmso"])

            # same score in each replicate separately, to expose disagreement
            reps = []
            for i in (0, 1):
                t, td = per_rep[("osi", i)]
                c, cd = per_rep[("dmso", i)]
                reps.append(enrichment(t.get((site, alt), 0), c.get((site, alt), 0),
                                       td[site], cd[site]))

            deep = min(reads["dmso"], reads["osi"]) >= DEPTH_FLOOR
            rows.append({
                "mutation": f"{ref}{pos}{alt}",
                "position": pos,
                "ref": ref,
                "alt": alt,
                "osi_enrichment": round(osi, 3),
                "blu945_enrichment": round(blu, 3),
                "osi_enrichment_repA": round(reps[0], 3),
                "osi_enrichment_repB": round(reps[1], 3),
                "replicates_agree": int(reps[0] > 0) == int(reps[1] > 0),
                "dmso_reads": reads["dmso"],
                "osi_reads": reads["osi"],
                "blu945_reads": reads["blu"],
                "depth_ok": deep,
                "breaks_osimertinib": bool(osi > 0 and deep and
                                           int(reps[0] > 0) == int(reps[1] > 0)),
            })

    rows.sort(key=lambda r: -r["osi_enrichment"])

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    deep = [r for r in rows if r["depth_ok"]]
    calls = [r for r in rows if r["breaks_osimertinib"]]
    print(f"wrote {OUT_PATH}")
    print(f"  {len(rows)} substitutions, UniProt {1 + SITE_OFFSET}-{268 + SITE_OFFSET}")
    print(f"  {len(deep)} clear {DEPTH_FLOOR} reads in both control and osimertinib")
    print(f"  {len(calls)} enriched under osimertinib with both replicates agreeing")
    print()
    print("top 20 by osimertinib enrichment, depth-filtered:")
    print(f"  {'mutation':<10}{'osi':>8}{'blu945':>9}{'dmso rd':>9}{'osi rd':>8}  agree")
    for r in deep[:20]:
        print(f"  {r['mutation']:<10}{r['osi_enrichment']:>8.2f}"
              f"{r['blu945_enrichment']:>9.2f}{r['dmso_reads']:>9}"
              f"{r['osi_reads']:>8}  {r['replicates_agree']}")
    return rows


if __name__ == "__main__":
    build()

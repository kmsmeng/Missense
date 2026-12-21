"""Freeze the tool's current output so a later change can be compared to it.

Research record, not a test. Every time a constant or a formula changes, the
rankings change, and six months later nobody remembers what they looked like
before. This writes them down.

    .mutenv/Scripts/python.exe scripts/snapshot.py before-hydropathy-fix

Creates docs/snapshots/<date>-<label>/ holding:

    manifest.txt        what produced this: date, git commit, dirty flag,
                        and every scoring constant with its value
    <drug>.csv          every scored substitution for that drug, flagged or
                        not, worst first -- the full ranking, not just the top
    benchmark.txt       the comparison against experimental data
    summary.txt         counts per drug and the top 15 of each, for reading

Snapshots live under docs/, NOT data/, because data/ is gitignored and a
snapshot is only useful if it is committed alongside the change it documents.

To compare two snapshots:
    .mutenv/Scripts/python.exe scripts/snapshot.py --diff OLD NEW
"""

import csv
import os
import subprocess
import sys
from datetime import date

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from analysis import benchmark, service                       # noqa: E402
from analysis import motifs, property_change, reachability, scoring, viability  # noqa: E402

ROOT = "docs/snapshots"

COLUMNS = ["rank", "name", "position", "from", "to", "risk", "label",
           "disruption", "property_change", "codon_changes", "codon_factor",
           "viability_factor", "reachability_factor", "distance",
           "contact_part", "contact_atoms"]


def git(*args):
    try:
        return subprocess.run(["git", *args], capture_output=True, text=True,
                              timeout=20).stdout.strip()
    except Exception:
        return "unavailable"


def constants():
    """Every hand-set number that affects a score, so a snapshot is explainable."""
    return [
        ("property_change.WEIGHTS", property_change.WEIGHTS),
        ("property_change._MAX_VOL", round(property_change._MAX_VOL, 4)),
        ("property_change._MAX_HYD", round(property_change._MAX_HYD, 4)),
        ("property_change._MAX_RAW", round(property_change._MAX_RAW, 4)),
        ("scoring.NEAR", scoring.NEAR),
        ("scoring.FAR", scoring.FAR),
        ("scoring.BACKBONE_FACTOR", scoring.BACKBONE_FACTOR),
        ("scoring.ATOM_FLOOR", scoring.ATOM_FLOOR),
        ("scoring.ATOM_STEP", scoring.ATOM_STEP),
        ("scoring.AREA_FULL", scoring.AREA_FULL),
        ("scoring.AREA_FLOOR", scoring.AREA_FLOOR),
        ("scoring.RSA_FREE", scoring.RSA_FREE),
        ("scoring.EXPOSURE_WEIGHT", scoring.EXPOSURE_WEIGHT),
        ("scoring.ANCHOR_FACTOR", scoring.ANCHOR_FACTOR),
        ("scoring.COVALENT_BASE", scoring.COVALENT_BASE),
        ("scoring.HOLDS_UP_BELOW", scoring.HOLDS_UP_BELOW),
        ("scoring.WEAKENED_ABOVE", scoring.WEAKENED_ABOVE),
        ("reachability.REACH_FACTOR", reachability.REACH_FACTOR),
        ("viability.VIABILITY_FACTOR", viability.VIABILITY_FACTOR),
        *[(f"viability.CURATED[{t}]", sorted(v))
          for t, v in sorted(viability.CURATED.items())],
        ("motifs.HRD_TO_DFG", motifs.HRD_TO_DFG),
        ("motifs.B3_TO_HRD", motifs.B3_TO_HRD),
        ("motifs.SALT_BRIDGE_MAX", motifs.SALT_BRIDGE_MAX),
    ]


def rows_for(target, drug):
    out = service.scores(target, drug)["scored"]
    rows = []
    for i, r in enumerate(out, 1):
        reach = r["reachability"]
        rows.append({
            "rank": i,
            "name": r["name"],
            "position": r["position"],
            "from": r["from"],
            "to": r["to"],
            "risk": r["risk"],
            "label": r["label"],
            "disruption": r["disruption"],
            "property_change": property_change.substitution_features(
                r["from"], r["to"])["disruption"],
            "codon_changes": reach["codon_changes"],
            "codon_factor": reach["codon_factor"],
            "viability_factor": reach["viability_factor"],
            "reachability_factor": reach["factor"],
            "distance": r["distance"],
            "contact_part": r["contact_part"],
            "contact_atoms": r["contact_atoms"],
        })
    return rows


def take(label, targets=None):
    """Freeze every target the tool knows, not just one.

    A snapshot is a regression guard, so it has to cover everything a change
    could move. Files stay named <drug>.csv rather than <target>-<drug>.csv so
    that snapshots taken before a second target existed remain comparable.
    """
    folder = f"{ROOT}/{date.today().isoformat()}-{label}"
    os.makedirs(folder, exist_ok=True)

    dirty = git("status", "--short")
    manifest = [
        f"snapshot      {label}",
        f"date          {date.today().isoformat()}",
        f"git commit    {git('rev-parse', 'HEAD')}",
        f"git subject   {git('log', '-1', '--format=%s')}",
        f"working tree  {'DIRTY - uncommitted changes present' if dirty else 'clean'}",
        "",
        "Scoring constants in force at this snapshot:",
    ]
    for name, value in constants():
        manifest.append(f"  {name:<34} {value}")
    if dirty:
        manifest += ["", "Uncommitted at snapshot time:", *
                     [f"  {line}" for line in dirty.splitlines()]]

    pairs = [(t, d) for t in (targets or sorted(service.targets()))
             for d in sorted(service.drugs(t))]

    summary, totals = [], []
    for target, drug in pairs:
        rows = rows_for(target, drug)
        with open(f"{folder}/{drug}.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLUMNS)
            w.writeheader()
            w.writerows(rows)

        flagged = [r for r in rows if r["label"] in ("broken", "weakened")]
        broken = [r for r in rows if r["label"] == "broken"]
        totals.append(f"  {target:<6}{drug:<14}{len(rows):>6} scored"
                      f"{len(flagged):>6} flagged{len(broken):>6} broken")
        summary += [f"=== {target} / {drug} ===",
                    f"{len(rows)} scored, {len(flagged)} flagged, {len(broken)} broken",
                    f"  {'rank':<5}{'mutation':<9}{'risk':>7}  {'label':<9}{'nt':>3}",
                    *[f"  {r['rank']:<5}{r['name']:<9}{r['risk']:>7.3f}  "
                      f"{r['label']:<9}{r['codon_changes']:>3}" for r in rows[:15]],
                    ""]

    _write(f"{folder}/manifest.txt", "\n".join(manifest))
    _write(f"{folder}/summary.txt",
           "\n".join([f"APOLLO ranking snapshot: {label}", "", *totals, "", *summary]))

    # Only EGFR/osimertinib has experimental reference data. Other targets are
    # snapshotted without one rather than skipped, so a ranking change is still
    # caught even where nothing can score it.
    if ("EGFR", "osimertinib") in pairs:
        try:
            _write(f"{folder}/benchmark.txt",
                   benchmark.format_report(benchmark.evaluate("EGFR", "osimertinib")))
            bench = "written"
        except FileNotFoundError as e:
            _write(f"{folder}/benchmark.txt", f"not available:\n{e}")
            bench = "SKIPPED (no reference data)"
    else:
        bench = "not applicable"

    print(f"snapshot written: {folder}")
    print("\n".join(totals))
    print(f"  benchmark.txt  {bench}")
    if dirty:
        print("  NOTE: working tree is dirty; the manifest records which files.")
    return folder


def _write(path, text):
    with open(path, "w", encoding="utf-8") as f:
        f.write(text.rstrip() + "\n")


def diff(old, new):
    """What moved between two snapshots, per drug.

    Compares whatever drugs both snapshots hold, so an older snapshot taken
    before a target was added still diffs cleanly against a newer one - it just
    reports nothing for the drugs it does not contain.
    """
    names = sorted({f[:-4] for f in os.listdir(f"{ROOT}/{new}") if f.endswith(".csv")}
                   & {f[:-4] for f in os.listdir(f"{ROOT}/{old}") if f.endswith(".csv")})
    missing = sorted({f[:-4] for f in os.listdir(f"{ROOT}/{new}") if f.endswith(".csv")}
                     - set(names))
    if missing:
        print(f"(only in {new}, not compared: {', '.join(missing)})")
    for drug in names:
        a, b = f"{ROOT}/{old}/{drug}.csv", f"{ROOT}/{new}/{drug}.csv"
        ra = {r["name"]: r for r in csv.DictReader(open(a, encoding="utf-8"))}
        rb = {r["name"]: r for r in csv.DictReader(open(b, encoding="utf-8"))}

        moved = []
        for name, rowb in rb.items():
            rowa = ra.get(name)
            if not rowa:
                continue
            delta = int(rowa["rank"]) - int(rowb["rank"])
            if delta or rowa["label"] != rowb["label"]:
                moved.append((abs(delta), delta, name, rowa, rowb))
        moved.sort(reverse=True)

        fa = sum(1 for r in ra.values() if r["label"] in ("broken", "weakened"))
        fb = sum(1 for r in rb.values() if r["label"] in ("broken", "weakened"))
        print(f"\n=== {drug} ===")
        print(f"flagged {fa} -> {fb}   ({fb - fa:+d});  {len(moved)} rows changed")
        if moved:
            print(f"  {'mutation':<9}{'rank':>14}{'risk':>18}   label")
            for _, delta, name, rowa, rowb in moved[:20]:
                lab = (f"{rowa['label']} -> {rowb['label']}"
                       if rowa["label"] != rowb["label"] else rowb["label"])
                print(f"  {name:<9}{rowa['rank']:>6} ->{rowb['rank']:>4} "
                      f"{float(rowa['risk']):>8.3f} ->{float(rowb['risk']):>7.3f}   {lab}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--diff":
        if len(args) != 3:
            raise SystemExit("usage: snapshot.py --diff OLD_FOLDER NEW_FOLDER")
        diff(args[1], args[2])
    elif args:
        take(args[0])
    else:
        raise SystemExit(
            "usage: snapshot.py LABEL            take a snapshot\n"
            "       snapshot.py --diff OLD NEW   compare two")

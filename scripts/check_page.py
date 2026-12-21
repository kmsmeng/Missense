# Check: the page runs, the scan works, and errors surface cleanly.
# Uses Streamlit's own headless test runner, so no browser is needed.
# Run from the project root:  python scripts/check_page.py

import csv
import html
import io
import os
import re
import sys
sys.path.insert(0, os.getcwd())

from streamlit.testing.v1 import AppTest

TIMEOUT = 240   # the first run downloads and parses the structure


def fresh():
    at = AppTest.from_file(os.path.join(os.getcwd(), "triage.py"), default_timeout=TIMEOUT)
    at.run()
    return at


def report(at, label):
    if at.exception:
        print(f"  {label}: EXCEPTION")
        for e in at.exception:
            print(f"    {e.value}")
        return False
    print(f"  {label}: ok")
    return True


def scan_with(drug):
    """A fresh page with one drug chosen and the pocket scanned."""
    at = fresh()
    at.selectbox[1].set_value(drug).run()
    at.button[0].click().run()
    return at


print("1. page loads")
at = fresh()
report(at, "initial render")
print(f"   widgets: {len(at.selectbox)} selectbox, {len(at.button)} button")
print(f"   no multi-select left over: {len(at.pills) == 0}")
print(f"   info shown: {[i.value[:44] for i in at.info]}")

print("\n2. scan one drug's pocket")
at.button[0].click().run()
if report(at, "after Scan"):
    body = " ".join(m.value for m in at.markdown)
    r = at.session_state["result"]
    print(f"   drug scanned: {r['drug']}")
    print(f"   ranked rows rendered: {body.count('rk-row')}")
    print(f"   matches the result: {body.count('rk-row') == len(r['ranked'])}")
    for expect in ["flagged for testing", "DISCOUNTED"]:
        print(f"   bar contains '{expect}': {expect in body}")
    print(f"   no matrix markup left: {'mx-t' not in body and 'VERDICT' not in body}")

    # These assert that the text the SERVICE composed reaches the page, not
    # that some string resembling a caveat appears somewhere in it. The old
    # check tested `'does not check ' in body`, which passed because
    # ui/heatmap.caption() appended a hardcoded sentence of its own and used
    # the real limitation only as a truthiness flag. So the service's text was
    # never displayed, the two drifted apart, and the check still passed.
    # Matching the actual strings is what makes that failure visible.
    # Compare against the ESCAPED text: the renderers run html.escape(), which
    # turns "protein's" into "protein&#x27;s", so a raw comparison fails on any
    # sentence containing an apostrophe even when it rendered perfectly.
    scope = html.escape(r["scope"])
    limitation = html.escape(r["limitation"])
    print(f"   SCOPE statement rendered: {scope in body}")
    print(f"   limitation rendered verbatim: {limitation in body}")
    print(f"   scope says absence is not safety: "
          f"{'Absence from this list is not evidence of safety' in body}")
    # The catalytic count is per-target now, so the old hardcoded "four
    # catalytic residues" would be wrong for a kinase whose beta-3 motif does
    # not match (MEK1 gets three) and for anything that is not a kinase (zero).
    print(f"   limitation does not hardcode a count: "
          f"{'four catalytic' not in body.lower()}")

print("\n3. the ranking is this drug's own, and strictly ordered")
r = at.session_state["result"]
risks = [x["risk"] for x in r["ranked"]]
print(f"   first three: {[x['name'] for x in r['ranked'][:3]]}")
print(f"   sorted worst first: {risks == sorted(risks, reverse=True)}")
print(f"   every row has a glyph: {all(x['glyph'] for x in r['ranked'])}")
print(f"   every row has a reason: {all(x['reason'] for x in r['ranked'])}")
print(f"   every row is flagged: "
      f"{all(x['label'] in ('broken', 'weakened') for x in r['ranked'])}")

print("\n4. the same mutation, opposite verdicts for different drugs")
# The claim the whole tool rests on: resistance belongs to a mutation PAIRED
# WITH A DRUG. T790M kills gefitinib and spares osimertinib, which was designed
# to bind past it. If these ever agree, the premise has broken.
for drug, want in (("gefitinib", True), ("osimertinib", False)):
    rr = scan_with(drug).session_state["result"]
    hit = next((x for x in rr["ranked"] if x["name"] == "T790M"), None)
    got = hit is not None
    print(f"   T790M flagged for {drug:<12} {str(got):<5} "
          f"{'ok' if got == want else 'MISS, wanted ' + str(want)}"
          + (f"  (rank {hit['rank']}, risk {hit['risk']})" if hit else ""))

print("\n5. the covalent case, and what the viability filter removed")
at_o = scan_with("osimertinib")
ro = at_o.session_state["result"]
top6 = [x["name"] for x in ro["ranked"][:6]]
print(f"   osimertinib top 6: {top6}")
print(f"   all at the bonded cysteine 797: {all(x.startswith('C797') for x in top6)}")
print(f"   C797S present: {any(x['name'] == 'C797S' for x in ro['ranked'])}")
d = ro["discounted"]
print(f"   discounted {d['count']} substitutions at {d['positions']}")
print(f"   none of them ranked: "
      f"{not any(x['position'] in d['positions'] for x in ro['ranked'])}")
print(f"   each carries a reason: {all(d['notes'].values())}")

print("\n6. the CSV a lab takes away")
btn = at_o.download_button
print(f"   download button present: {len(btn) == 1}")
if btn:
    import analysis.service as service
    rows = service.export_rows(ro)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=service.EXPORT_COLUMNS)
    w.writeheader()
    w.writerows(rows)
    parsed = list(csv.DictReader(io.StringIO(buf.getvalue())))
    print(f"   rows: {len(parsed)} (ranked: {len(ro['ranked'])})")
    print(f"   round-trips: {len(parsed) == len(ro['ranked'])}")
    print(f"   columns: {len(parsed[0]) if parsed else 0}")
    print(f"   no column empty-named: {all(parsed[0].keys())}")
    print(f"   filename: {service.export_filename(ro)}")

print("\n7. AlphaMissense is shown as context and never as a score")
body_o = " ".join(m.value for m in at_o.markdown)
print(f"   context panel rendered: {'AlphaMissense' in body_o}")
print(f"   caveat travels with it: {'not drug binding' in body_o}")
import analysis.scoring as scoring
src = io.open("analysis/scoring.py", encoding="utf-8").read()
print(f"   scoring.py does not import tolerance: {'tolerance' not in src.split('\"\"\"')[2]}")

# The one-screen layout is CSS, so this cannot prove it looks right (that
# needs a browser). What it CAN prove is that the hooks the CSS depends on
# are present. If any goes missing, the layout silently falls back to
# scrolling the whole page instead of raising an error.
print("\n8. one-screen layout hooks")
at = fresh()
at.button[0].click().run()
if report(at, "after Scan"):
    ids = []

    def walk(node):
        p = getattr(node, "proto", None)
        if p is not None and getattr(p, "id", ""):
            ids.append(p.id)
        if isinstance(getattr(node, "children", None), dict):
            for c in node.children.values():
                walk(c)

    walk(at._tree)
    for panel in ("setup", "scatter", "structure", "ranking", "strip"):
        print(f"   panel-{panel} container present: "
              f"{any(i.endswith('-panel-' + panel) for i in ids)}")

    css = [h.proto.body for h in at.html if "tr-avail" in h.proto.body]
    print(f"   one-screen CSS injected: {bool(css)}")
    if css:
        inner = re.sub(r"</?style>", "", css[0])
        print(f"   no angle bracket inside the CSS: {not re.search(r'<[/\w!]', inner)}")
    print(f"   evidence expander present: {len(at.expander) == 1}")

print("\ndone")

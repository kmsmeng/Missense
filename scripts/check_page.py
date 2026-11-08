# Step 7a check: the page runs, the scan works, and errors surface cleanly.
# Uses Streamlit's own headless test runner, so no browser is needed.
# Run from the project root:  python scripts/check_page.py

import os, re, sys
sys.path.insert(0, os.getcwd())

from streamlit.testing.v1 import AppTest

TIMEOUT = 240   # the first run downloads and parses three structures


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


print("1. page loads")
at = fresh()
report(at, "initial render")
print(f"   widgets: {len(at.selectbox)} selectbox, {len(at.button)} button, "
      f"{len(at.pills)} pills")
print(f"   info shown: {[i.value[:40] for i in at.info]}")

print("\n2. scan the pocket against all three candidates")
at.button[0].click().run()
if report(at, "after Scan"):
    body = " ".join(m.value for m in at.markdown)
    for expect in ["T790M", "C797S", "PROGRAM RISK", "VERDICT", "flagged for testing"]:
        print(f"   contains '{expect}': {expect in body}")
    print(f"   matrix rendered: {'mx-t' in body}")
    print(f"   limitation stated: {'mutant protein still works' in body}")

print("\n3. the matrix says opposite things about the same mutation")
# The claim the whole tool rests on: resistance belongs to a mutation PAIRED
# WITH A DRUG. If these ever agree across drugs, the premise has broken.
r = at.session_state["result"]
EXPECT = {"T790M": {"gefitinib": "broken", "osimertinib": "holds"},
          "C797S": {"osimertinib": "broken"}}
for name, expect in EXPECT.items():
    m = next((x for x in r["mutations"] if x["name"] == name), None)
    if m is None:
        print(f"   {name}: MISSING from the result")
        continue
    for drug, want in expect.items():
        got = m["by_drug"][drug]["label"]
        print(f"   {name} vs {drug:<12} {got:<9} "
              f"{'ok' if got == want else 'MISS, wanted ' + want}")

print("\n4. unticking every candidate is an error, not a crash")
at = fresh()
at.pills[0].set_value([]).run()
at.button[0].click().run()
if not at.exception:
    print(f"   error shown: {[e.value for e in at.error]}")
else:
    print("   EXCEPTION:", [e.value for e in at.exception])

print("\n5. scanning one candidate alone works")
# With a single drug there is no cross-drug reading, so program risk must be
# empty rather than 'every candidate breaks' on a sample of one.
at = fresh()
at.pills[0].set_value(["osimertinib"]).run()
at.button[0].click().run()
if report(at, "after single-drug scan"):
    r1 = at.session_state["result"]
    print(f"   drugs scanned: {r1['drugs']}")
    print(f"   program risk empty with one drug: {r1['program_risk'] == []}")

# The one-screen layout is CSS, so this cannot prove it looks right (that
# needs a browser). What it CAN prove is that the hooks the CSS depends on
# are present. If any goes missing, the layout silently falls back to
# scrolling the whole page instead of raising an error.
#   - the six panels, found by their st.container keys (CSS: .st-key-panel-*)
#   - the style block itself, injected with st.html
#   - no angle bracket inside the CSS: Streamlit's sanitiser drops the whole
#     style block if its text looks like it contains a tag, without a word
print("\n6. one-screen layout hooks")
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
    for panel in ("funnel", "setup", "scatter", "structure", "matrix", "strip"):
        print(f"   panel-{panel} container present: "
              f"{any(i.endswith('-panel-' + panel) for i in ids)}")

    css = [h.proto.body for h in at.html if "tr-avail" in h.proto.body]
    print(f"   one-screen CSS injected: {bool(css)}")
    if css:
        inner = re.sub(r"</?style>", "", css[0])
        print(f"   no angle bracket inside the CSS: {not re.search(r'<[/\w!]', inner)}")
    print(f"   evidence expander present: {len(at.expander) == 1}")

print("\ndone")

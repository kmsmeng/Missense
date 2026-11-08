# Step 7a check: the page runs, the button works, and errors surface cleanly.
# Uses Streamlit's own headless test runner, so no browser is needed.
# Run from the project root:  python scripts/check_page.py

import os, re, sys
sys.path.insert(0, os.getcwd())

from streamlit.testing.v1 import AppTest

TIMEOUT = 180   # the first run downloads and parses three structures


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
ok = report(at, "initial render")
print(f"   widgets: {len(at.selectbox)} selectbox, {len(at.checkbox)} checkbox, "
      f"{len(at.button)} button, {len(at.text_input)} text input")
print(f"   info shown: {[i.value[:40] for i in at.info]}")

print("\n2. rank T790M with all three drugs")
at.button[0].click().run()
if report(at, "after Rank"):
    body = " ".join(m.value for m in at.markdown)
    for expect in ["osimertinib", "Holds up", "Likely weakened", "erlotinib"]:
        print(f"   contains '{expect}': {expect.lower() in body.lower()}")

print("\n3. a bad mutation shows an error, not a crash")
at = fresh()
at.text_input[0].set_value("K790M").run()
at.button[0].click().run()
if not at.exception:
    print(f"   error shown: {[e.value for e in at.error]}")
else:
    print("   EXCEPTION:", [e.value for e in at.exception])

print("\n4. unticking drugs")
at = fresh()
for cb in at.checkbox:
    cb.uncheck()
at.run()
at.button[0].click().run()
if not at.exception:
    print(f"   error shown: {[e.value for e in at.error]}")
else:
    print("   EXCEPTION:", [e.value for e in at.exception])

print("\n5. scan mode (osimertinib, whose covalent residue is C797)")
at = fresh()
at.segmented_control[0].set_value("Scan").run()
if report(at, "switch to Scan"):
    at.radio[0].set_value("osimertinib").run()
    at.button[0].click().run()
    if report(at, "after Scan"):
        body = " ".join(m.value for m in at.markdown)
        print(f"   top suspects are at C797: {'C797' in body}")
        print(f"   honest note shown: {'not filtered out yet' in body}")

# The one-screen layout is CSS, so this cannot prove it looks right (that
# needs a browser). What it CAN prove is that the hooks the CSS depends on are
# on the page. If any goes missing, the layout silently falls back to
# scrolling the whole page instead of raising an error.
#   - the four panels, found by their st.container keys (CSS: .st-key-panel-*)
#   - the style block itself, injected with st.html
#   - no angle bracket inside the CSS: Streamlit's sanitiser drops the whole
#     style block if its text looks like it contains a tag, without a word
print("\n6. one-screen layout hooks")
at = fresh()
at.button[0].click().run()
if report(at, "after Rank"):
    ids = []

    def walk(node):
        p = getattr(node, "proto", None)
        if p is not None and getattr(p, "id", ""):
            ids.append(p.id)
        if isinstance(getattr(node, "children", None), dict):
            for c in node.children.values():
                walk(c)
    walk(at._tree)
    for panel in ("input", "structure", "ranked", "heatmap"):
        print(f"   panel-{panel} container present: "
              f"{any(i.endswith('-panel-' + panel) for i in ids)}")

    css = [h.proto.body for h in at.html if "tr-avail" in h.proto.body]
    print(f"   one-screen CSS injected: {bool(css)}")
    if css:
        inner = re.sub(r"</?style>", "", css[0])
        print(f"   no angle bracket inside the CSS: {not re.search(r'<[/\w!]', inner)}")
    print(f"   evidence expander present: {len(at.expander) == 1}")

print("\ndone")

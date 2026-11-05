# Step 7a check: the page runs, the button works, and errors surface cleanly.
# Uses Streamlit's own headless test runner, so no browser is needed.
# Run from the project root:  python scripts/check_page.py

import os, sys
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

print("\ndone")

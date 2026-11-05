"""Plain-language reasons, built from the evidence by template.

No language model here. Every sentence is assembled from numbers the pipeline
measured, so it cannot invent a mechanism that is not in the data. The plan
lists templates as the reliable alternative to an LLM; this is that, and the
Gemini layer can later sit on top of the same evidence.

Rule followed throughout: say what was measured, not what it means
biologically. "Residue 790 touches the drug at 3.4 A" is a fact we have.
"Reaches past the gatekeeper" is an interpretation we do not.
"""


def describe(r):
    """One or two sentences explaining a drug's vulnerability result."""
    if r.get("score") is None:
        return r.get("reason", "No result for this residue.")

    pos, alt, ref = r["pos"], r["alt"], r["ref"]
    c, a = r["contact"], r["anchor"]
    bits = []

    # 1. the anchor, if this drug has one
    if a["direct_hit"]:
        bits.append(
            f"This drug forms a covalent bond with {ref}{pos}, and the mutation "
            f"replaces that residue, so its anchor is lost.")
    elif a["covalent_residue"]:
        bits.append(
            f"This drug is held by a covalent bond to residue {a['covalent_residue']}, "
            f"so it depends less on any single other contact.")

    # 2. the contact at the mutated residue
    if c["in_contact"]:
        through = ("its side chain" if c["part"] == "side chain"
                   else "its backbone" if c["part"] == "backbone"
                   else "both its backbone and side chain")
        bits.append(
            f"Residue {ref}{pos} touches the drug at {c['distance']} angstroms "
            f"through {through}.")
        if c["part"] == "backbone":
            bits.append(
                "A substitution changes the side chain and leaves the backbone "
                "in place, so this contact is largely preserved.")
    elif not a["direct_hit"]:
        bits.append(
            f"Residue {ref}{pos} is {c['distance']} angstroms from the drug and "
            f"does not touch it.")

    # 3. what the substitution changes
    notes = r["substitution"]["notes"]
    if notes:
        bits.append(f"The change to {alt} " + _join(notes) + ".")

    return " ".join(bits)


def summarise(result):
    """One line for the whole ranking, for the top of the results panel."""
    ranked = [r for r in result["ranked"] if r.get("score") is not None]
    if not ranked:
        return "No drug could be scored against this mutation."

    m = result["mutation"]
    holds = [r["drug"] for r in ranked if r["label"] == "holds_up"]
    weak = [r["drug"] for r in ranked if r["label"] == "weakened"]

    change = f"{m['from']}{m['position']}{m['to']}"
    if holds and weak:
        return (f"Against {change}, {_join(holds)} look{_s(holds)} least affected "
                f"and {_join(weak)} look{_s(weak)} most at risk.")
    if weak and len(weak) == len(ranked):
        return f"Against {change}, every candidate looks at risk."
    if weak:
        return (f"Against {change}, {_join(weak)} look{_s(weak)} most at risk; "
                f"the rest are not clear-cut.")
    if holds and len(holds) == len(ranked):
        return f"Against {change}, no candidate looks clearly compromised."
    if holds:
        return (f"Against {change}, {_join(holds)} look{_s(holds)} least affected; "
                f"the rest are not clear-cut.")
    return f"Against {change}, the evidence is not clear-cut for any candidate."


def _join(names):
    if len(names) == 1:
        return names[0]
    return ", ".join(names[:-1]) + " and " + names[-1]


def _s(names):
    return "s" if len(names) == 1 else ""

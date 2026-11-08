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


def describe_cell(mutation, drug):
    """One sentence for a single matrix cell: this mutation against this drug.

    Shorter than describe(), because the matrix shows dozens at once. Same
    rule: only things the pipeline measured.
    """
    cell = mutation["by_drug"].get(drug, {})
    if cell.get("risk") is None:
        return cell.get("reason", "Not modelled in this drug's structure.")

    ev = cell["evidence"]
    c, a = ev["contact"], ev["anchor"]
    reach = mutation["reachability"]
    bits = []

    if a["direct_hit"]:
        bits.append(f"removes the residue {drug} bonds to")
    elif c["in_contact"]:
        bits.append(f"changes a residue touching {drug} at {c['distance']} A")
    else:
        bits.append(f"sits {c['distance']} A from {drug}, not touching")

    d_vol = ev["substitution"].get("volume_change")
    if d_vol is not None and abs(d_vol) > 30:
        bits.append(f"{'adds' if d_vol > 0 else 'removes'} {abs(d_vol):.0f} cubic angstroms")

    n = reach["codon_changes"]
    bits.append(f"needs {n} DNA base change{'s' if n > 1 else ''}")

    # not .capitalize(): that lowercases the rest, turning DNA into dna
    text = "; ".join(bits)
    return text[0].upper() + text[1:] + "."


def summarise_matrix(result):
    """The headline line above the matrix."""
    muts, drugs = result["mutations"], result["drugs"]
    shared = result["program_risk"]
    flagged = result["funnel"]["flagged"]

    if shared:
        return (f"{_join(shared)} break{_s(shared)} all {len(drugs)} candidates: "
                "a shared escape route, so a different chemotype is needed.")
    if not flagged:
        return ("No reachable substitution in the pocket is predicted to break "
                "any candidate.")
    top = muts[0]
    broken = [d for d in drugs if top["by_drug"].get(d, {}).get("label") == "broken"]
    if broken:
        return (f"{flagged} substitutions flagged. {top['name']} is the clearest "
                f"threat, breaking {_join(broken)}.")
    return f"{flagged} substitutions flagged, none breaking a candidate outright."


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

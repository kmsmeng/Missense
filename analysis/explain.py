"""Plain-language reasons, built from the evidence by template.

No language model here. Every sentence is assembled from numbers the pipeline
measured, so it cannot invent a mechanism that is not in the data. The plan
lists templates as the reliable alternative to an LLM; this is that, and the
Gemini layer can later sit on top of the same evidence.

Rule followed throughout: say what was measured, not what it means
biologically. "Residue 790 touches the drug at 3.4 A" is a fact we have.
"Reaches past the gatekeeper" is an interpretation we do not.
"""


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


def summarise_ranking(result):
    """The headline line above the ranked list: one drug, one sentence."""
    ranked, drug = result["ranked"], result["drug"].title()
    flagged = result["funnel"]["flagged"]
    scanned = result["funnel"]["in_pocket"]

    if not flagged:
        return (f"Of {scanned} pocket substitutions, none is predicted to cost "
                f"{drug} its grip.")

    top = ranked[0]
    broken = [r for r in ranked if r["label"] == "broken"]
    lead = (f"{flagged} of {scanned} pocket substitutions flagged for {drug}. "
            f"{top['name']} ranks first")

    if top["covalent_hit"]:
        return lead + f", removing the residue {drug} bonds to."
    if len(broken) > 1:
        return lead + f", with {len(broken)} predicted to break binding outright."
    return lead + "."

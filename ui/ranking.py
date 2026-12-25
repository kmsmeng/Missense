"""The ranked mutation list, and the dark bar above it.

The primary output of the tool: for one target and one drug, the substitutions
likeliest to cost that drug its grip, worst first.

This replaced a mutation x drug matrix. The matrix could answer "which mutation
threatens the most candidates", but it had to pick one row order for every drug
at once, and that order belongs to no single drug: osimertinib's own worst
threats are six substitutions at the cysteine it bonds to, and a shared ordering
buried them under mutations that affected all three candidates a little. A lab
holding one compound asks the narrower question, so the narrower answer is what
the screen gives.

Each row is two lines - the substitution and its verdict, then the measured
reason underneath - because the panel is narrow and a reason reads better on its
own line than squeezed into a fourth column.

Every verdict carries a glyph as well as a colour, so the reading never depends
on colour alone. No analysis here: every number comes from analysis/service.py.
"""

import html

from analysis.targets import TARGETS
from ui import theme


def header_html(result=None):
    """The one dark bar: name, what was scanned, and the funnel arithmetic.

    The funnel lives here rather than in a strip of its own. Two stacked
    full-width bars cost a whole row of a single-screen layout, and the three
    numbers are the headline, so they belong beside the name.
    """
    bits = [f'<span class="name">{html.escape(theme.NAME)}</span>']

    if result is None:
        bits.append(f'<span class="note">{html.escape(theme.TAGLINE)}</span>')
        return f'<div class="tr-bar">{"".join(bits)}</div>'

    bits.append(
        f'<span class="ctx">{html.escape(result["target"])} &middot; '
        f'{html.escape(result["pdb"])} &middot; '
        f'{html.escape(result["drug"].title())}</span>')

    f = result["funnel"]
    steps = [(f"{f['possible']:,}", "possible"),
             (f"{f['in_pocket']:,}", f"in the pocket ({f['pocket_residues']} residues)"),
             (f"{f['flagged']:,}", "flagged for testing")]
    cells = []
    for i, (n, label) in enumerate(steps):
        last = i == len(steps) - 1
        cells.append(
            f'<span class="fn-step">'
            f'<span class="fn-n{" danger" if last else ""}">{n}</span>'
            f'<span class="fn-l">{html.escape(label)}</span></span>')
    chain = '<span class="fn-arrow">&rarr;</span>'.join(cells)
    bits.append(f'<span class="fn">{chain}</span>')

    # What the viability filter removed. It sits where the matrix's
    # programme-risk alert used to: that alert needed two or more candidates to
    # mean anything, and with one drug it would have read "no shared route"
    # forever, which says nothing while looking like a finding.
    d = result.get("discounted") or {}
    if d.get("count"):
        where = ", ".join(str(p) for p in d["positions"])
        bits.append(
            f'<span class="fn-alert ok" title="Substitutions here would leave a '
            f'kinase that cannot catalyse, so they are not resistance routes.">'
            f'<span class="tag">DISCOUNTED</span>'
            f'{d["count"]} at catalytic {where}</span>')

    return f'<div class="tr-bar">{"".join(bits)}</div>'


def ranking_html(result, limit=None):
    """The ranked list, with the key and the discount note pinned under it."""
    rows_in = result["ranked"] if limit is None else result["ranked"][:limit]

    if not rows_in:
        return ('<div class="mx"><div class="mx-scroll">'
                '<div class="rk-empty">No substitution in this pocket is '
                'predicted to cost this drug its grip.</div></div></div>')

    alt_label = TARGETS.get(result["target"], {}).get(
        "literature_numbering", "literature numbering")

    rows = []
    for r in rows_in:
        bg, fg = theme.CELL_COLOR.get(r["label"], theme.CELL_COLOR["unknown"])
        n = r["reachability"]["codon_changes"]
        chip_bg, chip_fg = theme.REACH_COLOR[1 if n == 1 else 2]

        rows.append(
            f'<div class="rk-row">'
            f'<div class="rk-top">'
            f'<span class="rk-n">{r["rank"]}</span>'
            f'<span class="rk-m">{html.escape(r["name"])}</span>'
            # The same residue under the numbering this target's field uses.
            # Shown next to ours, not instead of it: on rpoB a TB reader needs
            # to see S450L to recognise the mutation at all, but the UniProt
            # number is what every other panel and the structure viewer use.
            + (f'<span class="rk-alt" title="{html.escape(alt_label)}">'
               f'{html.escape(r["literature_name"])}</span>'
               if r.get("literature_name") else '')
            + f'<span class="chip" style="background:{chip_bg};color:{chip_fg}" '
            f'title="Needs {n} DNA base change{"s" if n > 1 else ""}">'
            f'{html.escape(r["reachability"]["label"])}</span>'
            f'<span class="rk-v" style="background:{bg};color:{fg}" '
            f'title="risk {r["risk"]}">'
            f'<span class="g">{r["glyph"]}</span>'
            f'{html.escape(r["label_text"])}</span>'
            f'</div>'
            f'<div class="rk-why">{html.escape(r["reason"])}</div>'
            f'</div>')

    f = result["funnel"]
    more = (f'<div class="mx-more">{len(rows_in)} of {f["in_pocket"]} scored '
            f'&middot; scroll for the rest</div>' if len(rows_in) < f["in_pocket"]
            else '')

    key = " ".join(
        f'<span class="k"><span class="g">{v["glyph"]}</span>{v["text"]}</span>'
        for v in theme.CELL_KEY)

    return (
        '<div class="mx">'
        f'<div class="mx-scroll">{"".join(rows)}{more}</div>'
        f'<div class="mx-foot"><div class="mx-key">{key}</div></div>'
        '</div>')


def context_html(position, context, variant=None):
    """AlphaMissense for the selected residue. Shown, never scored.

    It is reported because "every substitution here scores as damaging" is true
    of most drug-pocket residues, and a reader should be able to see that rather
    than take our word for it. The caveat travels with the number, because
    AlphaMissense answers a different question from ours: see
    analysis/tolerance.py for why it is not in the score.
    """
    if not context:
        return ('<div class="am"><span class="am-h">AlphaMissense</span>'
                '<span class="am-x">no prediction for this position</span></div>')

    bits = [f'<span class="am-h">AlphaMissense &middot; {context["ref"]}{position}</span>']
    if variant:
        bits.append(f'<span class="am-v">{variant["score"]} '
                    f'{html.escape(variant["class"])}</span>')
    bits.append(
        f'<span class="am-x">position {html.escape(context["conservation"])}: '
        f'mean {context["mean"]}, {context["benign_count"]} of {context["n"]} '
        f'substitutions benign</span>')
    bits.append('<span class="am-x am-c">Predicts damage to the protein\'s own '
                'function, not drug binding. Not part of the ranking.</span>')
    return f'<div class="am">{"".join(bits)}</div>'


def scope_html(result):
    """The scope statement and the limitation, under the ranked list.

    Separate from the ranking table so it can never be scrolled away with it:
    this is the sentence a reader needs in order to interpret an EMPTY row
    correctly, and it is the one caveat that changes what they do next.

    Two sentences, deliberately in this order:

      scope       what the method cannot see at all. A mutation that confers
                  resistance without touching the drug is absent from the
                  ranking at every position, however it is scored. On
                  ABL1/imatinib that is 76 of 89 published resistance
                  mutations, so for some targets this is most of the answer.
      limitation  what it sees but scores imperfectly: folding is unchecked,
                  and the property term is direction-blind.

    Scope first because it is the one that can mislead by omission. A reader
    who believes the list is exhaustive will read a missing mutation as a
    negative result, which is the single most damaging way to misuse this.
    """
    if not result:
        return ""
    bits = []
    if result.get("scope"):
        bits.append(
            f'<div class="tr-scope"><span class="tr-scope-h">Scope</span>'
            f'{html.escape(result["scope"])}</div>')
    if result.get("limitation"):
        bits.append(f'<div class="tr-foot tr-lim">'
                    f'{html.escape(result["limitation"])}</div>')
    return "".join(bits)

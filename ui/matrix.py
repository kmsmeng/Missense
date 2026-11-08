"""The mutation x drug matrix, and the strips above and below it.

The primary output of the tool, so it gets the most careful treatment:

  - Read a ROW for shared risk: does this mutation threaten every candidate?
  - Read a COLUMN for one drug's weak spots.

Every cell carries a glyph as well as a colour, so the reading never depends
on colour alone: a cross for broken, a tilde for weakened, a dot for holds.
The glyph is the encoding and the colour is support, not the other way round.

Built as one HTML block rather than Streamlit widgets, so the scrolling body
and the pinned verdict strip can be laid out exactly. No analysis here: every
number comes from analysis/service.py.
"""

import html

from ui import theme


def _abbr(name):
    return name[:3].title()


def header_html(result=None, target=None):
    """The one dark bar: name, context, the funnel, and the shared-route alert.

    The funnel lives here rather than in a strip of its own. Two stacked
    full-width bars cost a whole row of a single-screen layout, and the three
    numbers are the headline, so they belong beside the name.
    """
    bits = [f'<span class="name">{html.escape(theme.NAME)}</span>']

    if result is None:
        bits.append(f'<span class="note">{html.escape(theme.TAGLINE)}</span>')
        return f'<div class="tr-bar">{"".join(bits)}</div>'

    drugs = result["drugs"]
    pdbs = ", ".join(sorted({result["pdb"][d] for d in drugs}))
    bits.append(
        f'<span class="ctx">{html.escape(result["target"])} &middot; {pdbs} '
        f'&middot; {len(drugs)} candidate{"s" if len(drugs) != 1 else ""} scanned</span>')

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

    shared = result.get("program_risk") or []
    if shared:
        names = ", ".join(shared[:2]) + (f" +{len(shared) - 2}" if len(shared) > 2 else "")
        alert = (f'<span class="fn-alert"><span class="tag">PROGRAM RISK</span>'
                 f'{html.escape(names)} break'
                 f'{"s" if len(shared) == 1 else ""} all '
                 f'{len(drugs)} candidates</span>')
    else:
        alert = ('<span class="fn-alert ok"><span class="tag">NO SHARED ROUTE</span>'
                 'nothing breaks every candidate</span>')

    bits.append(f'<span class="fn">{chain}</span>')
    bits.append(alert)
    return f'<div class="tr-bar">{"".join(bits)}</div>'


def matrix_html(result, limit=None):
    """The matrix itself, with the verdict strip pinned under it.

    Every flagged mutation is drawn by default and the body scrolls: the
    known cases sit around rank 40, so a truncated table would hide them.
    """
    drugs = result["drugs"]
    muts = result["mutations"] if limit is None else result["mutations"][:limit]

    head = "".join(
        f'<th class="d" title="{html.escape(d.title())}">{_abbr(d)}</th>' for d in drugs)

    rows = []
    for m in muts:
        cells = []
        for d in drugs:
            c = m["by_drug"].get(d, {})
            label = c.get("label", "unknown")
            bg, fg = theme.CELL_COLOR.get(label, theme.CELL_COLOR["unknown"])
            glyph = c.get("glyph") or "?"
            tip = c.get("reason") or "Not scored."
            risk = c.get("risk")
            tip = f"{m['name']} vs {d.title()}: {theme.CELL_TEXT.get(label, label)}" \
                  + (f" (risk {risk})" if risk is not None else "") + f". {tip}"
            cells.append(f'<td class="c" style="background:{bg};color:{fg}" '
                         f'title="{html.escape(tip)}">{glyph}</td>')

        n = m["reachability"]["codon_changes"]
        chip_bg, chip_fg = theme.REACH_COLOR[1 if n == 1 else 2]
        rows.append(
            f'<tr><td class="m">{html.escape(m["name"])}</td>'
            f'<td class="r"><span class="chip" style="background:{chip_bg};'
            f'color:{chip_fg}" title="Needs {n} DNA base change'
            f'{"s" if n > 1 else ""}">{m["reachability"]["label"]}</span></td>'
            + "".join(cells) + "</tr>")

    scanned = result["funnel"]["in_pocket"]
    more = (f'<div class="mx-more">{len(muts)} flagged of {scanned} scored '
            f'&middot; scroll for the rest</div>')

    verdict = "".join(
        f'<div class="v-cell" title="{html.escape(v["drug"].title())}: breaks '
        f'{v["breaks"]}, weakens {v["weakened"]}">'
        f'<div class="v-rank">{_ordinal(v["rank"])}</div>'
        f'<div class="v-sub">breaks {v["breaks"]}</div></div>'
        for v in sorted(result["verdicts"], key=lambda x: drugs.index(x["drug"])))

    key = " ".join(
        f'<span class="k"><span class="g">{v["glyph"]}</span>{v["text"]}</span>'
        for v in theme.CELL_KEY)

    return (
        '<div class="mx">'
        f'<div class="mx-scroll"><table class="mx-t">'
        f'<thead><tr><th class="l">MUTATION</th><th class="l">REACH</th>{head}</tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table>{more}</div>'
        f'<div class="mx-foot">'
        f'<div class="v-row"><div class="v-label">VERDICT</div>{verdict}</div>'
        f'<div class="mx-key">{key}</div>'
        f'</div></div>')


def _ordinal(n):
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"

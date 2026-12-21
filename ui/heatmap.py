"""Pocket-wide risk for one drug: every substitution at every pocket residue.

Form: a cell grid (pocket position across, new amino acid down). The job is
magnitude, so the colour is a SEQUENTIAL one-hue ramp, light to dark.

What changed, and why it matters: this used to be coloured by AlphaMissense
tolerance, which inverted the reading. A pale cell meant "the protein tolerates
this", which is exactly the condition for a resistance mutation, so the green
cells were the threats and the reader had to invert the colour in their head.
It is now coloured by the combined risk score for the selected drug, so dark
always means danger and there is nothing to translate.

Identity is never colour alone: the chosen cell carries a thick outline, the
original residue is drawn as a labelled blank in a distinct neutral, every
cell has a hover tooltip, and a table of the same numbers sits beside it.
"""

import html

import plotly.graph_objects as go

from ui import theme

# Rows grouped by side-chain chemistry rather than alphabetically, so related
# substitutions sit together and bands are readable.
AA_ORDER = "GAVLISTCMDNEQRKHFYWP"

# Sequential ramp, light -> dark = safe -> dangerous. Checked for monotonic
# OKLab lightness (0.955 down to 0.442, steps 0.062-0.105) and for text
# contrast at both ends (18.3:1 black on the lightest, 8.2:1 white on the
# darkest). One hue: never a rainbow for magnitude.
RISK_RAMP = ["#fdece6", "#f9d2c4", "#f2ad97", "#e8836a",
             "#d9604a", "#bc4231", "#8f2c20"]

# The label thresholds, marked on the colourbar so the grid and the matrix
# tell the same story. Kept in step with analysis/scoring.py.
HOLDS_BELOW, BROKEN_ABOVE = 0.15, 0.30

GRID_GAP = 2          # surface showing between cells

# The reference residue has no substitution to itself. Its cell must not read
# as "low risk", so it gets a clearly darker neutral than the ramp's lightest
# step (1.5:1 against it) plus the residue letter on top (8.6:1 text contrast).
EMPTY_CELL = "#c9c5bd"


def _colorscale():
    n = len(RISK_RAMP) - 1
    return [[i / n, c] for i, c in enumerate(RISK_RAMP)]


def risk_heatmap(grid, selected=None, height=210):
    """One heatmap of combined risk for the selected drug.

    grid      the dict from service.risk_grid()
    selected  (position, new_aa) to outline, or None
    """
    m = grid["matrix"].reindex(list(AA_ORDER))
    ref_seq, reach = grid["ref_seq"], grid["reach"]
    positions, rows = list(m.columns), list(m.index)

    # Pocket residues are not contiguous (718, 719, 726, 743, ...). Plotted
    # at their real numbers they would be spread by the gaps between them,
    # with a tick for every residue in between. They are columns in a grid,
    # not points on a number line, so the x values are column INDICES and
    # the residue numbers become tick labels. (A category axis would also
    # space them evenly, but then annotations and shapes have to mix string
    # and numeric coordinates, and Plotly quietly invents extra categories.)
    cols = list(range(len(positions)))
    labels = [str(p) for p in positions]

    def cell_text(alt, pos):
        ref = ref_seq.get(pos)
        v = m.loc[alt, pos]
        if ref is None or v != v:                 # v != v is a NaN test
            return f"{ref}{pos}: the original residue"
        band = ("holds" if v < HOLDS_BELOW
                else "binding broken" if v > BROKEN_ABOVE else "weakened")
        n = reach.get((pos, alt))
        nt = f"<br>{n} DNA base change{'s' if n and n > 1 else ''}" if n else ""
        return f"{ref}{pos}{alt}<br>risk {v:.2f} — {band}{nt}"

    hover = [[cell_text(alt, pos) for pos in positions] for alt in rows]

    fig = go.Figure(go.Heatmap(
        z=m.values, x=cols, y=rows, customdata=hover,
        colorscale=_colorscale(), zmin=0, zmax=1,
        xgap=GRID_GAP, ygap=GRID_GAP,
        hovertemplate="%{customdata}<extra></extra>", hoverongaps=False,
        colorbar=dict(
            title=dict(text="Risk", side="right", font=dict(size=10)),
            thickness=10, len=0.9, outlinewidth=0,
            tickvals=[0, HOLDS_BELOW, BROKEN_ABOVE, 1],
            ticktext=["0", f"{HOLDS_BELOW}<br>holds",
                      f"{BROKEN_ABOVE}<br>broken", "1"],
            tickfont=dict(size=8, color=theme.MUTED))))

    # the original residue at each position: a labelled blank
    for x, pos in enumerate(positions):
        ref = ref_seq.get(pos)
        if ref in rows:
            fig.add_annotation(x=x, y=ref, text=ref, showarrow=False,
                               font=dict(size=8, color="#4b4741"))

    if selected:
        pos, alt = selected
        if pos in positions:
            x = positions.index(pos)
            fig.add_shape(type="rect", x0=x - 0.5, x1=x + 0.5,
                          y0=-0.5, y1=len(rows) - 0.5,
                          line=dict(color=theme.TEXT, width=1), layer="above")
            if alt in rows:
                i = rows.index(alt)
                fig.add_shape(type="rect", x0=x - 0.5, x1=x + 0.5,
                              y0=i - 0.5, y1=i + 0.5,
                              line=dict(color=theme.TEXT, width=2.5), layer="above")

    fig.update_xaxes(title=None, side="bottom",
                     tickmode="array", tickvals=cols, ticktext=labels,
                     range=[-0.5, len(cols) - 0.5],
                     tickfont=dict(size=9), showgrid=False, zeroline=False,
                     ticks="", tickangle=0)
    fig.update_yaxes(title=None, autorange="reversed", tickfont=dict(size=9),
                     showgrid=False, zeroline=False, ticks="")
    fig.update_layout(
        height=height, margin=dict(t=6, b=26, l=22, r=8),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor=EMPTY_CELL,
        font=dict(color=theme.TEXT),
        hoverlabel=dict(bgcolor=theme.INK, font=dict(color="#ffffff", size=11),
                        bordercolor=theme.INK))
    return fig


def caption(drug, selected=None, limitation=None):
    """The sentence under the grid, naming what the colour means."""
    bits = [f"Every substitution at the pocket residues, scored against "
            f"<b>{drug.title()}</b>. Darker is more dangerous."]
    if selected:
        bits.append(f"The outlined cell is {selected[0]}{selected[1]}.")
    if limitation:
        # Render what was PASSED IN, not a copy of it.
        #
        # This used to append a hardcoded sentence and use `limitation` only as
        # a truthiness flag, which meant the text service.triage() composes was
        # never shown to anyone, and the two drifted: the hardcoded line still
        # said "any greasy-to-charged swap" after the service had stopped
        # saying that, and claimed a fixed count of catalytic residues after
        # that count became per-target. A caveat the app does not display is
        # not a caveat.
        bits.append(f"<i>{html.escape(limitation)}</i>")
    return " ".join(bits)

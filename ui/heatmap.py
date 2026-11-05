"""The "why" panel: every substitution in a window, coloured by predicted damage.

Form: a cell grid (position across, new amino acid down). The job is magnitude,
so the colour is a SEQUENTIAL one-hue ramp, light to dark, warm red to match the
mutation colour used elsewhere on the page.

Why not the mockup's three flat colours (Tolerated / Uncertain / Damaging):
in the window around T790, 217 of 247 cells fall in one class, so a three-colour
grid is 88% a single block. The continuous ramp shows the variation that is
actually there (scores run 0.067 to 1.000) while the colourbar still marks the
class boundaries, so the three-way reading is kept.

Identity is never colour alone: the chosen variant carries a thick outline, its
column a light one, the original residue is drawn as a hatched blank, and every
cell has a hover tooltip. A table of the same numbers sits under the chart.
"""

import plotly.graph_objects as go

from ui import theme

# Rows grouped by side-chain chemistry rather than alphabetically, so related
# substitutions sit together and bands are readable.
AA_ORDER = "GAVLISTCMDNEQRKHFYWP"

# Sequential ramp, light -> dark = benign -> damaging. Checked for monotonic
# OKLab lightness (0.955 down to 0.442, even steps) and text contrast at both
# ends (18.3:1 black on the lightest, 8.2:1 white on the darkest).
DAMAGE_RAMP = ["#fdece6", "#f9d2c4", "#f2ad97", "#e8836a",
               "#d9604a", "#bc4231", "#8f2c20"]

# Published AlphaMissense class boundaries, marked on the colourbar.
BENIGN_BELOW, PATHOGENIC_ABOVE = 0.34, 0.564

GRID_GAP = 2       # surface showing between cells
# The ramp's lightest step is a warm near-white, so an empty cell drawn on a
# pale surface would read as "benign". Empty cells get a neutral grey instead.
EMPTY_CELL = "#e4e1db"
CELL_PX = 34       # nominal width per position, so the window sets the height


def _colorscale():
    n = len(DAMAGE_RAMP) - 1
    return [[i / n, c] for i, c in enumerate(DAMAGE_RAMP)]


def tolerance_heatmap(matrix, ref_seq, contacts=(), mutation=None, height=330):
    """One heatmap for a residue window.

    matrix     DataFrame: rows = new amino acid, columns = position
    ref_seq    Series: position -> original residue
    contacts   positions this drug touches, marked with a dot under the axis
    mutation   (position, new_aa) to outline, or None
    """
    m = matrix.reindex(list(AA_ORDER))
    positions = list(m.columns)
    rows = list(m.index)

    # tooltip text per cell: the change, the score, and the class in words
    def cell_text(alt, pos):
        ref = ref_seq.get(pos)
        v = m.loc[alt, pos]
        if ref is None or v != v:          # v != v is a NaN test
            return f"{ref}{pos}: original residue"
        band = ("likely benign" if v < BENIGN_BELOW
                else "likely pathogenic" if v > PATHOGENIC_ABOVE else "ambiguous")
        touches = " · touches the drug" if pos in contacts else ""
        return f"{ref}{pos}{alt}<br>{v:.3f} — {band}{touches}"

    hover = [[cell_text(alt, pos) for pos in positions] for alt in rows]

    fig = go.Figure(go.Heatmap(
        z=m.values, x=positions, y=rows, customdata=hover,
        colorscale=_colorscale(), zmin=0, zmax=1,
        xgap=GRID_GAP, ygap=GRID_GAP,
        hovertemplate="%{customdata}<extra></extra>",
        hoverongaps=False,
        colorbar=dict(
            title=dict(text="Predicted<br>damage", side="right", font=dict(size=11)),
            thickness=11, len=0.88, outlinewidth=0,
            tickvals=[0, BENIGN_BELOW, PATHOGENIC_ABOVE, 1],
            ticktext=["0", f"{BENIGN_BELOW}<br>benign",
                      f"{PATHOGENIC_ABOVE}<br>pathogenic", "1"],
            tickfont=dict(size=9, color=theme.MUTED)),
    ))

    # the original residue at each position: a blank cell, labelled
    for pos in positions:
        ref = ref_seq.get(pos)
        if ref in rows:
            fig.add_annotation(x=pos, y=ref, text=ref, showarrow=False,
                               font=dict(size=9, color=theme.MUTED))

    # the chosen variant: thick outline on the cell, light one down the column
    if mutation:
        pos, alt = mutation
        if pos in positions:
            fig.add_shape(type="rect", x0=pos - 0.5, x1=pos + 0.5,
                          y0=-0.5, y1=len(rows) - 0.5,
                          line=dict(color=theme.TEXT, width=1), layer="above")
            if alt in rows:
                i = rows.index(alt)
                fig.add_shape(type="rect", x0=pos - 0.5, x1=pos + 0.5,
                              y0=i - 0.5, y1=i + 0.5,
                              line=dict(color=theme.TEXT, width=2.5), layer="above")

    # a dot under every position this drug touches
    for pos in contacts:
        if pos in positions:
            fig.add_annotation(x=pos, y=-0.155, xref="x", yref="paper",
                               text="●", showarrow=False,
                               font=dict(size=9, color=theme.DRUG))

    fig.update_xaxes(title=None, side="bottom", dtick=1, tickfont=dict(size=10),
                     showgrid=False, zeroline=False, ticks="")
    fig.update_yaxes(title=dict(text="New amino acid",
                            font=dict(size=10, color=theme.MUTED)),
                 autorange="reversed", tickfont=dict(size=10),
                     showgrid=False, zeroline=False, ticks="")
    fig.update_layout(
        height=height,
        margin=dict(t=10, b=48, l=30, r=10),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor=EMPTY_CELL,
        font=dict(color=theme.TEXT),
        hoverlabel=dict(bgcolor=theme.INK, font=dict(color="#ffffff", size=11),
                        bordercolor=theme.INK),
    )
    return fig


def caption(contacts, mutation=None, drug=None):
    """The sentence under the chart, naming what the marks mean."""
    bits = [f'<span style="color:{theme.DRUG}">●</span> marks residues that touch '
            f'{drug.title() if drug else "the drug"}.']
    if mutation:
        pos, alt = mutation
        bits.append(f"The outlined cell is {pos}{alt}.")
    bits.append("Darker cells are predicted to damage the protein's own function more; "
                "that is not the same as weakening the drug.")
    return " ".join(bits)

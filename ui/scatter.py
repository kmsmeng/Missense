"""The two-axis scatter: why only a handful of substitutions survive the scan.

Form: a scatter, because the job is the RELATIONSHIP between two scores, and
specifically the corner where both are high. Nothing else shows a filter doing
its work; a bar chart of the survivors would hide everything that was removed.

  x = reachability  (how few DNA base changes the substitution needs)
  y = disruption    (how much it would cost the drug's grip)

The threat zone is the top-right. The point of the panel is the mass of dots
OUTSIDE it: substitutions that would wreck the drug but need two or three base
changes at once, so they are not routes anyone will meet.

Identity is never colour alone. Flagged points are filled and dark; filtered-out
points are hollow, which is also the mockup's own device. Both are labelled in
the legend, and the matrix beside it is the table view of the same data.
"""

import plotly.graph_objects as go

from ui import theme

# Two categories, checked with the palette validator against a white surface:
# CVD separation dE 15.7 (deutan) / 26.7 (tritan), normal-vision dE 22.4.
# The grey is deliberately low-chroma: "filtered out" should recede.
FLAGGED = theme.MUTATION
FILTERED = "#9ca3af"

JITTER = 0.055      # reachability is 3 discrete values; spread them to see density


def threat_scatter(result, height=120, annotate="T790M"):
    """Disruption against reachability, with the threat zone marked."""
    points = result.get("scatter") or []
    if not points:
        return None

    # x is the codon distance, drawn right-to-left so "easier to reach" is right
    def x_of(p, i):
        base = {1: 1.0, 2: 0.55, 3: 0.1}[p["codon_changes"]]
        return base + ((i % 7) - 3) * JITTER

    groups = {True: {"x": [], "y": [], "t": []}, False: {"x": [], "y": [], "t": []}}
    for i, p in enumerate(points):
        g = groups[bool(p["flagged"])]
        g["x"].append(x_of(p, i))
        g["y"].append(p["disruption"])
        g["t"].append(f"{p['name']}<br>breaks binding {p['disruption']:.2f}"
                      f"<br>{p['codon_changes']} DNA base change"
                      f"{'s' if p['codon_changes'] > 1 else ''}")

    fig = go.Figure()

    # the threat zone: high on both axes
    fig.add_shape(type="rect", x0=0.78, x1=1.22, y0=0.30, y1=1.04,
                  fillcolor=theme.MUTATION, opacity=0.07,
                  line=dict(color=theme.MUTATION, width=1, dash="dot"), layer="below")
    fig.add_annotation(x=1.0, y=1.0, text="THREAT ZONE", showarrow=False,
                       font=dict(size=8, color=theme.MUTATION),
                       xanchor="center", yanchor="bottom")

    # filtered-out first, so flagged points draw on top
    fig.add_trace(go.Scatter(
        x=groups[False]["x"], y=groups[False]["y"], customdata=groups[False]["t"],
        mode="markers", name="filtered out",
        marker=dict(size=7, color="rgba(0,0,0,0)",
                    line=dict(color=FILTERED, width=1.3)),
        hovertemplate="%{customdata}<extra></extra>"))

    fig.add_trace(go.Scatter(
        x=groups[True]["x"], y=groups[True]["y"], customdata=groups[True]["t"],
        mode="markers", name="flagged",
        marker=dict(size=8, color=FLAGGED, opacity=0.85,
                    line=dict(color="#ffffff", width=1)),   # 2px surface ring
        hovertemplate="%{customdata}<extra></extra>"))

    # one annotated point, so the differentiator is legible without hovering
    named = next((p for p in points if p["name"] == annotate), None)
    if named:
        i = points.index(named)
        fig.add_annotation(x=x_of(named, i), y=named["disruption"], text=named["name"],
                           showarrow=True, arrowhead=0, arrowwidth=1,
                           arrowcolor=theme.TEXT, ax=18, ay=-16,
                           font=dict(size=9, color=theme.TEXT))

    fig.update_xaxes(
        title=dict(text="CAN HAPPEN →", font=dict(size=9, color=theme.MUTED)),
        range=[-0.05, 1.3], tickvals=[0.1, 0.55, 1.0],
        ticktext=["3 nt", "2 nt", "1 nt"], tickfont=dict(size=9, color=theme.MUTED),
        showgrid=False, zeroline=False, ticks="")
    fig.update_yaxes(
        title=dict(text="BREAKS BINDING ↑", font=dict(size=9, color=theme.MUTED)),
        range=[-0.05, 1.12], showticklabels=False,
        showgrid=False, zeroline=False, ticks="")
    fig.update_layout(
        height=height, margin=dict(t=6, b=22, l=24, r=8),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        showlegend=False,   # drawn as HTML by key_html(), see the module docstring
        font=dict(color=theme.TEXT),
        hoverlabel=dict(bgcolor=theme.INK, font=dict(color="#ffffff", size=11),
                        bordercolor=theme.INK))
    return fig


def key_html():
    """The legend, in HTML: Plotly's own collides with the ticks at this size."""
    return (
        f'<div class="tr-foot" style="display:flex;gap:0.9rem;flex-wrap:wrap;'
        f'align-items:center">'
        f'<span><span style="display:inline-block;width:8px;height:8px;'
        f'border-radius:50%;background:{FLAGGED};margin-right:0.3rem"></span>'
        f'flagged</span>'
        f'<span><span style="display:inline-block;width:8px;height:8px;'
        f'border-radius:50%;border:1.3px solid {FILTERED};'
        f'margin-right:0.3rem"></span>filtered out (2-3 base changes)</span>'
        f'</div>')

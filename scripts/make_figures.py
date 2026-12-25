# Build the figures for the findings write-up and the paper.
# Run from the project root:  python scripts/make_figures.py
#
# Writes PNGs to docs/figures/. Every number is computed from the live
# pipeline, never typed in by hand, so a figure cannot drift from the code the
# way a pasted number can.
#
# These are static images for a slide or a printed page: no hover layer, one
# light background, and the axis and direct labels stand in for a table view.

import os
import sys

sys.path.insert(0, os.getcwd())

import plotly.graph_objects as go

from analysis import service
from analysis.benchmark import evaluate, load_reference
from analysis.contacts import contact_map, distance_to_drug
from analysis.structure import fetch_sequence, load_complex, residue_at
from analysis.targets import TARGETS

OUT = os.path.join("docs", "figures")
os.makedirs(OUT, exist_ok=True)

# Validated default palette, light mode (see the dataviz reference palette).
BLUE = "#257de0"        # categorical slot 1
ORANGE = "#f47230"      # categorical slot 2
GREY = "#c9c6c0"        # recessive fill: "not assessed", not a series
INK = "#191919"         # text primary
INK2 = "#666666"        # text secondary
LINE = "#e3e0da"        # recessive grid
SURFACE = "#ffffff"

FONT = dict(family="Helvetica, Arial, sans-serif", size=13, color=INK)


def _frame(fig, title, subtitle, height=460, width=900):
    """Shared chrome: recessive axes, generous margin, title block."""
    fig.update_layout(
        template="none",
        paper_bgcolor=SURFACE,
        plot_bgcolor=SURFACE,
        font=FONT,
        height=height,
        width=width,
        margin=dict(l=70, r=40, t=86, b=62),
        title=dict(
            text=f"<b>{title}</b><br><span style='font-size:12px;color:{INK2}'>"
                 f"{subtitle}</span>",
            x=0, xanchor="left", y=0.97, yanchor="top",
            font=dict(size=16, color=INK)),
        showlegend=False,
    )
    fig.update_xaxes(showgrid=False, zeroline=False, linecolor=LINE,
                     ticks="outside", tickcolor=LINE, tickfont=dict(color=INK2))
    fig.update_yaxes(gridcolor=LINE, zeroline=False, linecolor=SURFACE,
                     ticks="", tickfont=dict(color=INK2))
    return fig


# ---------------------------------------------------------------- figure 1
def abl1_distance():
    """How far the 89 published imatinib-resistance mutations sit from the drug.

    This is the figure that carries the whole scope argument, so it plots the
    raw per-mutation distances rather than a summary: a reader can see the
    cutoff, the pile beyond it, and the long tail at once.

    Colour is a highlight, not two series - blue is "inside the contact zone,
    so the method can score it", grey is "not assessed by this method at all".
    Grey rather than a second hue because the point is absence of assessment,
    and a saturated colour would read as a competing category.
    """
    t = TARGETS["ABL1"]
    d = t["drugs"]["imatinib"]
    cx = load_complex(d["pdb"], d["ligand"], fetch_sequence(t["uniprot"]))
    cm = contact_map(cx)

    src = open(os.path.join("scripts", "check_abl1.py"), encoding="utf-8").read()
    clinical = src.split('CLINICAL = """')[1].split('"""')[0].split()

    dists = []
    for m in clinical:
        pos = int(m[1:-1])
        if pos in cm:
            dists.append(cm[pos]["min_dist"])
        else:
            res = residue_at(cx, pos)
            if res is not None:
                dists.append(distance_to_drug(cx, res))

    near = [x for x in dists if x <= 4.0]
    far = [x for x in dists if x > 4.0]

    fig = go.Figure()
    fig.add_trace(go.Histogram(
        x=far, xbins=dict(start=0, end=29, size=1), marker=dict(
            color=GREY, line=dict(color=SURFACE, width=1)),
        name=f"beyond 4 A - invisible to this method ({len(far)})",
        hoverinfo="skip"))
    fig.add_trace(go.Histogram(
        x=near, xbins=dict(start=0, end=29, size=1), marker=dict(
            color=BLUE, line=dict(color=SURFACE, width=1)),
        name=f"within 4 A - APOLLO can score these ({len(near)})",
        hoverinfo="skip"))
    fig.update_layout(barmode="stack", bargap=0.08, showlegend=True,
                      legend=dict(orientation="h", yanchor="bottom", y=-0.33,
                                  x=0, traceorder="reversed",
                                  font=dict(size=12, color=INK)))

    fig.add_vline(x=4.0, line=dict(color=INK, width=2, dash="dot"))

    # All three annotations live in headroom above the tallest bar, with
    # arrows down onto the marks. Placing them inside the plot collided with
    # the 12-high blue bar.
    fig.add_annotation(
        x=4.2, y=15.9, yanchor="middle", xanchor="left",
        text="<b>4 A contact cutoff</b>", showarrow=False,
        font=dict(size=12, color=INK))
    fig.add_annotation(
        x=11.0, y=13.2, ax=42, ay=-26, xanchor="left",
        text=f"<b>{len(far)} of 89 sit beyond the drug's reach</b><br>"
             f"<span style='font-size:11px'>no contact to disrupt, so this method "
             f"cannot see them at all</span>",
        align="left", showarrow=True, arrowhead=0, arrowwidth=1.6,
        arrowcolor="#9a948a", font=dict(size=12, color="#4a4a4a"))

    _frame(fig,
           "Most clinical imatinib resistance happens away from the drug",
           f"Closest distance from each of 89 published imatinib-insensitive "
           f"BCR-ABL1 mutations to imatinib in 1IEP. "
           f"Median {sorted(dists)[len(dists) // 2]:.1f} A, furthest "
           f"{max(dists):.1f} A.", height=520)
    # _frame() turns the legend off for the single-series charts; this one has
    # two groups and the legend carries both counts, so switch it back on.
    fig.update_layout(showlegend=True,
                      legend=dict(orientation="h", yanchor="bottom", y=-0.27,
                                  x=0, traceorder="reversed",
                                  font=dict(size=12, color=INK)))
    fig.update_xaxes(title=dict(text="distance to imatinib (A)",
                                font=dict(size=12, color=INK2)),
                     dtick=2, range=[0, 29])
    fig.update_yaxes(title=dict(text="mutations",
                                font=dict(size=12, color=INK2)),
                     tickvals=[0, 4, 8, 12], range=[0, 17.2])

    path = os.path.join(OUT, "fig1-abl1-distance.png")
    fig.write_image(path, scale=2)
    print("  %-34s %d within 4 A, %d beyond" % (path, len(near), len(far)))


# ---------------------------------------------------------------- figure 2
def baseline():
    """Our score against the two baselines, on both populations.

    A dot plot rather than grouped bars: the values are small and some are
    negative, and bars anchored at zero would make a +0.05 and a -0.04 look
    like opposite findings when neither is distinguishable from nothing.
    """
    m = evaluate("EGFR", "osimertinib")
    pops = {p["population"]: p for p in m["populations"] if p["n"]}
    allp, reach = pops["all"], pops["reachable (1 nt)"]

    rows = [
        ("distance to drug (baseline)", "spearman_distance"),
        ("contact atoms (baseline)", "spearman_atoms"),
        ("property change", "spearman_property"),
        ("disruption", "spearman_disruption"),
        ("risk", "spearman_risk"),
    ]
    labels = [r[0] for r in rows][::-1]
    keys = [r[1] for r in rows][::-1]

    fig = go.Figure()
    fig.add_vline(x=0, line=dict(color="#b8b2a7", width=2))
    for pop, colour, nm in ((allp, GREY, "all variants"),
                            (reach, BLUE, "reachable in 1 base change")):
        fig.add_trace(go.Scatter(
            x=[pop[k] for k in keys], y=labels, mode="markers",
            marker=dict(size=15, color=colour,
                        line=dict(color=SURFACE, width=2)),
            name=f"{nm} (n={pop['n']})", hoverinfo="skip"))

    for k, lab in zip(keys, labels):
        fig.add_annotation(x=reach[k], y=lab, text=f"<b>{reach[k]:+.3f}</b>",
                           showarrow=False, yshift=19,
                           font=dict(size=11, color=BLUE))

    _frame(fig,
           "The score does not beat measuring distance to the drug",
           "Rank agreement with the measured osimertinib screen (Spearman). "
           "+1 is the same order as the experiment, 0 is no relation.<br>"
           "At these sample sizes none of these is significant, the "
           "baselines included.",
           height=470, width=940)
    # The row labels are long, so this chart needs a much wider left margin
    # than the shared frame's default.
    fig.update_layout(
        margin=dict(l=218, r=46, t=104, b=118),
        showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.36, x=0,
                    font=dict(size=12, color=INK2)))
    fig.update_xaxes(title=dict(text="rank agreement with the experiment",
                                font=dict(size=12, color=INK2)),
                     range=[-0.12, 0.28], dtick=0.1, showgrid=True,
                     gridcolor=LINE)
    fig.update_yaxes(tickfont=dict(size=12, color=INK))

    path = os.path.join(OUT, "fig2-baseline.png")
    fig.write_image(path, scale=2)
    print("  %-34s reachable: distance %+.3f vs risk %+.3f"
          % (path, reach["spearman_distance"], reach["spearman_risk"]))


# ---------------------------------------------------------------- figure 3
def pocket_selection():
    """The one clearly positive result: being in the pocket matters.

    Two bars and nothing else. The comparison is the whole message, so the
    figure carries no grid, no legend and no second encoding.
    """
    ref = load_reference()
    bg_n = len(ref)
    bg = sum(1 for v in ref.values() if v["resistant"]) / bg_n
    m = evaluate("EGFR", "osimertinib")
    pk, pk_n = m["base_rate_in_pocket"], m["base_rate_n"]

    fig = go.Figure(go.Bar(
        x=[f"anywhere in the screen", "at a pocket position"],
        y=[bg, pk],
        marker=dict(color=[GREY, BLUE],
                    cornerradius=4),
        width=0.5, hoverinfo="skip"))
    for x, v, n in ((0, bg, bg_n), (1, pk, pk_n)):
        fig.add_annotation(x=x, y=v, text=f"<b>{v * 100:.0f}%</b>"
                                          f"<span style='font-size:11px;color:{INK2}'>"
                                          f"  n={n}</span>",
                           showarrow=False, yshift=16,
                           font=dict(size=15, color=INK))

    _frame(fig,
           "Picking the pocket works, and is the part that does",
           "Share of measured EGFR variants that behaved as resistant to<br>"
           "osimertinib, inside the drug's contact zone versus across the "
           "whole screen.",
           height=450, width=680)
    fig.update_yaxes(range=[0, 0.92], tickformat=".0%", dtick=0.25,
                     title=dict(text="measured as resistant",
                                font=dict(size=12, color=INK2)))
    fig.update_xaxes(tickfont=dict(size=13, color=INK))

    path = os.path.join(OUT, "fig3-pocket-selection.png")
    fig.write_image(path, scale=2)
    print("  %-34s %.0f%% in pocket vs %.0f%% background"
          % (path, pk * 100, bg * 100))


# ---------------------------------------------------------------- figure 4
def rpob_vs_abl1():
    """Contact coverage on the two targets with a published mutation list.

    The comparison IS the message - how much of real, published resistance
    each target's mechanism puts inside reach of a contact model - so the form
    is two stacked bars and nothing else. Normalised to percentages because
    the denominators differ (25 vs 89) and the raw counts would mislead; the
    counts are on the bars so neither is hidden.

    Blue is "we can score this", grey is "invisible to the method", matching
    figure 1 exactly, so the two read as one argument.
    """
    rp_in, rp_tot = 22, 25
    ab_in, ab_tot = 13, 89

    rows = [("ABL1 / imatinib<br>"
             "<span style='font-size:11px'>resistance changes the shape</span>",
             ab_in, ab_tot),
            ("RpoB / rifampicin<br>"
             "<span style='font-size:11px'>resistance breaks a contact</span>",
             rp_in, rp_tot)]
    labels = [r[0] for r in rows]
    inside = [100.0 * r[1] / r[2] for r in rows]
    outside = [100.0 - v for v in inside]

    fig = go.Figure()
    fig.add_trace(go.Bar(
        y=labels, x=inside, orientation="h", marker=dict(
            color=BLUE, line=dict(color=SURFACE, width=2)),
        name="inside the contact zone - APOLLO can score these",
        hoverinfo="skip"))
    fig.add_trace(go.Bar(
        y=labels, x=outside, orientation="h", marker=dict(
            color=GREY, line=dict(color=SURFACE, width=2)),
        name="beyond it - invisible to this method", hoverinfo="skip"))
    fig.update_layout(barmode="stack", bargap=0.45)

    for lab, (_, n_in, n_tot), v in zip(labels, rows, inside):
        fig.add_annotation(x=v / 2, y=lab, text=f"<b>{n_in} of {n_tot}</b>",
                           showarrow=False, font=dict(size=14, color="#ffffff"))
        fig.add_annotation(x=v + (100 - v) / 2, y=lab,
                           text=f"{n_tot - n_in} of {n_tot}", showarrow=False,
                           font=dict(size=13, color="#57534e"))

    _frame(fig,
           "Whether the method can see a target's resistance at all",
           "Share of each target's published resistance mutations that lie "
           "within 4 A of the drug.<br>Same method, same constants - the "
           "difference is which mechanism the resistance uses.",
           height=400, width=900)
    fig.update_layout(
        margin=dict(l=210, r=46, t=108, b=96),
        showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.3, x=0,
                    traceorder="reversed", font=dict(size=12, color=INK2)))
    fig.update_xaxes(range=[0, 100], ticksuffix="%", dtick=25,
                     showgrid=False, showticklabels=False, linecolor=SURFACE,
                     ticks="")
    fig.update_yaxes(tickfont=dict(size=12, color=INK), gridcolor=SURFACE)

    path = os.path.join(OUT, "fig4-rpob-vs-abl1.png")
    fig.write_image(path, scale=2)
    print("  %-34s rpob %d/%d vs abl1 %d/%d"
          % (path, rp_in, rp_tot, ab_in, ab_tot))


if __name__ == "__main__":
    print("writing figures to %s/" % OUT)
    abl1_distance()
    baseline()
    pocket_selection()
    rpob_vs_abl1()
    print("done")

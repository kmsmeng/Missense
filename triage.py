"""APOLLO: drug resistance triage. Streamlit page.

Run from the project root:  streamlit run triage.py

Pick a target and one drug, and get back the substitutions in that drug's
binding pocket most likely to cause resistance, ranked worst first, with the
measured reason on every row and a CSV to take to the bench.

This file is presentation only. Every number on screen comes from
analysis/service.py; nothing is computed here.

Layout: one dark bar carrying the name, the funnel numbers and what the
viability filter discounted; then setup and the two-axis scatter down the left,
the 3D structure as the hero in the centre, the ranked list on the right, and
the pocket-wide risk heatmap across the bottom. The page is one screen tall and
each panel scrolls inside its own card (see theme.FIT_CSS). Each panel is a
keyed container, which is how the CSS finds and sizes it.
"""

import streamlit as st
import streamlit.components.v1 as components

from analysis import service
from analysis.service import ServiceError
from ui import theme, viewer, heatmap, ranking, scatter

st.set_page_config(page_title="APOLLO", layout="wide")
theme.inject()

VIEWER_PX = 320     # starting height; the CSS stretches it to fill its card


# ---------- cached service calls ----------
# Scoring every pocket substitution against a structure is not something to
# repeat on every widget interaction.

@st.cache_data(show_spinner=False)
def run_triage(target, drug):
    return service.triage(target, drug)


@st.cache_data(show_spinner=False)
def get_grid(target, drug):
    return service.risk_grid(target, drug)


@st.cache_data(show_spinner=False)
def get_view(target, drug, pos):
    return service.structure_view(target, drug, pos)


@st.cache_data(show_spinner=False)
def get_context(target, pos):
    return service.position_context(target, pos)


@st.cache_data(show_spinner=False)
def get_variant(target, ref, pos, alt):
    return service.variant_context(target, ref, pos, alt)


# ---------- state ----------
st.session_state.setdefault("result", None)
st.session_state.setdefault("error", None)

# The bar carries the funnel numbers too, so it is drawn after the scan has
# run. A placeholder holds its position at the top of the page.
header_slot = st.empty()

# ---------- panels, declared before they are filled ----------
left, centre, right = st.columns([1, 1.85, 1.75], gap="small")
with left:
    with st.container(key="col-left"):
        setup_panel = st.container(border=True, key="panel-setup")
        scatter_panel = st.container(border=True, key="panel-scatter")
with centre:
    structure_panel = st.container(border=True, key="panel-structure")
with right:
    ranking_panel = st.container(border=True, key="panel-ranking")
strip_panel = st.container(border=True, key="panel-strip")


# ---------- 1. scan setup ----------
with setup_panel:
    theme.step(1, "Scan setup")

    targets = service.targets()
    target = st.selectbox("Target protein", list(targets),
                          format_func=lambda k: f"{k} ({targets[k].split('(')[0].strip()})")

    # One drug, not a multi-select. Resistance is a property of a mutation
    # paired with a specific molecule, and the ranking only means something
    # for one molecule at a time.
    all_drugs = list(service.drugs(target))
    drug = st.selectbox("Drug", all_drugs, format_func=str.title)

    go = st.button("Scan pocket", type="primary", width="stretch")

    download_slot = st.container()
    context_slot = st.container()

    if go:
        st.session_state["error"] = None
        try:
            st.session_state["result"] = run_triage(target, drug)
        except ServiceError as e:
            st.session_state["result"] = None
            st.session_state["error"] = str(e)

result = st.session_state["result"]
error = st.session_state["error"]

# Everything below reads the drug from the RESULT, never from the widget, so
# changing the selector without rescanning cannot mislabel what is on screen.
shown = result["drug"] if result else None


# ---------- the bar, now that the funnel numbers exist ----------
header_slot.markdown(ranking.header_html(result), unsafe_allow_html=True)


# ---------- 2. structure, the hero ----------
with structure_panel:
    theme.step(2, "Structure")

    focus = None
    if not result:
        components.html(viewer.placeholder_html(
            text="Scan the pocket to see the structure"), height=VIEWER_PX)
    else:
        names = [r["name"] for r in result["ranked"]]
        picked = st.selectbox("Mutation shown", names,
                              label_visibility="collapsed") if names else None
        focus = next((r for r in result["ranked"] if r["name"] == picked), None)

        try:
            view = get_view(result["target"], shown,
                            focus["position"] if focus else None)
            components.html(viewer.structure_html(view), height=VIEWER_PX)
            st.markdown(viewer.legend_html(), unsafe_allow_html=True)
        except ServiceError as e:
            components.html(viewer.placeholder_html(text=str(e)), height=VIEWER_PX)


# ---------- 3. the ranked list ----------
with ranking_panel:
    theme.step(3, f"Which mutation breaks {shown.title()}" if shown
               else "Which mutation breaks the drug")

    if error:
        st.error(error)
    elif not result:
        st.info("Pick a target and one candidate, then scan. The pocket is "
                "scored substitution by substitution, worst first.")
    else:
        st.markdown(f'<div class="tr-foot">{result["summary"]}</div>',
                    unsafe_allow_html=True)
        st.markdown(ranking.ranking_html(result), unsafe_allow_html=True)

        # The scope statement, directly under the list it qualifies rather
        # than in a help page nobody opens. The dangerous reading of this
        # tool is the ABSENT row - "not on the list" reads as "probably
        # safe", and for a contact-based score it often means "invisible to
        # this method". On ABL1/imatinib that is 76 of 89 published
        # resistance mutations. A reader who takes the list as exhaustive
        # stops looking in the one place the answer is, so this is the last
        # thing they should read before acting on the ranking.
        st.markdown(ranking.scope_html(result), unsafe_allow_html=True)


# ---------- the CSV and the residue context, filled now that focus is known ----------
with download_slot:
    if result:
        import csv
        import io

        buf = io.StringIO()
        rows = service.export_rows(result)
        w = csv.DictWriter(buf, fieldnames=service.EXPORT_COLUMNS)
        w.writeheader()
        w.writerows(rows)
        st.download_button(
            f"Download {len(rows)} rows (CSV)", buf.getvalue(),
            file_name=service.export_filename(result), mime="text/csv",
            width="stretch",
            help="Every number behind the ranking, one row per substitution.")

        # The whole result, for anyone who wants to check a number rather than
        # take it on trust. Small enough to show in full now that each row
        # carries only the evidence fields its sentence and the CSV need.
        with st.expander("Evidence"):
            st.json(result)

with context_slot:
    if result and focus:
        st.markdown(
            ranking.context_html(
                focus["position"],
                get_context(result["target"], focus["position"]),
                get_variant(result["target"], focus["from"],
                            focus["position"], focus["to"])),
            unsafe_allow_html=True)


# ---------- 4. why so few survive the filter ----------
with scatter_panel:
    theme.step(4, "Why only some are flagged")

    if not result:
        st.markdown(
            f'<div style="height:110px;border-radius:8px;border:1px dashed {theme.LINE};'
            f'color:{theme.MUTED};display:flex;align-items:center;'
            f'justify-content:center;font-size:0.8rem;text-align:center;padding:0 1rem">'
            f'Breaks binding, against how easily DNA can produce it</div>',
            unsafe_allow_html=True)
    else:
        fig = scatter.threat_scatter(result)
        if fig is not None:
            st.plotly_chart(fig, width="stretch", config={"displayModeBar": False})
        st.markdown(scatter.key_html(), unsafe_allow_html=True)


# ---------- 5. pocket-wide risk ----------
with strip_panel:
    if not result:
        theme.step(5, "Pocket-wide risk")
        st.markdown(
            f'<div style="height:90px;border-radius:8px;border:1px dashed {theme.LINE};'
            f'color:{theme.MUTED};display:flex;align-items:center;'
            f'justify-content:center;font-size:0.85rem">'
            f'Every substitution at every pocket residue, once you scan</div>',
            unsafe_allow_html=True)
    else:
        theme.step(5, f"Pocket-wide risk for {shown.title()} &middot; hover any cell")
        grid = get_grid(result["target"], shown)
        sel = (focus["position"], focus["to"]) if focus else None
        st.plotly_chart(heatmap.risk_heatmap(grid, selected=sel, height=140),
                        width="stretch", config={"displayModeBar": False})
        st.markdown(
            f'<div class="tr-foot">'
            f'{heatmap.caption(shown, sel, result.get("limitation"))}</div>',
            unsafe_allow_html=True)

"""Drug resistance triage: Streamlit page.

Run from the project root:  streamlit run triage.py

Scan a drug target's binding pocket against several candidate compounds at
once, and get back the substitutions most likely to cause resistance, with
which candidates each one breaks.

This file is presentation only. Every number on screen comes from
analysis/service.py; nothing is computed here.

Layout, as in Updated_UI.png: a funnel strip under the title, then setup and
the two-axis scatter down the left, the 3D structure as the hero in the
centre, the mutation x drug matrix on the right, and the pocket-wide risk
heatmap across the bottom. The page is one screen tall and each panel scrolls
inside its own card (see theme.FIT_CSS). Each panel is a keyed container,
which is how the CSS finds and sizes it.
"""

import streamlit as st
import streamlit.components.v1 as components

from analysis import service
from analysis.service import ServiceError
from ui import theme, viewer, heatmap, matrix, scatter

st.set_page_config(page_title="Resistance Triage", layout="wide")
theme.inject()

VIEWER_PX = 320     # starting height; the CSS stretches it to fill its card


# ---------- cached service calls ----------
# Scoring 400 substitutions against three structures is not something to
# repeat on every widget interaction.

@st.cache_data(show_spinner=False)
def run_scan(target, drugs):
    return service.scan_all(target, list(drugs))


@st.cache_data(show_spinner=False)
def get_grid(target, drug, drugs):
    return service.risk_grid(target, drug, list(drugs))


@st.cache_data(show_spinner=False)
def get_view(target, drug, pos):
    return service.structure_view(target, drug, pos)


# ---------- state ----------
st.session_state.setdefault("result", None)
st.session_state.setdefault("error", None)

theme.title_bar()

# ---------- panels, declared before they are filled ----------
with st.container(border=True, key="panel-funnel"):
    funnel_slot = st.empty()

left, centre, right = st.columns([1, 2.05, 1.5], gap="small")
with left:
    with st.container(key="col-left"):
        setup_panel = st.container(border=True, key="panel-setup")
        scatter_panel = st.container(border=True, key="panel-scatter")
with centre:
    structure_panel = st.container(border=True, key="panel-structure")
with right:
    matrix_panel = st.container(border=True, key="panel-matrix")
strip_panel = st.container(border=True, key="panel-strip")


# ---------- 1. scan setup ----------
with setup_panel:
    theme.step(1, "Scan setup")

    targets = service.targets()
    target = st.selectbox("Target protein", list(targets),
                          format_func=lambda k: f"{k} ({targets[k].split('(')[0].strip()})")

    all_drugs = list(service.drugs(target))
    # pills rather than a checkbox each: the panel has to hold the scatter
    # below it, and three stacked checkboxes cost twice the height
    chosen = st.pills("Candidates", all_drugs, selection_mode="multi",
                      default=all_drugs, format_func=str.title) or []

    go = st.button("Scan pocket", type="primary", width="stretch")

    evidence_slot = st.container()

    if go:
        st.session_state["error"] = None
        try:
            st.session_state["result"] = run_scan(target, tuple(chosen))
        except ServiceError as e:
            st.session_state["result"] = None
            st.session_state["error"] = str(e)

result = st.session_state["result"]
error = st.session_state["error"]

with evidence_slot:
    if result:
        with st.expander("Evidence"):
            st.json(result)


# ---------- funnel strip ----------
with funnel_slot:
    if result:
        st.markdown(matrix.funnel_html(result), unsafe_allow_html=True)
    else:
        st.markdown(
            f'<div class="fn"><span class="fn-l">Pick your candidates and '
            f'press <b>Scan pocket</b> to see how a whole protein narrows to '
            f'a shortlist.</span></div>', unsafe_allow_html=True)


# ---------- 2. structure, the hero ----------
with structure_panel:
    theme.step(2, "Structure")

    shown = None
    if not result:
        components.html(viewer.placeholder_html(
            text="Scan the pocket to see the structure"), height=VIEWER_PX)
    else:
        drugs = result["drugs"]
        top = result["mutations"][0] if result["mutations"] else None
        c1, c2 = st.columns([1.35, 1])
        shown = c1.selectbox("Drug shown", drugs, format_func=str.title,
                             label_visibility="collapsed")
        names = [m["name"] for m in result["mutations"]]
        picked = c2.selectbox("Mutation", names, label_visibility="collapsed") \
            if names else None

        focus = next((m for m in result["mutations"] if m["name"] == picked), top)
        try:
            view = get_view(target, shown, focus["position"] if focus else None)
            components.html(viewer.structure_html(view), height=VIEWER_PX)
            st.markdown(viewer.legend_html(), unsafe_allow_html=True)
        except ServiceError as e:
            components.html(viewer.placeholder_html(text=str(e)), height=VIEWER_PX)


# ---------- 3. the matrix ----------
with matrix_panel:
    theme.step(3, "Which mutation breaks which drug")

    if error:
        st.error(error)
    elif not result:
        st.info("Read a row for shared risk across candidates, or a column "
                "for one candidate's weak spots.")
    else:
        st.markdown(f'<div class="tr-foot">{result["summary"]}</div>',
                    unsafe_allow_html=True)
        st.markdown(matrix.matrix_html(result), unsafe_allow_html=True)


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
    if not result or not shown:
        theme.step(5, "Pocket-wide risk")
        st.markdown(
            f'<div style="height:90px;border-radius:8px;border:1px dashed {theme.LINE};'
            f'color:{theme.MUTED};display:flex;align-items:center;'
            f'justify-content:center;font-size:0.85rem">'
            f'Every substitution at every pocket residue, once you scan</div>',
            unsafe_allow_html=True)
    else:
        theme.step(5, f"Pocket-wide risk for {shown.title()} · hover any cell")
        grid = get_grid(target, shown, tuple(result["drugs"]))
        sel = (focus["position"], focus["to"]) if focus else None
        st.plotly_chart(heatmap.risk_heatmap(grid, selected=sel, height=140),
                        width="stretch", config={"displayModeBar": False})
        st.markdown(
            f'<div class="tr-foot">'
            f'{heatmap.caption(shown, sel, result.get("limitation"))}</div>',
            unsafe_allow_html=True)

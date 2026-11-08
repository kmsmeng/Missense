"""Drug resistance triage: Streamlit page.

Run from the project root:  streamlit run triage.py

This file is presentation only. Every number on screen comes from
analysis/service.py; nothing is computed here.

Layout, as in UI_v3.png: input down the left at full height; on the right,
structure and ranking side by side with the heatmap underneath. The page is
one screen tall and each panel scrolls inside its own card (theme.inject).
Each panel is an st.container with a "panel-..." key, which is how the CSS
finds and sizes it.
"""

import streamlit as st
import streamlit.components.v1 as components

from analysis import service
from analysis.service import ServiceError
from ui import theme, viewer, heatmap

st.set_page_config(page_title="Resistance Triage", layout="wide")
theme.inject()
theme.title_bar()

VIEWER_PX = 372     # the viewer's starting height; the CSS stretches it to fill its card


# ---------- cached service calls ----------
# Loading a structure means parsing an mmCIF file, so it is done once and
# reused. The service layer caches the complexes; this caches the results.

@st.cache_data(show_spinner=False)
def run_rank(target, mutation, drugs):
    return service.rank(target, mutation, list(drugs))


@st.cache_data(show_spinner=False)
def run_scan(target, drug):
    return service.scan(target, drug, limit=25)


@st.cache_data(show_spinner=False)
def get_view(target, drug, pos):
    return service.structure_view(target, drug, pos)


@st.cache_data(show_spinner=False)
def get_heatmap(target, start, end):
    return service.heatmap(target, start, end)


# ---------- state ----------
st.session_state.setdefault("span", 6)
st.session_state.setdefault("result", None)
st.session_state.setdefault("error", None)

left, right = st.columns([1, 3.3], gap="medium")
with right:
    top_mid, top_right = st.columns([1.6, 1], gap="medium")

# ---------- 1. input ----------
with left:
    with st.container(border=True, key="panel-input"):
        theme.step(1, "Input")

        mode = st.segmented_control("Mode", ["Single mutation", "Scan"],
                                    default="Single mutation",
                                    label_visibility="collapsed")

        targets = service.targets()
        target = st.selectbox("Target protein", list(targets),
                              format_func=lambda k: f"{k} ({targets[k].split('(')[0].strip()})")

        all_drugs = list(service.drugs(target))

        if mode == "Single mutation":
            mutation = st.text_input("Mutation", value="T790M",
                                     help="A single substitution, e.g. T790M, p.T790M or Thr790Met")
            st.caption("Pick one drug to check it, or two or more to rank them.")
            chosen = [d for d in all_drugs if st.checkbox(d.title(), value=True, key=f"d_{d}")]
            go = st.button("Rank candidates", type="primary", width='stretch')
            st.caption("Prioritises candidates for lab testing. "
                       "It does not replace wet lab validation.")

            if go:
                st.session_state["error"] = None
                try:
                    st.session_state["result"] = run_rank(target, mutation, tuple(chosen))
                except ServiceError as e:
                    st.session_state["result"] = None
                    st.session_state["error"] = str(e)

        else:
            drug = st.radio("Drug", all_drugs, format_func=str.title)
            go = st.button("Scan pocket", type="primary", width='stretch')
            st.caption("Tries every substitution at the pocket residues and ranks "
                       "the likeliest resistance routes.")
            if go:
                st.session_state["error"] = None
                try:
                    st.session_state["result"] = run_scan(target, drug)
                except ServiceError as e:
                    st.session_state["result"] = None
                    st.session_state["error"] = str(e)

result = st.session_state["result"]
error = st.session_state["error"]
is_scan = bool(result and "drug" in result)

# ---------- 2. structure view ----------
with top_mid:
    with st.container(border=True, key="panel-structure"):
        theme.step(2, "Structure view")

        if not result:
            components.html(viewer.placeholder_html(), height=VIEWER_PX)
        else:
            if is_scan:
                shown = result["drug"]
                focus_pos = result["ranked"][0]["pos"] if result["ranked"] else None
                st.caption(f"Showing {shown.title()} ({result['pdb']}), "
                           f"marked at the top-ranked position.")
            else:
                names = [r["drug"] for r in result["ranked"]]
                shown = st.radio("Drug shown", names, horizontal=True,
                                 format_func=str.title, label_visibility="collapsed")
                focus_pos = result["mutation"]["position"]

            try:
                view = get_view(target, shown, focus_pos)
                components.html(viewer.structure_html(view), height=VIEWER_PX)
                st.markdown(viewer.legend_html(), unsafe_allow_html=True)
            except ServiceError as e:
                components.html(viewer.placeholder_html(text=str(e)), height=VIEWER_PX)

# ---------- 3. results ----------
with top_right:
    with st.container(border=True, key="panel-ranked"):
        theme.step(3, "Scan results" if is_scan else "Ranked candidates")

        if error:
            st.error(error)
        elif not result:
            st.info("Enter a mutation and pick your candidates, then press "
                    "**Rank candidates**.")
        elif is_scan:
            st.caption(f"{result['total']} substitutions across "
                       f"{len(result['pocket_residues'])} pocket residues, "
                       f"highest risk first.")
            for r in result["ranked"][:8]:
                am = r.get("tolerance")
                st.markdown(
                    f'<div class="tr-card"><div class="top">'
                    f'<span class="title">{r["text"]}</span>'
                    f'{theme.badge(r["label"], r["label_text"])}</div>'
                    f'<div class="meta">score {r["score"]}'
                    + (f' &middot; AlphaMissense {am["score"]}' if am else '')
                    + '</div></div>',
                    unsafe_allow_html=True)
            st.markdown(f'<div class="tr-foot">{result["note"]}</div>',
                        unsafe_allow_html=True)
        else:
            st.markdown(f"**{result['summary']}**")
            for entry in result["ranked"]:
                st.markdown(theme.drug_card(entry), unsafe_allow_html=True)
            st.markdown('<div class="tr-foot">Send the top candidates to the lab first.</div>',
                        unsafe_allow_html=True)
            for w in result["warnings"]:
                st.warning(w)

        # the raw result, so any sentence above can be checked; it scrolls
        # inside this card rather than lengthening the page
        if result:
            with st.expander("Evidence behind this result"):
                st.json(result)

# ---------- 4. why: the tolerance heatmap ----------
with right:
    with st.container(border=True, key="panel-heatmap"):
        if not result:
            theme.step(4, "Why: mutation tolerance heatmap")
            st.markdown(
                f'<div style="height:150px;border-radius:10px;border:1px dashed {theme.LINE};'
                f'color:{theme.MUTED};display:flex;align-items:center;justify-content:center;'
                f'font-size:0.88rem">Rank or scan to see the surrounding residues</div>',
                unsafe_allow_html=True)
        else:
            if is_scan:
                centre = result["ranked"][0]["pos"] if result["ranked"] else None
                mark = ((centre, result["ranked"][0]["alt"]) if result["ranked"] else None)
            else:
                centre = result["mutation"]["position"]
                mark = (centre, result["mutation"]["to"])

            span = st.session_state["span"]
            start, end = max(1, centre - span), centre + span
            theme.step(4, f"Why: mutation tolerance heatmap (residues {start}-{end})")

            h = get_heatmap(target, start, end)
            contacts = h["contacts"].get(shown, [])
            fig = heatmap.tolerance_heatmap(h["matrix"], h["ref_seq"],
                                            contacts=contacts, mutation=mark)
            st.plotly_chart(fig, width='stretch',
                            config={"displayModeBar": False})
            st.markdown(f'<div class="tr-foot">{heatmap.caption(contacts, mark, shown)}</div>',
                        unsafe_allow_html=True)

            c1, c2 = st.columns([3, 1])
            c1.slider("Residues either side", 3, 20, key="span")
            with c2.popover("View as table"):
                st.dataframe(h["matrix"].round(3), width='stretch')

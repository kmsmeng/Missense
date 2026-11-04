from dotenv import load_dotenv
load_dotenv()

import copy

import pandas as pd
import streamlit as st

# 3d viewer using the py3Dmol
import streamlit.components.v1 as components
from core.viewer import structure_html, placeholder_html

from core.parse import parse_variant, VariantParseError
from core.evidence import build_evidence, finalize
from core.explain import explain, ExplanationError

# alphamissense heatmap
from core.heatmap import load_matrix, make_heatmap

# chart plot
import plotly.graph_objects as go
from core.aa import AA

# css style
from core.style import inject_css, header_html


st.set_page_config(page_title="VariantLens", layout="wide")
inject_css()

header_slot = st.empty()
header_slot.markdown(header_html(), unsafe_allow_html=True)


@st.cache_resource
def load_clinvar():
    return pd.read_parquet("data/clinvar_slim.parquet")


@st.cache_resource
def _evidence_store():
    return {}


def get_evidence(gene, ref, pos, alt, df):
    """Cache only complete lookups. st.cache_data would also cache a result
    where a source timed out, and the timeout would stick until it expired."""
    key = (gene, ref, pos, alt)
    store = _evidence_store()
    if key not in store:
        ev = finalize(build_evidence(gene, ref, pos, alt, df))
        if any(s in ("timeout", "error") for s in ev["sources"].values()):
            return ev
        store[key] = ev
    return copy.deepcopy(store[key])

# cache for heatmap matrix
@st.cache_data(show_spinner=False)
def get_matrix(acc):
    return load_matrix(acc)



# with st.form("lookup"):
#     text = st.text_input("Protein variant", value="TP53 R175H",
#                          help="A gene and a protein change, e.g. TP53 R175H")
#     submitted = st.form_submit_button("Explain")


SAMPLES = {
    "TP53 R175H": "Cancer hotspot, pathogenic",
    "TP53 P72R": "Common variant, benign",
}


def pick(sample):
    st.session_state["variant_text"] = sample
    st.session_state["run_now"] = True


# header and input
# st.title("VariantLens")
# st.caption("Research and education tool, not clinical advice.")

st.session_state.setdefault("variant_text", "TP53 R175H")
with st.form("lookup"):
    c_in, c_btn = st.columns([5, 1])
    text = c_in.text_input("Protein variant", key="variant_text",
                           label_visibility="collapsed",
                           placeholder="A gene and a protein change, e.g. TP53 R175H")
    submitted = c_btn.form_submit_button("Explain", use_container_width=True)

sample_cols = st.columns(len(SAMPLES) + 1)
sample_cols[0].caption("Try an example:")
for col, (sample, note) in zip(sample_cols[1:], SAMPLES.items()):
    col.button(f"{sample} · {note}", on_click=pick, args=(sample,))


msg = st.container()   # error messages appear here, right under the input

# ---------- layout: containers are created now and filled later ----------
left, right = st.columns([5, 4], gap="large")
# tab_pos, tab_prot, tab_ev, tab_help = st.tabs(
#     ["This position", "Whole protein", "Evidence", "How to read this"])
with st.container(border=True):
    tab_pos, tab_prot, tab_ev, tab_help = st.tabs(
        ["This position", "Whole protein", "Evidence", "How to read this"])

# viewer_slot = left.empty()
viewer_slot = left.container(border=True).empty()
with viewer_slot.container():
    components.html(placeholder_html(), height=470)

# right_slot = right.empty()
right_slot = right.container(border=True).empty()
with right_slot.container():
    st.info("Enter a variant above, or pick an example, to see the evidence and explanation here.")

with tab_help:
    st.markdown("""
- **Explanation:** written by a language model from the evidence and nothing else. The exact evidence is in the Evidence tab so you can check it.
- **3D structure:** AlphaFold's *prediction* of the normal protein, not a mutated one. Blue regions are confident and red regions are uncertain. Your residue is magenta.
- **Charts:** AlphaMissense's predicted pathogenicity for substitutions, from 0 (likely benign) to 1 (likely pathogenic). These are model predictions, not lab results.
- **ClinVar:** classifications submitted by labs and expert panels. "Reviewed by expert panel" is stronger evidence than a single submitter. No entry means no record, not harmless.
- **Not checked:** population frequency (gnomAD) isn't queried yet.
""")


run = submitted or st.session_state.pop("run_now", False)


def fail(text):
    msg.error(text)
    st.stop()


if run:
    try:
        v = parse_variant(text)
    except VariantParseError as e:
        fail(str(e))

    with st.spinner("Collecting evidence..."):
        ev = get_evidence(v.gene, v.ref, v.pos, v.alt, load_clinvar())


    # problems with the input itself: stop before asking the model anything
    status = ev["sources"].get("uniprot")
    if status == "timeout":
        fail("UniProt could not be reached. Try again in a moment.")
    if status == "no_record":
        fail(f"No reviewed human protein was found for the gene '{v.gene}'.")
    check = ev.get("protein", {}).get("ref_check", "")
    if check.startswith("mismatch"):
        actual = check.split("actual: ")[1].rstrip(")")
        if actual == "None":
            fail(f"Position {v.pos} is beyond the end of {v.gene} "
                 f"({ev['protein']['length']} residues).")
        fail(f"Position {v.pos} of {v.gene} is {actual}, not {v.ref}. "
             "Check the residue number.")



    header_slot.markdown(header_html(ev, v), unsafe_allow_html=True)
    # left: 3d viewer using py3Dmol
    with viewer_slot.container():
        if ev["sources"].get("alphafold") == "ok":
            pdb_path = f"data/cache/AF-{ev['protein']['uniprot']}.pdb"
            components.html(structure_html(pdb_path, v.pos), height=470)
            st.caption("Colored by AlphaFold confidence (pLDDT): blue = high, red = low. "
                       "The mutated residue is magenta.")
        else:
            st.info("The 3D structure could not be loaded, but the evidence is still available.")



    # ----- tab: this position -----
    with tab_pos:
        if "scan" in ev:
            aas = sorted(ev["scan"])
            scores = [ev["scan"][a] for a in aas]
            fig = go.Figure(go.Bar(
                x=[f"{a}<br>{AA[a][0]}" for a in aas],
                y=scores,
                customdata=[AA[a][1] for a in aas],
                hovertemplate="%{customdata}: %{y:.3f}<extra></extra>",
                marker=dict(color=scores, colorscale="RdBu_r", cmin=0, cmax=1,
                            line=dict(width=[3 if a == v.alt else 0 for a in aas], color="black")),
            ))
            fig.add_hline(y=0.34, line_dash="dot")
            fig.add_hline(y=0.564, line_dash="dot")
            for y, label in [(0.17, "Likely benign"), (0.45, "Ambiguous"), (0.78, "Likely pathogenic")]:
                fig.add_annotation(xref="paper", yref="y", x=1.01, y=y, text=label,
                                   showarrow=False, xanchor="left")
            fig.update_layout(title=f"All substitutions at {v.ref}{v.pos} (AlphaMissense)",
                              xaxis_title="New amino acid", yaxis_title="Pathogenicity score",
                              yaxis_range=[0, 1], height=340,
                              margin=dict(t=50, b=40, r=130))
            st.plotly_chart(fig, use_container_width=True)
            st.caption("Your variant has a black outline. Zone boundaries are approximate "
                       "cutoffs (about 0.34 and 0.56).")
        else:
            st.info("No AlphaMissense scores were available for this position.")

    # tab: whole protein
    # tab: alphamissense heatmap
    with tab_prot:
        if ev["sources"].get("alphamissense") == "ok":
            try:
                matrix, ref_seq = get_matrix(ev["protein"]["uniprot"])
            except FileNotFoundError:
                st.info("The heatmap needs the AlphaMissense file, which isn't cached yet. "
                        "Clear the app cache and run the lookup again.")
            else:
                st.plotly_chart(make_heatmap(matrix, ref_seq, v.pos, v.alt),
                                use_container_width=True)
                st.caption("Every possible substitution across the protein. Your variant is the "
                           "cell with the thick outline; black cells are the original residue. "
                           "Drag the slider underneath to move along the protein.")
        else:
            st.info("No AlphaMissense data was available for this protein.")


    # ----- tab: evidence -----
    with tab_ev:
        st.json(ev)

    # ----- right: summary and explanation (slowest, so it goes last) -----
    with right_slot.container():
        st.subheader(f"{v.gene} {v.ref}{v.pos}{v.alt}")
        # step 2 will put the source cards here
        try:
            with st.spinner("Writing the explanation..."):
                st.markdown(explain({k: val for k, val in ev.items() if k != "scan"}))
        except ExplanationError as e:
            st.warning(str(e))











    # if "scan" in ev:
    #     aas = sorted(ev["scan"])
    #     scores = [ev["scan"][a] for a in aas]
    #     fig = go.Figure(go.Bar(
    #         x=[f"{a}<br>{AA[a][0]}" for a in aas],      # "H" over "His"
    #         y=scores,
    #         customdata=[AA[a][1] for a in aas],          # full name for the tooltip
    #         hovertemplate="%{customdata}: %{y:.3f}<extra></extra>",
    #         marker=dict(color=scores, colorscale="RdBu_r", cmin=0, cmax=1,
    #                     line=dict(width=[3 if a == v.alt else 0 for a in aas], color="black")),
    #     ))
    #     fig.add_hline(y=0.34, line_dash="dot")
    #     fig.add_hline(y=0.564, line_dash="dot")
    #     # zone labels at the right edge, centered in each band
    #     for y, text in [(0.17, "Likely benign"), (0.45, "Ambiguous"), (0.78, "Likely pathogenic")]:
    #         fig.add_annotation(xref="paper", yref="y", x=1.01, y=y, text=text,
    #                            showarrow=False, xanchor="left")
    #     fig.update_layout(title=f"All substitutions at {v.ref}{v.pos} (AlphaMissense)",
    #                       xaxis_title="New amino acid", yaxis_title="Pathogenicity score",
    #                       yaxis_range=[0, 1], height=340,
    #                       margin=dict(t=50, b=40, r=130))
    #     st.plotly_chart(fig, use_container_width=True)
    #     st.caption("Your variant has a black outline. Zone boundaries are approximate cutoffs "
    #                "(about 0.34 and 0.56).")







    # # explanation section from api form the data collected on mutation (comment for now as we run test runs of gene mutation input and dont wanna exhust the api tokens and all)
    # try:
    #     with st.spinner("Writing the explanation..."):
    #         # st.markdown(explain(ev))

    #         # Since the scan is for the chart, not for the explanation, don’t send it to the model. Extra numbers invite the model to comment on them, and every extra sentence is another one to verify.
    #         st.markdown(explain({k: val for k, val in ev.items() if k != "scan"}))

    # except ExplanationError as e:
    #     st.warning(str(e))   # the evidence below is still useful without the text

    # with st.expander("Evidence behind this explanation"):
    #     st.json(ev)
from dotenv import load_dotenv
load_dotenv()

import pandas as pd
import streamlit as st

from core.parse import parse_variant, VariantParseError
from core.evidence import build_evidence, finalize
from core.explain import explain, ExplanationError

# 3d viewer using the py3Dmol
import streamlit.components.v1 as components
from core.viewer import structure_html

# chart plot
import plotly.graph_objects as go
from core.aa import AA

# alphamissense heatmap
from core.heatmap import load_matrix, make_heatmap


st.set_page_config(page_title="VariantLens", layout="wide")


@st.cache_resource
def load_clinvar():
    return pd.read_parquet("data/clinvar_slim.parquet")


# cache for heatmap matrix
@st.cache_data(show_spinner=False)
def get_matrix(acc):
    return load_matrix(acc)


# the leading underscore tells Streamlit not to hash the big dataframe
@st.cache_data(show_spinner=False, ttl=600)
def get_evidence(gene, ref, pos, alt, _df):
    return finalize(build_evidence(gene, ref, pos, alt, _df))


st.title("VariantLens")
st.caption("Research and education tool, not clinical advice.")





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

st.write("Try an example:")
cols = st.columns(len(SAMPLES))
for col, (sample, note) in zip(cols, SAMPLES.items()):
    col.button(f"{sample}  ·  {note}", on_click=pick, args=(sample,))

with st.form("lookup"):
    text = st.text_input("Protein variant", value="TP53 R175H", key="variant_text",
                         help="A gene and a protein change, e.g. TP53 R175H")
    submitted = st.form_submit_button("Explain")

# if submitted or st.session_state.pop("run_now", False):
if submitted or st.session_state.pop("run_now", False):
    # st.write("Selected variant:", text)
    with st.expander("How to read this page"):
        st.markdown("""
- **Explanation:** written by a language model from the evidence below and nothing else. The evidence is at the bottom of the page so you can check it.
- **3D structure:** AlphaFold's *prediction* of the normal protein, not a mutated one. Blue regions are confident and red regions are uncertain. Your residue is magenta.
- **Chart:** AlphaMissense's predicted pathogenicity for every possible swap at this position, from 0 (likely benign) to 1 (likely pathogenic). These are model predictions, not lab results.
- **ClinVar:** classifications submitted by labs and expert panels. "Reviewed by expert panel" is stronger evidence than a single submitter. No entry means no record, not harmless.
- **Not checked:** population frequency (gnomAD) isn't queried yet.
""")









if submitted:
    try:
        v = parse_variant(text)
    except VariantParseError as e:
        st.error(str(e))
        st.stop()

    with st.spinner("Collecting evidence..."):
        ev = get_evidence(v.gene, v.ref, v.pos, v.alt, load_clinvar())

    # problems with the input itself: stop before asking the model anything
    status = ev["sources"].get("uniprot")
    if status == "timeout":
        st.error("UniProt could not be reached. Try again in a moment.")
        st.stop()
    if status == "no_record":
        st.error(f"No reviewed human protein was found for the gene '{v.gene}'.")
        st.stop()
    check = ev.get("protein", {}).get("ref_check", "")
    if check.startswith("mismatch"):
        actual = check.split("actual: ")[1].rstrip(")")
        if actual == "None":
            st.error(f"Position {v.pos} is beyond the end of {v.gene} "
                     f"({ev['protein']['length']} residues).")
        else:
            st.error(f"Position {v.pos} of {v.gene} is {actual}, not {v.ref}. "
                     "Check the residue number.")
        st.stop()

    st.subheader(f"{v.gene} {v.ref}{v.pos}{v.alt}")

    # 3d viewer using py3Dmol
    if ev["sources"].get("alphafold") == "ok":
        pdb_path = f"data/cache/AF-{ev['protein']['uniprot']}.pdb"
        components.html(structure_html(pdb_path, v.pos), height=470)
        st.caption("Colored by AlphaFold confidence (pLDDT): blue = high, red = low. "
                   "The mutated residue is shown in magenta.")
    else:
        st.info("The 3D structure could not be loaded, but the evidence below is still available.")


    if "scan" in ev:
        aas = sorted(ev["scan"])
        scores = [ev["scan"][a] for a in aas]
        fig = go.Figure(go.Bar(
            x=[f"{a}<br>{AA[a][0]}" for a in aas],      # "H" over "His"
            y=scores,
            customdata=[AA[a][1] for a in aas],          # full name for the tooltip
            hovertemplate="%{customdata}: %{y:.3f}<extra></extra>",
            marker=dict(color=scores, colorscale="RdBu_r", cmin=0, cmax=1,
                        line=dict(width=[3 if a == v.alt else 0 for a in aas], color="black")),
        ))
        fig.add_hline(y=0.34, line_dash="dot")
        fig.add_hline(y=0.564, line_dash="dot")
        # zone labels at the right edge, centered in each band
        for y, text in [(0.17, "Likely benign"), (0.45, "Ambiguous"), (0.78, "Likely pathogenic")]:
            fig.add_annotation(xref="paper", yref="y", x=1.01, y=y, text=text,
                               showarrow=False, xanchor="left")
        fig.update_layout(title=f"All substitutions at {v.ref}{v.pos} (AlphaMissense)",
                          xaxis_title="New amino acid", yaxis_title="Pathogenicity score",
                          yaxis_range=[0, 1], height=340,
                          margin=dict(t=50, b=40, r=130))
        st.plotly_chart(fig, use_container_width=True)
        st.caption("Your variant has a black outline. Zone boundaries are approximate cutoffs "
                   "(about 0.34 and 0.56).")


    # alphamissense heatmap
    if ev["sources"].get("alphamissense") == "ok":
        matrix, ref_seq = get_matrix(ev["protein"]["uniprot"])
        st.plotly_chart(make_heatmap(matrix, ref_seq, v.pos, v.alt), use_container_width=True)
        st.caption("Every possible substitution across the protein. Your variant is the cell "
                   "with the thick outline; black cells are the original residue. "
                   "Drag the slider underneath to move along the protein.")


    # # explanation section from api form the data collected on mutation (comment for now as we run test runs of gene mutation input and dont wanna exhust the api tokens and all)
    # try:
    #     with st.spinner("Writing the explanation..."):
    #         # st.markdown(explain(ev))

    #         # Since the scan is for the chart, not for the explanation, don’t send it to the model. Extra numbers invite the model to comment on them, and every extra sentence is another one to verify.
    #         st.markdown(explain({k: val for k, val in ev.items() if k != "scan"}))

    # except ExplanationError as e:
    #     st.warning(str(e))   # the evidence below is still useful without the text

    with st.expander("Evidence behind this explanation"):
        st.json(ev)
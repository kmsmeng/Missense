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


st.set_page_config(page_title="VariantLens", layout="wide")


@st.cache_resource
def load_clinvar():
    return pd.read_parquet("data/clinvar_slim.parquet")



# the leading underscore tells Streamlit not to hash the big dataframe
@st.cache_data(show_spinner=False, ttl=600)
def get_evidence(gene, ref, pos, alt, _df):
    return finalize(build_evidence(gene, ref, pos, alt, _df))


st.title("VariantLens")
st.caption("Research and education tool, not clinical advice.")

with st.form("lookup"):
    text = st.text_input("Protein variant", value="TP53 R175H",
                         help="A gene and a protein change, e.g. TP53 R175H")
    go = st.form_submit_button("Explain")

if go:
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

    try:
        with st.spinner("Writing the explanation..."):
            st.markdown(explain(ev))
    except ExplanationError as e:
        st.warning(str(e))   # the evidence below is still useful without the text

    with st.expander("Evidence behind this explanation"):
        st.json(ev)
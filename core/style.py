import streamlit as st
import html

CSS = """
<style>
.block-container { padding-top: 2rem; max-width: 1400px; }

/* hide the Streamlit footer and toolbar for a cleaner demo */
footer, [data-testid="stToolbar"] { visibility: hidden; }

/* cards */
div[data-testid="stVerticalBlockBorderWrapper"] {
    background: #ffffff;
    border: 1px solid #E3E7EE;
    border-radius: 14px;
    box-shadow: 0 1px 3px rgba(16, 24, 40, 0.06);
}

/* softer controls */
.stButton > button, .stFormSubmitButton > button { border-radius: 10px; }
.stTextInput input { border-radius: 10px; }
.vl-header { display:flex; align-items:center; justify-content:space-between;
             gap:1rem; flex-wrap:wrap; padding:0.2rem 0 1rem 0;
             border-bottom:1px solid #E3E7EE; margin-bottom:1rem; }
.vl-title { font-size:1.7rem; font-weight:700; color:#1F2933; letter-spacing:-0.02em; }
.vl-sub { font-size:0.85rem; color:#6b7280; }
.vl-pills { display:flex; gap:0.5rem; flex-wrap:wrap; }
.vl-pill { background:#ffffff; border:1px solid #E3E7EE; border-radius:999px;
           padding:0.3rem 0.8rem; font-size:0.85rem; color:#1F2933; }
</style>
"""


def inject_css():
    st.markdown(CSS, unsafe_allow_html=True)


def header_html(ev=None, v=None):
    pills = ""
    if ev and v:
        p = ev["protein"]
        gene = f"<b>{html.escape(v.gene)}</b>"
        if p.get("name"):
            gene += f" · {html.escape(p['name'])}"
        items = [gene, html.escape(p["uniprot"]), f"{p['length']} aa"]
        s = ev.get("structure")
        if s:
            items.append(f"{s['mean_plddt']:.1f} mean pLDDT")
        pills = "".join(f'<span class="vl-pill">{i}</span>' for i in items)
    return (
        '<div class="vl-header"><div>'
        '<div class="vl-title">VariantLens</div>'
        '<div class="vl-sub">Explain a protein variant from public evidence · '
        'Research and education tool, not clinical advice</div>'
        f'</div><div class="vl-pills">{pills}</div></div>'
    )
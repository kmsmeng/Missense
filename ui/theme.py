"""Colours and CSS for the triage page, matching the UI_v3 mockup.

One place for every colour, so the page, the 3D viewer and the heatmap stay
in step. Changing a value here changes it everywhere.
"""

import html
import streamlit as st

# --- palette, taken from the UI_v3 mockup ---
INK = "#16211f"          # dark header and viewer background
PAPER = "#f7f6f3"        # page background
CARD = "#ffffff"
LINE = "#e3e0da"         # hairline borders
TEXT = "#1f2933"
MUTED = "#6b7280"

PROTEIN = "#2f8f84"      # teal
DRUG = "#e07a3c"         # orange
MUTATION = "#d4483b"     # red

# label colours: holds up / uncertain / likely weakened
BADGE = {
    "holds_up":   ("#d8ece5", "#1d6b5c"),
    "uncertain":  ("#efe6d2", "#7a6230"),
    "weakened":   ("#f7ddd0", "#9c4a23"),
    "unknown":    ("#ececec", "#5f5f5f"),
}

# heatmap classes, matching the mockup's three-colour legend
CLASS_COLOR = {
    "likely benign":     "#9ed6cb",
    "ambiguous":         "#f2d9a0",
    "likely pathogenic": "#e8927c",
}
CLASS_LABEL = {
    "likely benign":     "Tolerated",
    "ambiguous":         "Uncertain",
    "likely pathogenic": "Damaging",
}

CSS = f"""
<style>
.stApp {{ background: {PAPER}; }}
.block-container {{ padding-top: 1rem; padding-bottom: 2rem; max-width: 1500px; }}
footer, [data-testid="stToolbar"] {{ visibility: hidden; }}

/* dark title bar */
.tr-bar {{
    background: {INK}; color: #ffffff; border-radius: 10px;
    padding: 0.85rem 1.25rem; margin-bottom: 1rem;
    display: flex; align-items: center; justify-content: space-between;
    gap: 1rem; flex-wrap: wrap;
}}
.tr-bar .name {{ font-weight: 700; font-size: 1.05rem; letter-spacing: 0.04em; }}
.tr-bar .note {{ font-size: 0.82rem; opacity: 0.75; }}

/* panels */
div[data-testid="stVerticalBlockBorderWrapper"] {{
    background: {CARD}; border: 1px solid {LINE}; border-radius: 12px;
}}
.tr-step {{
    font-size: 0.72rem; font-weight: 700; letter-spacing: 0.09em;
    text-transform: uppercase; color: {MUTED}; margin-bottom: 0.6rem;
}}

/* ranked drug cards */
.tr-card {{
    border: 1px solid {LINE}; border-radius: 10px; padding: 0.8rem 0.9rem;
    margin-bottom: 0.65rem; background: {CARD};
}}
.tr-card .top {{ display: flex; align-items: center; justify-content: space-between; gap: 0.5rem; }}
.tr-card .title {{ font-weight: 650; font-size: 0.97rem; color: {TEXT}; }}
.tr-card .why {{ font-size: 0.85rem; color: #4b5563; margin-top: 0.4rem; line-height: 1.45; }}
.tr-card .meta {{ font-size: 0.74rem; color: {MUTED}; margin-top: 0.4rem; }}
.tr-badge {{
    border-radius: 999px; padding: 0.16rem 0.6rem;
    font-size: 0.75rem; font-weight: 600; white-space: nowrap;
}}
.tr-foot {{ font-size: 0.78rem; color: {MUTED}; margin-top: 0.3rem; }}

/* controls */
.stButton > button {{ border-radius: 9px; font-weight: 600; }}
.stTextInput input {{ border-radius: 9px; }}
</style>
"""


def inject():
    st.markdown(CSS, unsafe_allow_html=True)


def title_bar(name="RESISTANCE TRIAGE", note="Prioritises drug candidates for lab testing"):
    st.markdown(
        f'<div class="tr-bar"><span class="name">{html.escape(name)}</span>'
        f'<span class="note">{html.escape(note)}</span></div>',
        unsafe_allow_html=True)


def step(number, title):
    st.markdown(f'<div class="tr-step">{number} &middot; {html.escape(title)}</div>',
                unsafe_allow_html=True)


def badge(label_key, text):
    bg, fg = BADGE.get(label_key, BADGE["unknown"])
    return (f'<span class="tr-badge" style="background:{bg};color:{fg}">'
            f'{html.escape(text)}</span>')


def drug_card(entry):
    """One ranked candidate, as the mockup draws it."""
    score = entry.get("score")
    meta = ""
    if score is not None:
        c = entry["contact"]
        where = (f"{c['distance']} A, touching" if c["in_contact"]
                 else f"{c['distance']} A, not touching")
        meta = f"{entry['pdb']} &middot; residue {where}"

    return (
        f'<div class="tr-card"><div class="top">'
        f'<span class="title">{entry["order"]}. {html.escape(entry["drug"].title())}</span>'
        f'{badge(entry["label"], entry["label_text"])}'
        f'</div>'
        f'<div class="why">{html.escape(entry["explanation"])}</div>'
        f'<div class="meta">{meta}</div></div>'
    )

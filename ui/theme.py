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

CSS = f"""
<style>
.stApp {{ background: {PAPER}; }}
[data-testid="stMainBlockContainer"] {{ max-width: 1500px; }}

/* Streamlit's own header, toolbar, menu and footer are not part of the design */
header[data-testid="stHeader"], [data-testid="stToolbar"], #MainMenu, footer {{
    display: none;
}}

/* dark title bar. Fixed height, because the one-screen sizing below
   subtracts it from the viewport. */
.tr-bar {{
    background: {INK}; color: #ffffff; border-radius: 10px;
    height: 3.1rem; padding: 0 1.25rem; box-sizing: border-box;
    display: flex; align-items: center; justify-content: space-between;
    gap: 1rem; overflow: hidden;
}}
.tr-bar .name {{ font-weight: 700; font-size: 1.05rem; letter-spacing: 0.04em; white-space: nowrap; }}
.tr-bar .note {{ font-size: 0.82rem; opacity: 0.75; white-space: nowrap;
                 overflow: hidden; text-overflow: ellipsis; }}

/* panels: a bordered st.container is a stVerticalBlock carrying its key as
   the class st-key-KEY (Streamlit 1.66 has no separate border wrapper).
   Never write an angle bracket anywhere in this CSS, comments included:
   Streamlit's sanitiser then drops the whole style block without a word. */
[data-testid="stVerticalBlock"][class*="st-key-panel-"] {{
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


def inject(one_screen=True):
    """Add the page CSS. one_screen=False lets the page scroll normally.

    st.html with nothing but <style> is sent to Streamlit's event container,
    so it takes no space in the layout (st.markdown would leave a gap)."""
    st.html(CSS + (FIT_CSS if one_screen else ""))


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


# ---------------------------------------------------------------------------
# One-screen layout
# ---------------------------------------------------------------------------
# The page is one viewport tall and each panel scrolls inside its own card,
# as in the UI_v3 mockup:
#
#     +---------------- title bar ----------------+
#     | input |  structure          |  ranked     |   top row: TOP_SHARE
#     |       |---------------------+-------------|
#     |       |  heatmap                          |   bottom row: the rest
#     +-------+-----------------------------------+
#
# Each panel is an st.container(key="panel-...") and Streamlit puts that key on
# the panel itself as the class st-key-panel-..., so the CSS can size the four
# cards directly. No chain of flex wrappers through Streamlit's own nesting,
# which is what the earlier attempt depended on and what breaks on upgrades.
#
# The heights are arithmetic on the viewport: 100dvh minus the page padding,
# the title bar and the gap under it. That is why .tr-bar has a fixed height.
# Below MIN_AVAIL (a very short window) the cards stop shrinking and the page
# scrolls instead, so nothing gets crushed. On narrow screens Streamlit stacks
# the columns, so the sizing is switched off there and the page scrolls.

SCROLL_THUMB = "#cfcac2"   # a slightly darker LINE, so the bar is visible but quiet
TOP_SHARE = 0.58           # share of the right-hand height for structure + ranked
MIN_AVAIL = "560px"

FIT_CSS = """
<style>
:root {
    --tr-pad-y: 0.75rem;   /* page padding above the bar and below the cards */
    --tr-bar: 3.1rem;      /* must match .tr-bar height */
    --tr-gap: 1rem;        /* Streamlit's default gap between stacked elements */
    --tr-avail: max(MIN_AVAIL,
                    calc(100dvh - 2 * var(--tr-pad-y) - var(--tr-bar) - var(--tr-gap)));
    --tr-top: calc((var(--tr-avail) - var(--tr-gap)) * TOP_SHARE);
    --tr-bottom: calc(var(--tr-avail) - var(--tr-gap) - var(--tr-top));
}

[data-testid="stMainBlockContainer"] {
    padding-top: var(--tr-pad-y); padding-bottom: var(--tr-pad-y);
}
[data-testid="stMainBlockContainer"] > [data-testid="stVerticalBlock"] { gap: var(--tr-gap); }
/* Streamlit gives markdown a negative bottom margin, which swallows the gap
   under the bar; this puts it back so the arithmetic above holds */
.tr-bar { margin-bottom: var(--tr-gap); }

@media (min-width: 900px) {
    /* every card: a fixed height, and its own scrollbar when content is taller */
    .st-key-panel-input     { height: var(--tr-avail); }
    .st-key-panel-structure,
    .st-key-panel-ranked    { height: var(--tr-top); }
    .st-key-panel-heatmap   { height: var(--tr-bottom); }
    [class*="st-key-panel-"] {
        flex: none; min-height: 0;
        overflow-y: auto; overflow-x: hidden;
        flex-wrap: nowrap;
    }

    /* the 3D viewer grows to fill its card instead of a fixed pixel height */
    .st-key-panel-structure > [data-testid="stElementContainer"]:has(iframe) {
        flex: 1 1 0; min-height: 120px;
    }
    /* the viewer soaks up the spare height, so this card never needs to
       scroll; without this, sub-pixel rounding shows a 1px scrollbar */
    .st-key-panel-structure { overflow-y: hidden; }
    /* block, not the default inline: an inline iframe sits on a text line
       and adds a few pixels under itself, enough to force a scrollbar */
    .st-key-panel-structure iframe { height: 100% !important; display: block; }
}

/* quiet scrollbars, so an inner one does not look like a mistake */
[class*="st-key-panel-"] { scrollbar-width: thin; scrollbar-color: SCROLL_THUMB transparent; }
[class*="st-key-panel-"]::-webkit-scrollbar { width: 7px; }
[class*="st-key-panel-"]::-webkit-scrollbar-track { background: transparent; }
[class*="st-key-panel-"]::-webkit-scrollbar-thumb { background: SCROLL_THUMB; border-radius: 4px; }
</style>
""".replace("SCROLL_THUMB", SCROLL_THUMB).replace("TOP_SHARE", str(TOP_SHARE))    .replace("MIN_AVAIL", MIN_AVAIL)


"""Colours and CSS for the triage page, matching the Updated_UI mockup.

One place for every colour, so the page, the 3D viewer, the matrix and the
charts stay in step. Changing a value here changes it everywhere.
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

# On the dark bar the page colours are too dark to read, so the bar has its
# own set. Contrast against INK: label 7.7:1, danger 6.8:1, alert text 9.4:1
# on its own chip. MUTATION itself manages only 3.8:1 here, which is why the
# flagged number uses the lighter BAR_DANGER instead.
BAR_LABEL = "#a8b3b0"
BAR_DANGER = "#f08a76"
ALERT_BG = "#42221c"
ALERT_LINE = "#7a3b2c"   # the chip barely separates from INK, so it needs an edge
ALERT_FG = "#ffc4b5"

# --- verdict colours ---
# Status colours, so they are reserved and never reused as a series colour.
# Each ships with a glyph (see CELL_KEY), because a cell must never depend on
# colour alone. Text contrast checked against each background.
CELL_COLOR = {
    "broken":   ("#c43d2a", "#ffffff"),   # 5.7:1 white on red
    "weakened": ("#f6d9c8", "#8a3c18"),   # 6.3:1
    "holds":    ("#f2f0ec", "#9a978f"),
    "unknown":  ("#e8e8e8", "#777777"),
}
CELL_TEXT = {"broken": "binding broken", "weakened": "weakened",
             "holds": "holds", "unknown": "not scored"}
CELL_KEY = [{"glyph": "✕", "text": "binding broken"},
            {"glyph": "∼", "text": "weakened"},
            {"glyph": "·", "text": "holds"}]

# Reachability chip: single-base changes are the ones that actually happen,
# so they are warm; anything needing more recedes to neutral.
REACH_COLOR = {1: ("#fbe4dc", "#a3402a"), 2: ("#eeece7", "#6b7280")}

CSS = f"""
<style>
.stApp {{ background: {PAPER}; }}
[data-testid="stMainBlockContainer"] {{ max-width: 1500px; }}

/* Streamlit's own header, toolbar, menu and footer are not part of the design */
header[data-testid="stHeader"], [data-testid="stToolbar"], #MainMenu, footer {{
    display: none;
}}

/* The dark bar: name, context, the funnel arithmetic and the programme-risk
   alert, all on one line. Fixed height, because the one-screen sizing below
   subtracts it from the viewport.

   It carries the funnel because two stacked full-width bars wasted a whole
   row of a single-screen layout, and the three numbers ARE the headline. */
.tr-bar {{
    background: {INK}; color: #ffffff; border-radius: 10px;
    height: 3.4rem; padding: 0 1.1rem; box-sizing: border-box;
    display: flex; align-items: center; gap: 1.15rem;
    flex-wrap: nowrap; overflow: hidden;
}}
.tr-bar .name {{
    font-weight: 700; font-size: 1.15rem; letter-spacing: 0.1em;
    white-space: nowrap; flex: 0 0 auto;
}}
.tr-bar .ctx {{
    font-size: 0.8rem; color: {BAR_LABEL}; white-space: nowrap;
    overflow: hidden; text-overflow: ellipsis; min-width: 0;
    padding-left: 0.9rem; border-left: 1px solid #2f3a38;
}}
.tr-bar .note {{ font-size: 0.82rem; color: {BAR_LABEL}; white-space: nowrap;
                 overflow: hidden; text-overflow: ellipsis; min-width: 0; }}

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

/* The scope statement under the ranked list. Given a left rule and a small
   label rather than set as one more grey footnote: it is the sentence that
   tells a reader how to read an ABSENT row, and a footnote is exactly what
   gets skipped. Not red, because it is not an error - it is the boundary of
   what the method can see. */
.tr-scope {{
    font-size: 0.72rem; line-height: 1.45; color: #44403c;
    border-left: 2px solid #b8b2a7; padding: 0.3rem 0 0.3rem 0.55rem;
    margin: 0.45rem 0 0.2rem;
}}
.tr-scope-h {{
    display: block; font-weight: 600; letter-spacing: 0.04em;
    text-transform: uppercase; font-size: 0.62rem; color: {MUTED};
    margin-bottom: 0.1rem;
}}
.tr-lim {{ margin-top: 0.25rem; }}

/* the same mutation under the field's own numbering, beside ours */
.rk-alt {{
    font-size: 0.72rem; color: {MUTED}; font-weight: 500;
    border: 1px solid {LINE}; border-radius: 4px; padding: 0.02rem 0.3rem;
    margin-left: -0.15rem; white-space: nowrap;
}}

/* --- the funnel, inside the dark bar --- */
.fn {{
    display: flex; align-items: center; gap: 0.75rem;
    flex-wrap: nowrap; min-width: 0;
}}
.fn-step {{ display: inline-flex; align-items: baseline; gap: 0.3rem; white-space: nowrap; }}
.fn-n {{ font-size: 1.1rem; font-weight: 700; color: #ffffff; letter-spacing: -0.01em; }}
.fn-n.danger {{ color: {BAR_DANGER}; }}
.fn-l {{ font-size: 0.75rem; color: {BAR_LABEL}; }}
.fn-arrow {{ color: #5d6a67; }}
.fn-alert {{
    margin-left: auto; display: inline-flex; align-items: center; gap: 0.45rem;
    border: 1px solid {ALERT_LINE}; background: {ALERT_BG}; color: {ALERT_FG};
    border-radius: 8px; padding: 0.26rem 0.6rem; font-size: 0.76rem;
    white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
    min-width: 0; flex: 0 1 auto;
}}
.fn-alert.ok {{ border-color: #2f3a38; background: #1d2a27; color: {BAR_LABEL}; }}
.fn-alert .tag {{ font-weight: 700; font-size: 0.66rem; letter-spacing: 0.07em; }}

/* the bar is one line, so the least important parts go first when it is
   narrow: the context, then the funnel's word labels */
@media (max-width: 1340px) {{ .tr-bar .ctx {{ display: none; }} }}
@media (max-width: 1150px) {{ .fn-l {{ display: none; }} }}

/* --- the ranked mutation list ---
   A scrolling body with a pinned footer. The .mx- names are about that shape,
   not about the matrix this panel used to hold. */
.mx {{ display: flex; flex-direction: column; height: 100%; min-height: 0; }}
.mx-scroll {{ flex: 1 1 auto; min-height: 0; overflow-y: auto; overflow-x: hidden; }}
.mx-more {{ font-size: 0.72rem; color: {MUTED}; padding: 0.4rem 0 0.1rem; }}
.mx-foot {{ flex: 0 0 auto; border-top: 1px solid {LINE}; margin-top: 0.4rem; padding-top: 0.45rem; }}
.mx-key {{ font-size: 0.68rem; color: {MUTED};
           display: flex; gap: 0.7rem; flex-wrap: wrap; }}
.mx-key .g {{ font-weight: 700; margin-right: 0.2rem; color: {TEXT}; }}

/* one ranked substitution: verdict line, then the measured reason */
.rk-row {{ padding: 0.4rem 0 0.42rem; border-bottom: 1px solid {LINE}; }}
.rk-row:last-of-type {{ border-bottom: none; }}
.rk-top {{ display: flex; align-items: center; gap: 0.42rem; }}
.rk-n {{
    font-size: 0.68rem; color: {MUTED}; font-variant-numeric: tabular-nums;
    min-width: 1.3rem; text-align: right; flex: 0 0 auto;
}}
.rk-m {{
    font-weight: 650; font-size: 0.88rem; color: {TEXT};
    white-space: nowrap; flex: 0 0 auto;
}}
.rk-v {{
    margin-left: auto; border-radius: 5px; padding: 0.1rem 0.42rem;
    font-size: 0.68rem; font-weight: 600; white-space: nowrap; flex: 0 0 auto;
}}
.rk-v .g {{ font-weight: 700; margin-right: 0.26rem; }}
.rk-why {{
    font-size: 0.74rem; color: #5b6570; line-height: 1.4;
    padding-left: 1.72rem; margin-top: 0.12rem;
}}
.rk-empty {{ font-size: 0.82rem; color: {MUTED}; padding: 0.6rem 0; }}
.chip {{
    border-radius: 999px; padding: 0.08rem 0.4rem;
    font-size: 0.66rem; font-weight: 600; white-space: nowrap; flex: 0 0 auto;
}}

/* AlphaMissense context: shown beside the selected residue, never scored */
.am {{ display: flex; flex-direction: column; gap: 0.1rem; margin-top: 0.3rem; }}
.am-h {{
    font-size: 0.64rem; font-weight: 700; letter-spacing: 0.07em;
    text-transform: uppercase; color: {MUTED};
}}
.am-v {{ font-size: 0.82rem; font-weight: 650; color: {TEXT}; }}
.am-x {{ font-size: 0.72rem; color: {MUTED}; line-height: 1.35; }}
.am-c {{ font-style: italic; opacity: 0.85; }}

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


NAME = "APOLLO"
TAGLINE = "Finds the mutation that breaks your drug, before the lab does"


def step(number, title):
    st.markdown(f'<div class="tr-step">{number} &middot; {html.escape(title)}</div>',
                unsafe_allow_html=True)


# ---------------------------------------------------------------------------
# One-screen layout
# ---------------------------------------------------------------------------
# The page is one viewport tall and each panel scrolls inside its own card,
# as in the Updated_UI mockup:
#
#     +--- bar: name, funnel numbers, risk alert -------+
#     | setup   |                     |                 |
#     |---------|      structure      |  ranked list    |   main row
#     | scatter |       (hero)        |  for one drug   |
#     +---------+---------------------+-----------------+
#     |              pocket-wide risk heatmap           |   bottom strip
#     +-------------------------------------------------+
#
# Each panel is an st.container(key="panel-...") and Streamlit puts that key on
# the panel itself as the class st-key-panel-..., so the CSS sizes the cards
# directly. No chain of flex wrappers through Streamlit's own nesting, which
# is what an earlier attempt depended on and what breaks on upgrades.
#
# The heights are arithmetic on the viewport: 100dvh minus the page padding,
# the bar, and the gaps between the three rows. That is why .tr-bar has a
# fixed height.
#
# Below MIN_AVAIL (a very short window) the cards stop shrinking and the page
# scrolls instead, so nothing gets crushed. On narrow screens Streamlit stacks
# the columns, so the sizing is switched off there and the page scrolls.
#
# Never write an angle bracket anywhere in this CSS, comments included:
# Streamlit's sanitiser then drops the whole style block without a word.

SCROLL_THUMB = "#cfcac2"   # a slightly darker LINE, so the bar is visible but quiet
MAIN_SHARE = 0.68          # share of the height for the main row vs the heatmap
SETUP_SHARE = 0.56         # within the left column: setup vs the scatter
MIN_AVAIL = "600px"

FIT_CSS = """
<style>
:root {
    --tr-pad-y: 0.7rem;    /* page padding above the bar and below the cards */
    --tr-bar: 3.4rem;      /* must match .tr-bar height */
    --tr-gap: 0.7rem;      /* gap between stacked rows */
    /* three rows (bar, main, strip) means two gaps between them */
    --tr-avail: max(MIN_AVAIL,
                    calc(100dvh - 2 * var(--tr-pad-y) - var(--tr-bar)
                         - 2 * var(--tr-gap)));
    --tr-main: calc(var(--tr-avail) * MAIN_SHARE);
    --tr-strip: calc(var(--tr-avail) - var(--tr-main));
    --tr-setup: calc((var(--tr-main) - var(--tr-gap)) * SETUP_SHARE);
    --tr-scatter: calc(var(--tr-main) - var(--tr-gap) - var(--tr-setup));
}

[data-testid="stMainBlockContainer"] {
    padding-top: var(--tr-pad-y); padding-bottom: var(--tr-pad-y);
}
[data-testid="stMainBlockContainer"] > [data-testid="stVerticalBlock"] { gap: var(--tr-gap); }
/* Streamlit gives markdown a negative bottom margin, which swallows the gap
   under the bar; this puts it back so the arithmetic above holds */
.tr-bar { margin-bottom: var(--tr-gap); }

@media (min-width: 1000px) {
    /* every card: a fixed height, and its own scrollbar when content is taller */
    .st-key-panel-setup     { height: var(--tr-setup); }
    .st-key-panel-scatter   { height: var(--tr-scatter); }
    .st-key-panel-structure,
    .st-key-panel-ranking    { height: var(--tr-main); }
    .st-key-panel-strip     { height: var(--tr-strip); }

    [class*="st-key-panel-"] {
        flex: none; min-height: 0;
        overflow-y: auto; overflow-x: hidden;
        flex-wrap: nowrap;
    }
    /* the left column holds two stacked cards: it must not add its own gap
       on top of the arithmetic above */
    .st-key-col-left { gap: var(--tr-gap); }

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

    /* The ranked list lays out its own scrolling body and pinned footer,
       so the card gives it the full height and gets out of the way.
       Every link from the card down to .mx has to be a flex item allowed to
       shrink (min-height: 0), or the table grows to its natural height and
       the card clips it instead of scrolling it.

       Streamlit nests markdown four wrappers deep and one of them is an
       unnamed emotion class, so rather than listing them (and breaking on
       the next upgrade) this matches every div in the card that contains
       the list. */
    .st-key-panel-ranking { overflow-y: hidden; }
    .st-key-panel-ranking div:has(.mx), .st-key-panel-ranking .mx {
        flex: 1 1 auto; min-height: 0; display: flex; flex-direction: column;
    }
}

/* quiet scrollbars, so an inner one does not look like a mistake */
[class*="st-key-panel-"], .mx-scroll {
    scrollbar-width: thin; scrollbar-color: SCROLL_THUMB transparent;
}
[class*="st-key-panel-"]::-webkit-scrollbar, .mx-scroll::-webkit-scrollbar { width: 7px; }
[class*="st-key-panel-"]::-webkit-scrollbar-track,
.mx-scroll::-webkit-scrollbar-track { background: transparent; }
[class*="st-key-panel-"]::-webkit-scrollbar-thumb,
.mx-scroll::-webkit-scrollbar-thumb { background: SCROLL_THUMB; border-radius: 4px; }
</style>
""".replace("SCROLL_THUMB", SCROLL_THUMB).replace("MAIN_SHARE", str(MAIN_SHARE))    .replace("SETUP_SHARE", str(SETUP_SHARE)).replace("MIN_AVAIL", MIN_AVAIL)

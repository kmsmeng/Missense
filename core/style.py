import streamlit as st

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
</style>
"""


def inject_css():
    st.markdown(CSS, unsafe_allow_html=True)
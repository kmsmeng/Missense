import os
import json
from google import genai
from google.genai import types

from dotenv import load_dotenv

load_dotenv()


SYSTEM = """You explain genetic variants to a student audience.
- Use ONLY facts present in the evidence JSON. Never add outside facts.
- State what each source says separately, then say whether they agree.
- If a source is listed as missing or not_queried, say it was
  not available or not checked. Do not guess.
- Mention structure confidence (pLDDT) as a reliability note,
  and say so when it is low.
- Mention UniProt only as the source of the protein ID and length. Never describe a source's status as "ok".
- Never give a diagnosis, risk estimate, or medical advice.
- Write 150 to 250 words in plain language. Define jargon once.
- End with one line: this is a research and education tool,
  not clinical advice."""

SYSTEM += """
- For structure, report the plddt_band and burial labels in words. Do not print raw field names like rel_sasa.
- Do not explain what burial or confidence implies biologically unless the JSON says so."""

SYSTEM += """
- not_queried means we did not check that source. Never say it was 'not available'."""


class ExplanationError(Exception):
    """The message is safe to show directly to the user."""


_client = None

def _get_client():
    """Create the Gemini client the first time it is needed, not at import."""
    global _client
    if _client is None:
        if not (os.getenv("GEMINI_API_KEY") or os.getenv("GOOGLE_API_KEY")):
            raise ExplanationError(
                "No Gemini API key is set, so the explanation is unavailable.")
        _client = genai.Client()   # reads the key from the environment itself
    return _client


def explain(ev):
    client = _get_client()
    try:
        resp = client.models.generate_content(
            model="gemini-3.8-flash",
            contents=json.dumps(ev),
            config=types.GenerateContentConfig(
                system_instruction=SYSTEM,
                temperature=0.2,
                max_output_tokens=10000,
                thinking_config=types.ThinkingConfig(thinking_level="low"),
            ),
        )
    except Exception:
        raise ExplanationError("The explanation service could not be reached. Please try again.")

    if not resp.candidates or resp.candidates[0].finish_reason.name != "STOP":
        raise ExplanationError("The explanation was cut off. Please try again.")
    return resp.text
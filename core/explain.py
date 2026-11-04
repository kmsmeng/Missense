import os
import json
import hashlib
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
- not_queried means we did not check that source. Never say it was 'not available'.
- timeout or error means the source could not be reached or read this time. Say it was unavailable, never that it has no record."""

MODEL = "gemini-3.8-flash"
CACHE_PATH = "data/cache/explanations.json"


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


def _cache_key(ev):
    # same evidence + same instructions + same model -> same explanation
    blob = json.dumps({"ev": ev, "system": SYSTEM, "model": MODEL}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()


def _read_cache():
    try:
        with open(CACHE_PATH, encoding="utf-8") as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def _write_cache(key, text):
    cache = _read_cache()
    cache[key] = text
    os.makedirs(os.path.dirname(CACHE_PATH), exist_ok=True)
    tmp = CACHE_PATH + ".part"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(cache, f, indent=1)
    os.replace(tmp, CACHE_PATH)


def explain(ev):
    """Explanation for an evidence object. Cached on disk, so the same
    evidence never costs a second API call and reads the same every time."""
    key = _cache_key(ev)
    cached = _read_cache().get(key)
    if cached:
        return cached
    text = _generate(ev)
    try:
        _write_cache(key, text)
    except OSError:
        pass   # a failed cache write shouldn't hide a good explanation
    return text


def _generate(ev):
    client = _get_client()
    try:
        resp = client.models.generate_content(
            model=MODEL,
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
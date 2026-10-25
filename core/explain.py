import copy
import os
import json
from google import genai
from google.genai import types

# 1. Set your Gemini API key
# Replace the placeholder with your actual key.
os.environ["GEMINI_API_KEY"] = os.getenv("GEMINI_API_KEY")

client = genai.Client(api_key=os.environ["GEMINI_API_KEY"])

# 3. Instructions for explaining the evidence
SYSTEM = """You explain genetic variants to a student audience.
- Use ONLY facts present in the evidence JSON. Never add outside facts.
- State what each source says separately, then say whether they agree.
- If a source is listed as missing or not_queried, say it was
  not available or not checked. Do not guess.
- Mention structure confidence (pLDDT) as a reliability note,
  and say so when it is low.
- Never give a diagnosis, risk estimate, or medical advice.
- Write 150 to 250 words in plain language. Define jargon once.
- End with one line: this is a research and education tool,
  not clinical advice."""

SYSTEM += """
- For structure, report the plddt_band and burial labels in words. Do not print raw field names like rel_sasa.
- Do not explain what burial or confidence implies biologically unless the JSON says so."""

SYSTEM += """
- not_queried means we did not check that source. Never say it was 'not available'."""




def explain(ev):
    resp = client.models.generate_content(
        model="gemini-3.8-flash",
        contents=json.dumps(ev),
        config=types.GenerateContentConfig(
            system_instruction=SYSTEM,
            temperature=0.2,
            max_output_tokens=10000,
            # keep whichever thinking setting worked for you
            thinking_config=types.ThinkingConfig(thinking_level="low"),
        ),
    )
    assert resp.candidates[0].finish_reason.name == "STOP", "truncated"
    return resp.text

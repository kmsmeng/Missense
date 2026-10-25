import copy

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

test = copy.deepcopy(evidence)
del test["clinvar"]                    # simulate ClinVar failing
test["sources"]["clinvar"] = "timeout"
test["missing"] = ["clinvar", "gnomad"]

print(explain(test))










def add_labels(ev):
    p = ev["structure"]["plddt"]
    ev["structure"]["plddt_band"] = (
        "very high" if p > 90 else "confident" if p > 70
        else "low" if p > 50 else "very low")
    s = ev["structure"]["rel_sasa"]
    ev["structure"]["burial"] = (
        "buried" if s < 0.2 else "partly exposed" if s < 0.5 else "exposed")
    return ev

evidence = add_labels(evidence)

SYSTEM += """
- For structure, report the plddt_band and burial labels in words. Do not print raw field names like rel_sasa.
- Do not explain what burial or confidence implies biologically unless the JSON says so."""

print(explain(evidence))
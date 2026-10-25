from Bio.SeqUtils import seq3

# theoretical max accessible area per residue type (square angstroms), quoted
# from memory from Tien et al. 2013: verify before relying on it
MAX_ASA = dict(A=129, R=274, N=195, D=193, C=167, E=223, Q=225, G=104, H=224, I=197,
               L=201, K=236, M=224, F=240, P=159, S=155, T=172, W=285, Y=263, V=174)

def clean_conditions(conds):
    bad = lambda c: c.lower() == "not provided" or re.fullmatch(r"\d+ conditions", c)
    return [c for c in conds if not bad(c)]

def build_evidence(gene, ref, pos, alt, clinvar_df):
    ev = {"input": dict(gene=gene, ref=ref, pos=pos, alt=alt), "sources": {}, "missing": []}
    def mark(name, status):
        ev["sources"][name] = status
        if status != "ok":
            ev["missing"].append(name)

    # 1. UniProt: if this fails there is nothing to build on
    try:
        r = requests.get("https://rest.uniprot.org/uniprotkb/search", timeout=10, params={
            "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
            "format": "json", "size": 1})
        r.raise_for_status()
        results = r.json()["results"]
    except Exception:
        mark("uniprot", "timeout"); return ev
    if not results:
        mark("uniprot", "no_record"); return ev
    acc, seq = results[0]["primaryAccession"], results[0]["sequence"]["value"]
    if pos > len(seq) or seq[pos - 1] != ref:
        actual = seq[pos - 1] if pos <= len(seq) else None
        ev["protein"] = {"uniprot": acc, "length": len(seq), "ref_check": f"mismatch (actual: {actual})"}
        mark("uniprot", "ok"); return ev
    mark("uniprot", "ok")
    ev["protein"] = {"uniprot": acc, "length": len(seq), "ref_check": "ok"}

    # 2. AlphaFold structure + AlphaMissense (same API response)
    try:
        pred = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=15).json()[0]
        pdb = requests.get(pred["pdbUrl"], timeout=60).text
        with open(f"AF-{acc}.pdb", "w") as f: f.write(pdb)
        model = PDBParser(QUIET=True).get_structure("af", f"AF-{acc}.pdb")[0]
        ShrakeRupley().compute(model, level="R")
        res = model["A"][pos]
        ev["structure"] = {"plddt": round(res["CA"].get_bfactor(), 1),
                           "mean_plddt": pred["globalMetricValue"],
                           "rel_sasa": round(res.sasa / MAX_ASA[ref], 2)}
        mark("alphafold", "ok")
    except Exception:
        mark("alphafold", "timeout"); pred = None

    # 3. AlphaMissense
    try:
        am = pd.read_csv(io.StringIO(requests.get(pred["amAnnotationsUrl"], timeout=30).text))
        row = am[am["protein_variant"] == f"{ref}{pos}{alt}"]
        if row.empty:
            mark("alphamissense", "no_record")
        else:
            LABEL = {"LPath": "likely pathogenic", "Amb": "ambiguous", "LBen": "likely benign"}
            ev["alphamissense"] = {"score": float(row.iloc[0]["am_pathogenicity"]),
                                   "class": LABEL[row.iloc[0]["am_class"]]}
            mark("alphamissense", "ok")
    except Exception:
        mark("alphamissense", "timeout")

    # 4. ClinVar (local file, so only "ok" or "no_record")
    key = f"(p.{seq3(ref)}{pos}{seq3(alt)})"
    hit = clinvar_df[(clinvar_df["GeneSymbol"] == gene)
                     & clinvar_df["Name"].str.contains(key, regex=False)]
    if hit.empty:
        mark("clinvar", "no_record")
    else:
        cv = hit.iloc[0]
        ev["clinvar"] = {"classification": cv["ClinicalSignificance"],
                         "review_status": cv["ReviewStatus"],
                         "conditions": clean_conditions(cv["PhenotypeList"].split("|")),
                         "somatic_clinical_impact": cv["SomaticClinicalImpact"],
                         "oncogenicity": cv["Oncogenicity"]}
        mark("clinvar", "ok")

    ev["sources"]["gnomad"] = "not_queried"; ev["missing"].append("gnomad")
    return add_labels(ev) if "structure" in ev else ev





def finalize(ev):
    cv = ev.get("clinvar")
    if cv and not cv["classification"].lower().startswith(("pathogenic", "likely pathogenic")):
        cv.pop("conditions", None)          # evaluated-for, not caused-by
    st = ev.get("structure")
    if st and st["plddt_band"] in ("low", "very low"):
        st["burial"] = "not reliable (low structure confidence at this residue)"
    if "protein" in ev:
        ev["protein"].pop("ref_check", None)   # app handles mismatches before this point
    return ev

SYSTEM += """
- not_queried means we did not check that source. Never say it was 'not available'."""

for args in [("TP53","P",72,"R"), ("TP53","R",175,"H")]:
    ev = finalize(build_evidence(*args, clinvar_df))
    print(args, "\n", explain(ev), "\n" + "-"*60)
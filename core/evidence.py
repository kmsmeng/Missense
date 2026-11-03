from Bio.SeqUtils import seq3
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import requests
import re # python built in regular expression (regex) library
import pandas as pd
import io
import os



def add_labels(ev):
    p = ev["structure"]["plddt"]
    ev["structure"]["plddt_band"] = (
        "very high" if p > 90 else "confident" if p > 70
        else "low" if p > 50 else "very low")
    s = ev["structure"]["rel_sasa"]
    ev["structure"]["burial"] = (
        "buried" if s < 0.2 else "partly exposed" if s < 0.5 else "exposed")
    return ev




# theoretical max accessible area per residue type (square angstroms), quoted
# from memory from Tien et al. 2013: verify before relying on it

# MAX_ASA contains the maximum solvent-accessible surface area (ASA) for each amino acid in a protein, typically measured in square ångströms (A˚^2).

# It is commonly used in protein structure analysis to calculate the relative solvent accessibility (RSA) of amino acids.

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
    
    # searches for the gene in uniprot database and selects the primary accession gene based on query parameters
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


    # Checks if the seq length at mutation/change is longer then the actual sequence or if the given reference/initial AA at the given length matches the actual AA at that position
    if pos > len(seq) or seq[pos - 1] != ref:
        actual = seq[pos - 1] if pos <= len(seq) else None
        ev["protein"] = {"uniprot": acc, "length": len(seq), "ref_check": f"mismatch (actual: {actual})"}
        mark("uniprot", "ok"); return ev
    
    mark("uniprot", "ok")
    # ev["protein"] = {"uniprot": acc, "length": len(seq), "ref_check": "ok"}


    # I believe the name sits at proteinDescription -> recommendedName -> fullName -> value;
    # .get() with defaults means a different shape gives None and doesn't crash
    name = (results[0].get("proteinDescription", {})
                      .get("recommendedName", {})
                      .get("fullName", {})
                      .get("value"))
    ev["protein"] = {"uniprot": acc, "length": len(seq), "name": name, "ref_check": "ok"}



    # 2. AlphaFold structure + AlphaMissense (same API response)
    try:
        
        pred = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=15).json()[0]

        os.makedirs("data/cache", exist_ok=True)
        pdb_path = f"data/cache/AF-{acc}.pdb"
        if not os.path.exists(pdb_path):
            with open(pdb_path, "w") as f:
                f.write(requests.get(pred["pdbUrl"], timeout=60).text)
        model = PDBParser(QUIET=True).get_structure("af", pdb_path)[0]


        # SASA = Solvent Accessible Surface Area. In protein biology, SASA measures how much of a protein's surface is accessible to the surrounding solvent, usually water.
        # Shrake–Rupley is a numerical algorithm for estimating SASA.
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
        # calls for alpha-missense annotations of the given pred protein structure
        # am = pd.read_csv(io.StringIO(requests.get(pred["amAnnotationsUrl"], timeout=30).text))
        am_path = f"data/cache/AM-{acc}.csv"
        if not os.path.exists(am_path):
            r = requests.get(pred["amAnnotationsUrl"], timeout=30)
            r.raise_for_status()
            with open(am_path, "w") as f:
                f.write(r.text)
        am = pd.read_csv(am_path)



        row = am[am["protein_variant"] == f"{ref}{pos}{alt}"]

        # also get the alpha-missense annotatios for all the possible amino-acid and their missense mutation (for the extended detailed bashboard, if you plan to have that)
        # reports the alphamissense mutation score annotation of every possible aa at specfied aa position / residue position 
        """
        # code here for that implementation
        """
        scan = am[am["protein_variant"].str.match(rf"^{ref}{pos}[A-Z]$")]
        ev["scan"] = {v[-1]: float(s) for v, s in zip(scan["protein_variant"], scan["am_pathogenicity"])}

        ## NOTE: do you also want to have the protein variant info or no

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
    if "protein" in ev and ev["protein"].get("ref_check") == "ok":
        ev["protein"].pop("ref_check")
    return ev




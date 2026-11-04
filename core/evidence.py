from Bio.SeqUtils import seq3
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import requests
import re # python built in regular expression (regex) library
import pandas as pd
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
    bad = lambda c: (c.lower() in ("not provided", "not specified", "-")
                     or re.fullmatch(r"\d+ conditions", c))
    return [c for c in conds if not bad(c)]


class _SourceFailed(Exception):
    """Carries the exact status a source should get (no_record, timeout, ...)."""
    def __init__(self, status):
        super().__init__(status)
        self.status = status


def _download(url, path, must_contain):
    """Download to a temp file, check it, then move it into place, so an error
    page or a half-finished download is never cached as real data."""
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    if must_contain not in r.text:
        raise ValueError(f"unexpected content from {url}")
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(r.text)
    os.replace(tmp, path)


# ClinVar uses these strings for "nothing here"
_CV_EMPTY = {"-", "", "not provided", "no classification provided",
             "no classification for the single variant",
             "no classifications from unflagged records"}

# stronger review status first (ClinVar's star levels)
_CV_REVIEW_RANK = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, single submitter": 1,
}


def _cv_value(x):
    if not isinstance(x, str) or x.strip().lower() in _CV_EMPTY:
        return None
    return x.strip()


def clinvar_lookup(df, gene, ref, pos, alt):
    """Best ClinVar record for a protein change, or None.

    Several DNA changes can give the same protein change, so there may be more
    than one record. We keep the one with the strongest review status and say
    how many there were and whether their classifications differ."""
    key = f"(p.{seq3(ref)}{pos}{seq3(alt)})"
    # GeneSymbol can list several genes, e.g. "TP53;WRAP53"
    gene_re = rf"(?:^|;){re.escape(gene)}(?:;|$)"
    hit = df[df["Name"].str.contains(key, regex=False, na=False)
             & df["GeneSymbol"].str.contains(gene_re, regex=True, na=False)]
    if hit.empty:
        return None

    rank = hit["ReviewStatus"].str.lower().map(_CV_REVIEW_RANK).fillna(0)
    cv = hit.loc[rank.sort_values(ascending=False, kind="stable").index[0]]

    out = {"classification": _cv_value(cv["ClinicalSignificance"]),
           "review_status": _cv_value(cv["ReviewStatus"]),
           "conditions": clean_conditions(str(cv["PhenotypeList"]).split("|")),
           "somatic_clinical_impact": _cv_value(cv["SomaticClinicalImpact"]),
           "oncogenicity": _cv_value(cv["Oncogenicity"])}
    if len(hit) > 1:
        out["matching_records"] = len(hit)
        classes = sorted({c for c in map(_cv_value, hit["ClinicalSignificance"]) if c})
        if len(classes) > 1:
            out["classifications_across_records"] = classes
    # drop empty fields so the model never sees "-" or null as a finding
    return {k: v for k, v in out.items() if v not in (None, [])}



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


    # 2. AlphaFold DB prediction record. It links to both the structure and the
    # AlphaMissense file, but those two are fetched and judged separately below.
    os.makedirs("data/cache", exist_ok=True)
    pdb_path = f"data/cache/AF-{acc}.pdb"
    am_path = f"data/cache/AM-{acc}.csv"
    pred, pred_status = None, "ok"
    if not (os.path.exists(pdb_path) and os.path.exists(am_path)):
        try:
            r = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=15)
            if r.status_code == 404:
                pred_status = "no_record"
            else:
                r.raise_for_status()
                pred = r.json()[0] if r.json() else None
                pred_status = "ok" if pred else "no_record"
        except requests.RequestException:
            pred_status = "timeout"

    # 2a. AlphaFold structure
    try:
        if not os.path.exists(pdb_path):
            if pred is None:
                raise _SourceFailed(pred_status)
            _download(pred["pdbUrl"], pdb_path, must_contain="ATOM")
        model = PDBParser(QUIET=True).get_structure("af", pdb_path)[0]
        if pos not in model["A"]:
            # long proteins are split into fragments; this residue isn't in fragment 1
            raise _SourceFailed("no_record")
        res = model["A"][pos]

        # SASA = Solvent Accessible Surface Area. In protein biology, SASA measures how much of a protein's surface is accessible to the surrounding solvent, usually water.
        # Shrake–Rupley is a numerical algorithm for estimating SASA.
        ShrakeRupley().compute(model, level="R")
        plddts = [r["CA"].get_bfactor() for r in model["A"] if "CA" in r]
        ev["structure"] = {"plddt": round(res["CA"].get_bfactor(), 1),
                           # computed from the file so it also works when only the cache is used
                           "mean_plddt": round(sum(plddts) / len(plddts), 1),
                           "rel_sasa": round(res.sasa / MAX_ASA[ref], 2)}
        mark("alphafold", "ok")
    except _SourceFailed as e:
        mark("alphafold", e.status)
    except requests.RequestException:
        mark("alphafold", "timeout")
    except Exception:
        mark("alphafold", "error")


    # 3. AlphaMissense (independent of whether the structure step worked)
    try:
        if not os.path.exists(am_path):
            if pred is None:
                raise _SourceFailed(pred_status)
            if not pred.get("amAnnotationsUrl"):
                raise _SourceFailed("no_record")
            _download(pred["amAnnotationsUrl"], am_path, must_contain="protein_variant")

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
    except _SourceFailed as e:
        mark("alphamissense", e.status)
    except requests.RequestException:
        mark("alphamissense", "timeout")
    except Exception:
        mark("alphamissense", "error")



    # 4. ClinVar (local file)
    try:
        ev["clinvar"] = clinvar_lookup(clinvar_df, gene, ref, pos, alt)
        mark("clinvar", "ok" if ev["clinvar"] else "no_record")
        if not ev["clinvar"]:
            ev.pop("clinvar")
    except Exception:
        ev.pop("clinvar", None)
        mark("clinvar", "error")


    ev["sources"]["gnomad"] = "not_queried"; ev["missing"].append("gnomad")
    return add_labels(ev) if "structure" in ev else ev





def finalize(ev):
    cv = ev.get("clinvar")
    if cv and not (cv.get("classification") or "").lower().startswith(("pathogenic", "likely pathogenic")):
        cv.pop("conditions", None)          # evaluated-for, not caused-by
    st = ev.get("structure")
    if st and st["plddt_band"] in ("low", "very low"):
        st["burial"] = "not reliable (low structure confidence at this residue)"
    if "protein" in ev and ev["protein"].get("ref_check") == "ok":
        ev["protein"].pop("ref_check")
    return ev




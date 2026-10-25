# scripts/slim_clinvar.py  (run once) => (python scripts\slim_clinvar.py)

# Only run this script once, this will save a slim copy in data directory, and the app will load that copy: this will make the app run faster

import pandas as pd
cols = ["GeneSymbol", "Type", "Name", "ClinicalSignificance", "ReviewStatus",
        "PhenotypeList", "Assembly", "Oncogenicity", "SomaticClinicalImpact"]
chunks = pd.read_csv("data/variant_summary.txt.gz", sep="\t", usecols=cols, chunksize=500_000)
# downlaod the "variant_summary.txt.gz" file from "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"

df = pd.concat(c[(c["Assembly"] == "GRCh38") & (c["Type"] == "single nucleotide variant")]
               for c in chunks)
df.to_parquet("data/clinvar_slim.parquet")
print(len(df), "rows saved")
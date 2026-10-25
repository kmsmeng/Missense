# scripts/slim_clinvar.py  (run once)
import pandas as pd
cols = ["GeneSymbol", "Type", "Name", "ClinicalSignificance", "ReviewStatus",
        "PhenotypeList", "Assembly", "Oncogenicity", "SomaticClinicalImpact"]
chunks = pd.read_csv("variant_summary.txt.gz", sep="\t", usecols=cols, chunksize=500_000)
df = pd.concat(c[(c["Assembly"] == "GRCh38") & (c["Type"] == "single nucleotide variant")]
               for c in chunks)
df.to_parquet("data/clinvar_slim.parquet")
print(len(df), "rows saved")
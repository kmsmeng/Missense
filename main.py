import pandas as pd

from core.evidence import build_evidence, finalize
df = pd.read_parquet("data/clinvar_slim.parquet")
print(finalize(build_evidence("TP53", "R", 175, "H", df))["sources"])   
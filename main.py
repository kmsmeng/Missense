import pandas as pd

from core.evidence import build_evidence, finalize
from core.explain import explain

df = pd.read_parquet("data/clinvar_slim.parquet")
"""
# ImportError: Unable to find a usable engine; tried using: 'pyarrow', 'fastparquet'.
# A suitable version of pyarrow or fastparquet is required for parquet support.
# Trying to import the above resulted in these errors:
"""

# print(finalize(build_evidence("TP53", "R", 175, "H", df))["sources"])

ev = finalize(build_evidence("TP53", "R", 175, "H", df))

# ev = finalize(build_evidence("TP53", "K", 175, "H", df))
print(ev["protein"])

resp_text = explain(ev)
print(resp_text)
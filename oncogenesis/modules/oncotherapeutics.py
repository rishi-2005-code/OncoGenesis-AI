"""Read existing research results without promoting assay agreement to efficacy."""
import json
from pathlib import Path
from .oncovalidate import evaluate_external

def read_agreement(path):
    r=json.loads(Path(path).read_text())
    if r.get("status")!="exploratory_name_match_measurement_agreement_only":
        raise ValueError("Unexpected evidence type")
    return {k:r[k] for k in ("status","matched_pairs","matched_models","matched_compounds","scored_compounds","median_spearman","limitations")}

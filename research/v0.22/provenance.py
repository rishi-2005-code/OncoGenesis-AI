"""Fail-closed metadata checks before external evaluation; not proof of independence."""
import csv,re,argparse,json
from pathlib import Path

def audit(rows):
    required=("split","source","patient_id","slide_id","image_sha256")
    seen={k:{} for k in ("patient_id","slide_id","image_sha256")}
    groups=set()
    for row in rows:
        if any(not str(row.get(k,"")).strip() or str(row[k]).strip().lower() in ("unknown","none","na","n/a") for k in required):
            raise ValueError("Missing provenance")
        split=row["split"]
        if split not in ("train","validation","external"):raise ValueError("Unknown split")
        groups.add(split)
        if not re.fullmatch("[0-9a-f]{64}",row["image_sha256"]):raise ValueError("Invalid image hash")
        for k,ids in seen.items():
            key=row[k].strip()
            # IDs must already be globally canonical across source datasets.
            if key in ids and ids[key]!=split:raise ValueError("Cross-split "+k+" overlap")
            ids[key]=split
    if groups!={"train","validation","external"}:raise ValueError("Missing split")
    return {"status":"metadata_disjoint_only","rows":len(rows),"limitations":"IDs and image hashes supplied by operator; require independent source audit, globally canonical IDs, taxonomy review and near-duplicate checks. Not proof of independent evaluation."}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--manifest",type=Path,required=True);a=p.parse_args()
    with a.manifest.open(newline="") as f:print(json.dumps(audit(list(csv.DictReader(f))),indent=2))

"""Coverage of audited longitudinal measurements, not a treatment model."""
import csv,io,zipfile,math
from collections import Counter

def read_inventory(audit_zip):
    with zipfile.ZipFile(audit_zip) as z:
        rows=list(csv.DictReader(io.StringIO(z.read("trajectory_inventory.csv").decode())))
    if not rows: raise ValueError("Empty inventory")
    seen=set(); kept=[]; excluded=[]
    for r in rows:
        key=(r["cell_line"],r["experiment"],r["replicate"])
        if key in seen: raise ValueError("Duplicate replicate")
        seen.add(key)
        n=int(r["observations"]); post=int(r["post_final_treatment_observations"])
        first=float(r["first_hour"]); last=float(r["last_hour"])
        if not (math.isfinite(first) and math.isfinite(last) and 0<=first<=last and 0<=post<=n and n>=3):
            raise ValueError("Invalid coverage")
        if int(r["internal_missing"]) or int(r["negative"]): raise ValueError("QC failure")
        if r["source_recovery_label"] not in {"0.0","1.0","0","1"}: raise ValueError("Invalid source label")
        if key[:2]==("BT474","GH1950_1treat"): excluded.append(r)
        else: kept.append(r)
    return kept,excluded

def coverage(rows):
    return {"trajectories":len(rows),
            "workbook_pairs":len({(r["cell_line"],r["experiment"]) for r in rows}),
            "recorded_values":sum(int(r["observations"]) for r in rows),
            "post_final_treatment_values":sum(int(r["post_final_treatment_observations"]) for r in rows),
            "by_cell_line":dict(Counter(r["cell_line"] for r in rows))}

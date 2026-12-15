"""Inventory original legacy HMS LINCS spreadsheets without inventing schema."""
from pathlib import Path
import hashlib
import json

def inventory(root,manifest):
    import pandas as pd
    rows=[]
    for record in manifest["files"]:
        name=record["filename"]
        if not name.startswith("Screen") or not name.endswith(".xls"): continue
        if Path(name).name!=name: raise ValueError("Unsafe filename")
        p=Path(root)/name
        with p.open("rb") as f: h=hashlib.file_digest(f,"sha256").hexdigest()
        if h!=record["sha256"] or p.stat().st_size!=record["bytes"]:
            raise ValueError("Fingerprint mismatch: "+name)
        with pd.ExcelFile(p,engine="xlrd") as book:
            sheets=[]
            for sheet in book.sheet_names:
                preview=book.parse(sheet,header=None,nrows=12)
                sheets.append({"name":sheet,"preview_columns":int(preview.shape[1]),
                    "preview_nonempty_cells":int(preview.notna().sum().sum())})
        rows.append({"filename":name,"sha256":h,"sheets":sheets,
                     "status":"inventory_only; experimental schema needs source review"})
    if len(rows)!=7: raise ValueError("Expected seven original LINCS workbooks")
    return rows

if __name__=="__main__":
    import argparse
    a=argparse.ArgumentParser()
    a.add_argument("--data",required=True)
    a.add_argument("--manifest",default="research/v0.4/dataset_manifest.json")
    a.add_argument("--out",required=True,type=Path)
    args=a.parse_args()
    result=inventory(args.data,json.loads(Path(args.manifest).read_text()))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2))

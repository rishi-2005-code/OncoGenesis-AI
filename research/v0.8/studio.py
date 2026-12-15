"""Static evidence dashboard: no raw data, predictions or clinical decisions."""
import argparse,json
from pathlib import Path
from html import escape

def render(report):
    if report.get("status")!="cached_data_inventory_only": raise ValueError("Unexpected report type")
    rows=report["files"]
    if not rows: raise ValueError("Empty report")
    total=sum(r["data_rows"] for r in rows)
    finite=sum(r["finite_gr_rows"] for r in rows)
    missing=sum(r["missing_identifier_rows"] for r in rows)
    if any(not (0<=r["finite_gr_rows"]<=r["data_rows"] and 0<=r["missing_identifier_rows"]<=r["data_rows"]) for r in rows):
        raise ValueError("Invalid counts")
    tr="".join("<tr>"+"".join("<td>"+escape(str(v))+"</td>" for v in (r["filename"],r["aggregation_level"],r["data_rows"],r["finite_gr_rows"],r["missing_identifier_rows"]))+"</tr>" for r in rows)
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>OncoResearch Studio | LINCS audit</title><style>body{{font:16px system-ui;color:#172b38;background:#f1f5f6;margin:0}}main{{max-width:1000px;margin:auto;padding:32px}}h1{{margin-bottom:4px}}.sub{{color:#526474}}.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:14px;margin:24px 0}}.card,section{{background:white;border:1px solid #d9e3e6;border-radius:12px;padding:20px}}.num{{font-size:30px;font-weight:700;color:#17676a}}table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{text-align:left;padding:12px;border-bottom:1px solid #e1e7ea}}.scroll{{overflow:auto}}footer{{padding-top:24px;color:#526474}}a{{color:#17676a}}</style></head><body><main><p class="sub">ONCOGENESIS AI / v0.8 / RESEARCH ONLY</p><h1>OncoResearch Studio</h1><p class="sub">Harvard LINCS measurement inventory — source data quality, not clinical efficacy.</p><div class="cards"><div class="card">Workbooks<div class="num">{len(rows)}</div></div><div class="card">Measurement rows<div class="num">{total:,}</div></div><div class="card">Finite GR values<div class="num">{finite:,}</div></div><div class="card">Missing identifier rows<div class="num">{missing:,}</div></div></div><section><h2>Workbook coverage</h2><div class="scroll"><table><thead><tr><th>File</th><th>Level</th><th>Rows</th><th>Finite GR</th><th>Missing IDs</th></tr></thead><tbody>{tr}</tbody></table></div><h2>Evidence limitations</h2><p>{escape(report["limitations"])}</p><p>Local fingerprints checked. Publisher-wide authentication, numerical preprocessing reconciliation, treated model reproduction and chemical crosswalk remain incomplete.</p><p><a href="https://lincs.hms.harvard.edu/db/datasets/">Original HMS LINCS catalog</a></p></section><footer>Not for clinical use. No raw experimental records or patient data displayed.</footer></main></body></html>"""

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(render(json.loads(a.report.read_text())),encoding="utf-8")

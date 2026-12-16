"""Render an offline evidence dashboard from aggregate, research-only reports."""
import argparse, json
from html import escape
from pathlib import Path

def render(current, previous):
    l=current["longitudinal"]
    g=current["genomics"]["shared"]
    b=current["genomics"]["breast"]
    p=previous["original_median_correlation"]
    rows="".join("<tr><td>"+escape(f["group"])+"</td><td>"+str(f["trajectories"])+"</td>"+"".join("<td>"+format(f["mae"][k],".4f")+"</td>" for k in ("persistence","local_linear","training_median_drift"))+"</tr>" for f in l["folds"])
    bars="".join("<p>"+escape(k.replace("_"," "))+" <strong>"+format(v,".4f")+"</strong></p><meter min='0' max='1' value='"+str(v)+"'></meter>" for k,v in l["macro_mae"].items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>OncoResearch Studio | v0.14</title><style>body{{font:16px system-ui;color:#203640;background:#f1f5f5;margin:0}}main{{max-width:920px;margin:auto;padding:30px}}section{{background:white;border:1px solid #d8e4e5;border-radius:12px;margin:18px 0;padding:22px}}h1{{font-size:32px;margin:8px 0}}h2{{font-size:20px}}p{{line-height:1.55}}table{{border-collapse:collapse;width:100%}}th,td{{padding:10px;border-bottom:1px solid #d8e4e5;text-align:right}}th:first-child,td:first-child{{text-align:left}}meter{{width:100%;height:20px}}.scroll{{overflow:auto}}.muted{{color:#526771}}summary{{cursor:pointer;font-weight:600}}</style></head><body><main><p class="muted">ONCOGENESIS AI / v0.14 / RESEARCH ONLY</p><h1>OncoResearch Studio</h1><p>Measured aggregate evidence, not clinical predictions or recommendations.</p><section><h2>New: longitudinal measurement forecasting</h2><p>{l['evaluated']} trajectories in {l['source_groups']} original experiment groups. Lower normalized mean absolute error is better.</p>{bars}<details><summary>Inspect experiment-group error table</summary><div class="scroll"><table><thead><tr><th>Group</th><th>Trajectories</th><th>Persistence</th><th>Local linear</th><th>Training median drift</th></tr></thead><tbody>{rows}</tbody></table></div></details><p class="muted">Short-window forecasting of processed observations only; no intervention prediction or mechanistic validation.</p></section><section><h2>New: joint genomic coverage</h2><p>{g['models']:,} shared models and {g['gene_ids']:,} unambiguous gene IDs. {g['both_finite']:,} of {g['paired_entries']:,} positions have both measurements finite ({100*g['both_finite']/g['paired_entries']:.2f}%).</p><p>Breast-lineage overlap: {b['models']} models; complete joint profiles: {b['models_complete']}. Ambiguous expression columns excluded: {current['genomics']['expression_excluded_columns']}.</p><p class="muted">Coverage and missingness only, not dependency inference.</p></section><section><h2>Previously reported: cross-assay robustness (v0.13)</h2><p>PCA-Ridge median correlation: {p['pca5_ridge']:.4f}; measured GDSC reference: {p['LN_IC50']:.4f}; valid resamples: {previous['valid_draws']}/{previous['bootstrap_draws']}.</p><p class="muted">Historical evidence, not rerun in this release. Weak agreement; accepted-resample quantiles are conditional, not confirmatory confidence intervals.</p></section><section><h2>Evidence boundaries</h2><p>{escape(current['limitations'])}</p><p>Published mechanistic models have different targets and validation methods. No direct numerical superiority or clinical utility is claimed. No private data included.</p></section></main></body></html>"""

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--current",type=Path,required=True)
    p.add_argument("--previous",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(render(json.loads(a.current.read_text()),json.loads(a.previous.read_text())),encoding="utf-8")

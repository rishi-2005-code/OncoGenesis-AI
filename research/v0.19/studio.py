"""Offline OncoResearch Studio view of the committed aggregate evidence."""
import argparse,json
from html import escape
from pathlib import Path

def render(r):
    q=r["qc"];m=r["fold_metrics"][2]["metrics"];i=r["instance_subset"]
    total=sum(v["patches"] for v in q)
    excluded=sum(v["background_mismatch_patches"] for v in q)
    table=lambda rows:"".join("<tr><td>"+escape(str(k))+"</td><td>"+format(v,".2%")+"</td></tr>" for k,v in rows)
    return f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>OncoResearch Studio | OncoVision v0.19</title><style>body{{font:16px system-ui;background:#edf4f5;color:#183640;margin:0}}main{{max-width:920px;margin:auto;padding:24px}}section{{background:white;border:1px solid #d5e3e5;border-radius:12px;margin:18px 0;padding:22px}}table{{border-collapse:collapse;width:100%}}td,th{{text-align:left;padding:9px;border-bottom:1px solid #d5e3e5}}td:last-child,th:last-child{{text-align:right}}.warn{{border-left:4px solid #a45c25;padding-left:12px}}p{{line-height:1.5}}</style><main><p>ONCOGENESIS AI / RESEARCH ONLY</p><h1>OncoResearch Studio — OncoVision v0.19</h1><section><h2>Data quality</h2><p>{total:,} patches inspected at original resolution; {excluded} background-inconsistent patches excluded; {sum(v['overlap_pixels'] for v in q):,} overlapping class pixels marked ambiguous.</p><p>{escape(r['slide_separation'])}</p></section><section><h2>Held-out original Fold 3</h2><p>64×64 CPU U-Net; foreground Dice <strong>{m['foreground_dice']:.2%}</strong>; same-resolution intensity baseline {r['same_resolution_threshold']['fold_dice'][2]:.2%}.</p><table><tr><th>Nuclear category</th><th>Semantic Dice</th></tr>{table((k,v) for k,v in m['class_dice'].items() if k!='background')}</table><p class="warn">Three categories have zero Dice. Not a reliable multiclass model or clinical diagnostic system.</p></section><section><h2>Instance diagnostic</h2><p>{i['patches']} breast patches; pooled binary PQ {i['pooled_binary_pq']:.2%}, detection F1 {i['detection_f1']:.2%}.</p><p>{escape(i['limitations'])}</p><p>Published HoVer-Net: mPQ 0.4629, bPQ 0.6596. Different protocols; no direct comparison.</p></section><section><h2>Foreground Dice by tissue</h2><table><tr><th>Tissue</th><th>Dice</th></tr>{table(r['test_tissue_foreground_dice'].items())}</table></section><p>Research only; no raw data or model weights redistributed. PanNuke: Gamper et al., arXiv:2003.10778.</p></main></html>"""
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--report",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.write_text(render(json.loads(a.report.read_text())),encoding="utf-8")

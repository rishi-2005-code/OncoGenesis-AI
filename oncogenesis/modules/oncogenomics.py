"""Streaming expression/metadata coverage. No genetic dependency inference."""
import csv

def expression_coverage(metadata,expression):
    with open(metadata,newline="",encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    ids=[r["ModelID"] for r in rows]
    if not ids or len(ids)!=len(set(ids)) or not all(ids): raise ValueError("Invalid model IDs")
    breast={r["ModelID"] for r in rows if r["OncotreeLineage"]=="Breast"}
    with open(expression,newline="",encoding="utf-8-sig") as f:
        reader=csv.reader(f); header=next(reader)
        if len(header)<2 or len(set(header[1:]))!=len(header)-1: raise ValueError("Invalid gene header")
        profiles=set()
        for r in reader:
            if len(r)!=len(header) or not r[0] or r[0] in profiles: raise ValueError("Invalid expression row")
            profiles.add(r[0])
    if not profiles: raise ValueError("Empty expression")
    return {"metadata_rows":len(ids),"expression_profiles":len(profiles),
            "gene_features":len(header)-1,"matched_metadata_profiles":len(profiles&set(ids)),
            "breast_metadata_rows":len(breast),"breast_expression_profiles":len(profiles&breast),
            "status":"coverage_only_not_gene_dependency"}

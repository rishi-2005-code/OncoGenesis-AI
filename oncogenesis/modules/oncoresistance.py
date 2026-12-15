"""Describe source recovery annotations; not evidence of genetic resistance."""
from collections import Counter

def label_coverage(rows):
    counts=Counter()
    for r in rows:
        label=float(r["source_recovery_label"])
        if label not in (0,1): raise ValueError("Unknown label")
        counts[(r["cell_line"],int(label))]+=1
    return {"status":"source_recovery_labels_only",
            "by_cell_line":{line:{"recovery_label_1":counts[line,1],
                                 "recovery_label_0":counts[line,0]}
                            for line in sorted({k[0] for k in counts})},
            "limitations":"Author annotations, not independently verified resistance mechanisms or clinical outcomes."}

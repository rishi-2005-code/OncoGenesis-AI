"""Audit CSV group identifiers; no clinical or patient data is bundled."""
import csv
import sys

def groups(path, column):
    with open(path, newline="", encoding="utf-8") as f:
        values = [row[column].strip() for row in csv.DictReader(f)]
    if not values or not all(values):
        raise ValueError("empty partition or identifier")
    return set(values)

def count_overlaps(partitions):
    names = list(partitions)
    return {(a,b):len(partitions[a]&partitions[b])
            for i,a in enumerate(names) for b in names[i+1:]}

if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("usage: python tools/group_overlap_audit.py group_column train.csv validation.csv test.csv")
    column = sys.argv[1]
    partitions = {n:groups(p,column) for n,p in zip(("train","validation","test"),sys.argv[2:])}
    counts = count_overlaps(partitions)
    for (a,b),count in counts.items():
        print(f"{a}/{b}: {count} shared groups")
    raise SystemExit(any(counts.values()))

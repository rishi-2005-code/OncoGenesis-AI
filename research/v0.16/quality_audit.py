"""Read-only measurement scale and source identity QC, not treatment prediction."""
import argparse, csv, ctypes as C, hashlib, io, json, zipfile
from collections import Counter
from ctypes.util import find_library
from pathlib import Path
import numpy as np
import openpyxl

ARCHIVE="446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff"
INVENTORY="1f6dc1530fa3130a522c5662bec2030bb7653084d08e89452a04194da1b84052"
LINCS={
"Screen20245_LJP-8.xls":"4d3190109a9873c3254c28380f87b616fa78e6aa13675d45c2881ba7cda3e254",
"Screen20246_LJP-9.xls":"9c973ef662cf4f72174197a02ca28ef6cbf67fe6ea31fa29504579d326445152",
"Screen20247_LJP-10.xls":"ae8cbe3e814195ea9e615e4ac8e8a7d224d500d136fde9e80caccaf5d778f20f",
"Screen20248_LJP-11.xls":"5ffeda699852a90552f150d707c0f6ba6aa375fcc57d76167f9cf1d3a53e3907",
"Screen20249_LJP-12.xls":"70650d60e4598b8a841155c1523526df048467ebe6eb105f751b2bf69ab17954",
"Screen20250_LJP-13.xls":"a32f911155e7afb045b1140e097952bd37fcc3214eb81d7dcd93126012a0ef1b",
"Screen20251_LJP-14.xls":"ebb2f07a60cb2c3052f18f5809e88c9f90e2289c4c71bb3833db807566265a26"}
EXPECTED_LABELS={"50029-3":"MCF7","50057-3":"SKBR3","50058-4":"MDAMB231","50105-3":"BT20","50238-3":"HS578T","50583-7":"MCF10A"}

def verify(p,h):
    with Path(p).open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=h:raise ValueError("Fingerprint mismatch")

def sheet(z,p):
    b=openpyxl.load_workbook(io.BytesIO(z.read(p)),read_only=True,data_only=True)
    try:return list(b.worksheets[0].values)
    finally:b.close()

def scale_qc(t,y,start):
    t,y=np.asarray(t,float),np.asarray(y,float)
    if len(t)!=len(y) or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("Invalid time axis")
    ids=np.flatnonzero((t>=start)&np.isfinite(y))
    if not len(ids):return None
    k=ids[0];u=t-t[k]
    tr=(u>=0)&(u<=48)&np.isfinite(y)
    te=(u>48)&(u<=96)&np.isfinite(y)
    if y[k]<=0 or t[k]-start>6 or tr.sum()<5 or te.sum()<5 or u[tr][-1]<42 or u[te][-1]<90:return None
    early=y[tr]
    if np.any(early<0):raise ValueError("Negative early count")
    return float(y[k]),float(np.median(early)/y[k])

def summarize(records):
    x=np.asarray(records,float)
    if not len(x) or x.ndim!=2 or x.shape[1]!=2 or not np.isfinite(x).all() or np.any(x[:,0]<=0):
        raise ValueError("Invalid scale records")
    return {"eligible_traces":len(x),"anchor_below_one":int((x[:,0]<1).sum()),
            "early_median_over_anchor_above_ten":int((x[:,1]>10).sum()),
            "minimum_anchor":float(x[:,0].min()),"median_anchor":float(np.median(x[:,0])),
            "maximum_median_over_anchor":float(x[:,1].max())}

def longitudinal(archive,inventory):
    verify(archive,ARCHIVE);verify(inventory,INVENTORY)
    with zipfile.ZipFile(inventory) as z:
        inv=list(csv.DictReader(io.StringIO(z.read("workbook_inventory.csv").decode())))
    groups={"GH1825":[],"other":[]}
    with zipfile.ZipFile(archive) as z:
        for w in inv:
            if w["experiment"]=="GH1950_1treat" or "UTCtrl" in w["experiment"]:continue
            c=sheet(z,w["condition_file"]);start=float(c[11][1])
            if c[10][1]!="Elapsed Time at Treatment" or c[2][1]!=int(w["replicates"]):raise ValueError("Conditions schema")
            if abs(start-(c[5][1]-c[8][1]).total_seconds()/3600)>1e-5:raise ValueError("Cached time mismatch")
            r=[v for v in sheet(z,w["count_file"]) if isinstance(v[0],(int,float))]
            t=[v[0] for v in r]
            for j in range(int(w["replicates"])):
                y=[v[j+1] if len(v)>j+1 and isinstance(v[j+1],(int,float)) else np.nan for v in r]
                q=scale_qc(t,y,start)
                if q is not None:groups["GH1825" if w["experiment"].split("_")[0]=="GH1825" else "other"].append(q)
    return {k:summarize(v) for k,v in groups.items()}

class Value(C.Union):
    _fields_=[("i",C.c_int),("d",C.c_double),("s",C.c_char_p)]
class Cell(C.Structure):
    _fields_=[("type",C.c_ubyte),("value",Value)]
def check(rc):
    if rc:raise ValueError(f"FreeXL error {rc}")
def value(lib,h,r,c):
    v=Cell();check(lib.freexl_get_cell_value(h,r,c,C.byref(v)))
    if v.type==102:return v.value.i
    if v.type==103:return v.value.d
    if 104<=v.type<=108 and v.value.s:return v.value.s.decode()
    return None

def label_summary(pairs):
    counts=Counter(pairs)
    return {"rows":sum(counts.values()),"comparator_id_rows":sum(n for (i,l),n in counts.items() if i=="50583-7"),
            "label_mismatches":sum(n for (i,l),n in counts.items() if EXPECTED_LABELS.get(i)!=l),
            "distinct_cell_ids":len({i for i,l in counts}),
            "unexpected_labels":sorted({str(l) for i,l in counts if EXPECTED_LABELS.get(i)!=l})}

def lincs(root):
    path=find_library("freexl")
    if not path:raise RuntimeError("FreeXL unavailable")
    lib=C.CDLL(path);out=[]
    for name,digest in LINCS.items():
        p=Path(root)/name;verify(p,digest)
        h=C.c_void_p()
        try:
            check(lib.freexl_open(str(p).encode(),C.byref(h)))
            n=C.c_uint();check(lib.freexl_get_info(h,32010,C.byref(n)))
            pairs=None
            for j in range(n.value):
                label=C.c_char_p();check(lib.freexl_get_worksheet_name(h,j,C.byref(label)))
                if label.value!=b"Data":continue
                check(lib.freexl_select_active_worksheet(h,j))
                r,c=C.c_uint(),C.c_ushort();check(lib.freexl_worksheet_dimensions(h,C.byref(r),C.byref(c)))
                headers=[value(lib,h,0,k) for k in range(c.value)]
                i,k=headers.index("Cell"),headers.index("CellLine")
                pairs=[(value(lib,h,z,i),value(lib,h,z,k)) for z in range(1,r.value)]
            if pairs is None:raise ValueError("Missing Data worksheet")
            out.append({"file":name,**label_summary(pairs)})
        finally:
            if h.value:lib.freexl_close(h)
    return {"files":out,"comparator_id":"50583-7","comparator_label":"MCF10A",
            "comparator_rows":sum(f["comparator_id_rows"] for f in out),"label_mismatches":sum(f["label_mismatches"] for f in out)}

def run(archive,inventory,root):
    return {"status":"measurement_and_identity_qc_only","longitudinal":longitudinal(archive,inventory),"lincs":lincs(root),
            "limitations":"Retrospective eligibility uses future coverage; QC threshold chosen after prior failure. No new fit, corrected counts, therapeutic comparison, independent genomic validation or clinical inference."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","inventory","root","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.write_text(json.dumps(run(a.archive,a.inventory,a.root),indent=2)+"\n")

"""Legacy LINCS read-only schema and completeness audit, not efficacy analysis."""
import ctypes as C
from ctypes.util import find_library
from collections import Counter
from pathlib import Path
import hashlib, math, json

class Value(C.Union):
    _fields_=[("i",C.c_int),("d",C.c_double),("s",C.c_char_p)]
class Cell(C.Structure):
    _fields_=[("type",C.c_ubyte),("value",Value)]

def check(rc):
    if rc: raise ValueError(f"FreeXL error {rc}")

def get_library():
    path=find_library("freexl")
    if not path: raise RuntimeError("Install system FreeXL library")
    lib=C.CDLL(path)
    lib.freexl_version.restype=C.c_char_p
    return lib

def get_value(lib,h,r,c):
    v=Cell()
    check(lib.freexl_get_cell_value(h,r,c,C.byref(v)))
    if v.type==102: return v.value.i
    if v.type==103: return v.value.d
    if 104<=v.type<=108 and v.value.s: return v.value.s.decode("utf-8")
    return None

def finite(value):
    return isinstance(value,(int,float)) and math.isfinite(value)

def audit(path):
    lib=get_library(); h=C.c_void_p()
    try:
        check(lib.freexl_open(str(path).encode(),C.byref(h)))
        n=C.c_uint();check(lib.freexl_get_info(h,32010,C.byref(n)))
        sheets=[]; result=None
        for j in range(n.value):
            name=C.c_char_p()
            check(lib.freexl_get_worksheet_name(h,j,C.byref(name)))
            label=name.value.decode()
            check(lib.freexl_select_active_worksheet(h,j))
            r,c=C.c_uint(),C.c_ushort()
            check(lib.freexl_worksheet_dimensions(h,C.byref(r),C.byref(c)))
            sheets.append({"name":label,"rows_including_header":r.value,"columns":c.value})
            if label!="Data": continue
            headers=[get_value(lib,h,0,k) for k in range(c.value)]
            def column(choices):
                hits=[i for i,v in enumerate(headers) if v in choices]
                if len(hits)!=1: raise ValueError(f"Ambiguous or missing column: {choices}")
                return hits[0]
            cell=column(["Cell"]); compound=column(["Small Molecule","SmallMolecule"])
            gr=column(["Normalized Growth Rate Inhibition Value","Mean Normalized Growth Rate Inhibition Value"])
            time=headers.index("Timepoint") if "Timepoint" in headers else None
            units=headers.index("Timepoint Unit") if "Timepoint Unit" in headers else None
            levels=set(); compounds=set(); times=Counter(); timeunits=Counter(); count=0; valid=0; missing_id=0
            for i in range(1,r.value):
                a,b,v=[get_value(lib,h,i,k) for k in (cell,compound,gr)]
                if a is None and b is None and v is None: continue
                count+=1
                if a is None or b is None: missing_id+=1
                else: levels.add(str(a)); compounds.add(str(b))
                valid+=int(finite(v))
                if time is not None: times[str(get_value(lib,h,i,time))]+=1
                if units is not None: timeunits[str(get_value(lib,h,i,units))]+=1
            result={"data_rows":count,"finite_gr_rows":valid,"missing_or_nonnumeric_gr_rows":count-valid,"missing_identifier_rows":missing_id,
                    "distinct_cell_ids":len(levels),"distinct_compound_batch_ids":len(compounds),
                    "timepoints":dict(times),"time_units":dict(timeunits),"gr_column":headers[gr],
                    "aggregation_level":"replicate" if "Replicate" in headers else "summary"}
        if result is None: raise ValueError("Missing Data worksheet")
        return {"filename":path.name,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                "reader_version":lib.freexl_version().decode(),"sheets":sheets,**result}
    finally:
        if h.value: lib.freexl_close(h)

def run(root,manifest):
    paths=sorted(Path(root).glob("Screen*.xls"))
    expected={r["filename"]:r["sha256"] for r in manifest["files"] if r["filename"].endswith(".xls")}
    if set(p.name for p in paths)!=set(expected): raise ValueError("Unexpected LINCS file collection")
    results=[]
    for p in paths:
        if hashlib.sha256(p.read_bytes()).hexdigest()!=expected[p.name]:
            raise ValueError("Fingerprint mismatch")
        results.append(audit(p))
    return {"status":"cached_data_inventory_only","files":results,
            "limitations":"Replicate and summary rows overlap; do not pool as independent observations. No recalculation, compound matching, ranking, or efficacy inference."}

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--data",required=True,type=Path)
    p.add_argument("--manifest",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.data,json.loads(a.manifest.read_text())),indent=2)+"\n")

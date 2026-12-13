#!/usr/bin/env python3
"""Inspect the two source-verified original Getman-Pickering workbooks.

This is a schema gate for plant/dish-level contrasts, not an efficacy result.
"""
import argparse,hashlib,io,json,zipfile
from collections import Counter
from pathlib import Path
from openpyxl import load_workbook
PINS={"Fertilizer_Experiment_1.xlsx":"5b6e5608fd8e7b2365f5ed52145300543ef2b8a28fd4c95271fd96d29b1a76f6","Fertilizer_Experiment_2.xlsx":"4367b71df7d4ba438e392376c2c82cb2fe84f142d82702cff9f0c47200b7b43b"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out={}
    with zipfile.ZipFile(a.zip) as z:
        for name,sha in PINS.items():
            names=[n for n in z.namelist() if Path(n).name==name and not n.endswith("/")]
            if len(names)!=1:raise ValueError("source member "+name)
            raw=z.read(names[0])
            if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError("source digest "+name)
            w=load_workbook(io.BytesIO(raw),data_only=True,read_only=True)
            tabs={}
            for s in w:
                rows=[list(r) for r in s.iter_rows(values_only=True)]
                nonempty=[r for r in rows if any(v is not None for v in r)]
                width=max((max((i+1 for i,v in enumerate(r) if v is not None),default=0) for r in nonempty),default=0)
                tabs[s.title]={"n_nonempty_rows":len(nonempty),"width":width,"first_rows":[r[:width] for r in nonempty[:6]],"column_value_counts_after_first_row":[{"index":i,"values":dict(c)} for i in range(width) if len(c:=Counter(str(r[i]) for r in nonempty[1:]))<=20]}
            out[name]=tabs
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,default=str)+"\n")
    print("MYCORRHIZA_SCHEMA",json.dumps(out,default=str))
if __name__=="__main__":main()

#!/usr/bin/env python3
"""Fetch official EIDC accompanying documentation; inspect source semantics, not response."""
import urllib.request,pathlib,os,hashlib,zipfile,io,json,re,html
from pypdf import PdfReader
out=pathlib.Path(os.environ["RUNNER_TEMP"])/"oxygen_docs";out.mkdir(exist_ok=True)
url="https://data-package.ceh.ac.uk/sd/23f194b0-1e21-4f14-be9c-6eabdcc1feb7.zip"
with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"gesui-ChemPop-official-docs-census"}),timeout=120) as r:
 b=r.read(50*1024*1024+1)
assert len(b)<=50*1024*1024
items=[];hits=[]
pattern=r"biochemical oxygen demand|biological oxygen demand|\bBOD\b|oxygen.?dissolved|dissolved oxygen|oxygen.?saturation|WQ_MEAN_LOQ2"
with zipfile.ZipFile(io.BytesIO(b)) as z:
 for f in z.infolist():
  if f.is_dir():continue
  assert f.file_size<=50*1024*1024
  x=z.read(f);items.append(dict(path=f.filename,size=len(x),sha256=hashlib.sha256(x).hexdigest()))
  name=f.filename.lower();parts=[]
  try:
   if name.endswith(".pdf"):
    parts=[(f"page {i+1}",p.extract_text() or "") for i,p in enumerate(PdfReader(io.BytesIO(x)).pages)]
   elif name.endswith(".docx"):
    from xml.etree import ElementTree as ET
    with zipfile.ZipFile(io.BytesIO(x)) as zz:
     root=ET.fromstring(zz.read("word/document.xml"))
     parts=[("document", "\n".join("".join(a.itertext()) for a in root.iter() if a.tag.endswith("}p")))]
   elif name.endswith((".txt",".csv",".html",".md",".xml",".json")):
    parts=[("text",html.unescape(re.sub(r"<[^>]+>"," ",x.decode("utf-8","replace"))) if name.endswith((".html",".xml")) else x.decode("utf-8","replace"))]
   elif name.endswith(".xlsx"):
    from openpyxl import load_workbook
    book=load_workbook(io.BytesIO(x),read_only=True,data_only=True)
    parts=[(sh.title,"\n".join(" | ".join(str(v) for v in row if v is not None) for row in sh.values)) for sh in book]
   for loc,s in parts:
    for match in list(re.finditer(pattern,s,re.I))[:30]:
     hits.append(dict(path=f.filename,location=loc,excerpt=re.sub(r"\s+"," ",s[max(0,match.start()-180):match.end()+260])))
  except Exception as e:items[-1]["extract_error"]=type(e).__name__+": "+str(e)[:200]
info=dict(status="SOURCE_DOCUMENTATION_CENSUS",url=url,sha256=hashlib.sha256(b).hexdigest(),members=items,matched_excerpts=hits)
(out/"receipt.json").write_text(json.dumps(info,indent=2,ensure_ascii=False));print(json.dumps(info,ensure_ascii=False))

#!/usr/bin/env python3
"""Explain the pre-effect source mismatch using published code only; no rescue fitting."""
import hashlib,urllib.request,re,json,pathlib,sys
PINS=[(63675684,6453,"59f3830471f281aff5096f2acfc1ad63","3cd39966fbff8646a1375e99f9484f2b49dd08dcb0ea668bab5e4dda8a571b46","README"),(63675687,43441,"d7ee2f332d7ced5d71eb0cb0a5193a81","7a320d25bc5571186e3c890dec91f316861e97058db42b6433a9e54145d24b51","R")]
def main():
    ans={}
    for i,n,md,h,k in PINS:
        with urllib.request.urlopen(urllib.request.Request(f"https://ndownloader.figshare.com/files/{i}",headers={"User-Agent":"academic codebook audit","Accept-Encoding":"identity"}),timeout=60) as r:b=r.read(n+1)
        assert len(b)==n and hashlib.md5(b).hexdigest()==md and hashlib.sha256(b).hexdigest()==h
        t=b.decode("utf-8-sig");ls=t.splitlines();hits=set()
        for j,l in enumerate(ls):
            if re.search(r"ANPP3|PlantAsynchrony|PlantRichness|rawANPPstability|dry_weight|asin\(|sqrt\(|read\.csv",l,re.I):
                hits.update(range(max(0,j-1),min(len(ls),j+2)))
        ans[k]={"matching_lines":[f"{j+1}: {ls[j][:400]}" for j in sorted(hits) if not re.search(r"@|e.mail",ls[j],re.I)][:180],
        "ANPP3_mentions":sum("anpp3" in l.lower() for l in ls)}
    return {"status":"CODEBOOK_AUDIT_COMPLETE","source":ans,"prior_replay_HOLD_unchanged":True,"model_fitted":False}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_HOLD","type":type(e).__name__,"reason":str(e)[:200]}
    (o/"codebook.json").write_text(json.dumps(r,indent=2,ensure_ascii=True)+"\n");print("CODEBOOK",json.dumps(r,ensure_ascii=True),flush=True)

#!/usr/bin/env python3
"""Original NutNet coordinates, pre-treatment GBIF five-family facet census, no ecological fit."""
import argparse,collections,concurrent.futures,hashlib,io,json,math,pathlib,time,urllib.request,urllib.parse,zipfile
import pandas as pd
from pyproj import Geod
SHA="23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da"
KEYS=[6953,5473,7017,9417,5481]
COMMON=set("1894840,1898286,1898544,1902533,1902749,1905383,1909398,1911278,1911461,1913175,1913178,1913351,1916347,1916554,1918632,1918669,1919320,1919698,1919712,1920218,1920258,1920494,1920496,1920506,1920712,1920851,1921590,1922311,1922937,1924097,1925221,1925233,1926054,1926260,1926861,1929270,1929697,1932393,1932411,1932551,1932752,1932976,1933095,1938131,1938810,1938955,1943397,1947335,1949784,4299368,4535809,4535817,5130587,5130682,5131096,5131142,5131910,5132183,5137582,5137695,5137706,5137903,5138561,5140214,5141262,5141297,5142394,5882965,7622059,7633472,7634721,7664111,7728366,7762841,7791190,7791558,7799370,7854318,7934873,7988274,8016522,8035998,8073674,8109173,8138711,8167638,8168644,8203812,8225376,8270406,8277078,8393082,8396242,8404037".split(","));assert len(COMMON)==94
BACKBONE="d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
API="https://api.gbif.org/v1/occurrence/search"
G=Geod(ellps="WGS84")
def sha(b):return hashlib.sha256(b).hexdigest()
def geometry(lon,lat,r):
 p=[G.fwd(lon,lat,-i*360/48,r*1000)[:2] for i in range(48)]
 p=p+[p[0]]
 return "POLYGON (("+", ".join(f"{a:.7f} {b:.7f}" for a,b in p)+"))"
def query(lon,lat,start,end,r,keys):
 pars=[("geometry",geometry(lon,lat,r)),("year",f"{start},{end}"),("limit","0"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("occurrenceStatus","PRESENT"),("facet","speciesKey"),("facetLimit","1000"),("facetMincount","1"),("checklistKey",BACKBONE)]+[("taxonKey",str(k)) for k in keys]
 url=API+"?"+urllib.parse.urlencode(pars)
 for i in range(4):
  try:
   req=urllib.request.Request(url,headers={"User-Agent":"gesui-NutNet-20261201-preenrichment-butterfly-pool","Accept":"application/json"})
   with urllib.request.urlopen(req,timeout=90) as r0:
    b=r0.read(5*1024*1024+1)
   assert len(b)<=5*1024*1024
   j=json.loads(b);total=int(j["count"]);facet=j.get("facets",[])
   ff=[x for x in facet if str(x["field"]).upper()=="SPECIES_KEY"]
   if total==0:counts={}
   else:
    assert len(ff)==1
    vals=ff[0]["counts"];assert len(vals)<1000
    counts={str(x["name"]):int(x["count"]) for x in vals}
    assert len(vals)==len(counts) and all(v>0 for v in counts.values()) and sum(counts.values())<=total
   return dict(status="OK",url=url,sha256=sha(b),total=total,counts=counts,coverage=sum(counts.values())/total if total else None,raw_response=j)
  except Exception as e:
   if i==3:return dict(status="FAILED",url=url,error=type(e).__name__+": "+str(e)[:350])
   time.sleep(2**i+1)
def main(archive,out):
 out.mkdir(parents=True,exist_ok=True);assert sha(archive.read_bytes())==SHA
 with zipfile.ZipFile(archive) as z:
  m=json.loads(z.read("article.json"));q=json.loads(z.read("source_receipt.json"))
  assert m["version"]==4 and len(m["files"])==9
  for f in m["files"]:
   x=z.read(f["name"]);assert len(x)==f["size"] and hashlib.md5(x).hexdigest()==f["computed_md5"] and sha(x)==next(r["sha256"] for r in q["files"] if r["name"]==f["name"])
  s=pd.read_csv(z.open("sites with geolocation and experimental years used.csv"))
 s=s[s.Continent.eq("Europe")].sort_values("site_code");assert len(s)==18
 tasks={}
 for _,r in s.iterrows():
  for rad in [25,50]:
   end=int(r["First nutrient year"])-1
   k=(float(r.Longitude),float(r.Latitude),end-9,end,rad)
   tasks.setdefault(k,[]).append(r.site_code)
 # Validate same-key OR semantics against five separate families before scaling up.
 k=next(k for k,v in tasks.items() if "hero.uk" in v and k[-1]==25)
 combined=query(*k,KEYS)
 parts=[query(*k,[v]) for v in KEYS]
 merged=collections.Counter()
 for x in parts:
  if x["status"]=="OK":merged.update(x["counts"])
 gate=(combined["status"]=="OK" and all(x["status"]=="OK" for x in parts) and combined["total"]==sum(x["total"] for x in parts) and combined["counts"]==dict(merged))
 (out/"pilot.json").write_text(json.dumps(dict(combined=combined,individual=parts,union_exact=gate),indent=2))
 if not gate:
  (out/"receipt.json").write_text(json.dumps(dict(status="STOP_OR_QUERY_REPLAY",pilot_pass=False),indent=2));return
 results={k:combined}
 remaining=[k0 for k0 in tasks if k0!=k]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
  for k0,v in zip(remaining,ex.map(lambda x:query(*x,KEYS),remaining)):
   results[k0]=v
   print(tasks[k0],k0[-1],v["status"],v.get("total"),flush=True)
 rows=[];source=[]
 for k,v in tasks.items():
  r=results[k];source.append(dict(sites=v,lon=k[0],lat=k[1],start=k[2],end=k[3],radius_km=k[4],**r))
  for site in v:
   c=r.get("counts",{});n=sum(c.get(t,0)>=2 for t in COMMON)
   quality=(r["status"]=="OK" and r["total"]>=20 and r["coverage"]>=.95 and n>=5)
   rows.append(dict(site_code=site,radius_km=k[-1],first_year=k[3]+1,start=k[2],end=k[3],status=r["status"],total_records=r.get("total"),facet_coverage=r.get("coverage"),common94_at_least1=sum(c.get(t,0)>=1 for t in COMMON),common94_at_least2=n,quality=quality))
 (out/"facets.json").write_text(json.dumps(source,indent=2))
 x=pd.DataFrame(rows);x.to_csv(out/"support.csv",index=False)
 def cluster(sites,rad):
  pos=s.set_index("site_code");groups=[{a} for a in sites]
  # Connected components of overlapping nominal geodesic radii.
  while True:
   pair=None
   for i in range(len(groups)):
    for j in range(i):
     if any(G.inv(float(pos.loc[a,"Longitude"]),float(pos.loc[a,"Latitude"]),float(pos.loc[b,"Longitude"]),float(pos.loc[b,"Latitude"]))[2]<=2*rad*1000 for a in groups[i] for b in groups[j]):pair=(i,j);break
    if pair:break
   if pair is None:return sorted([sorted(x) for x in groups])
   i,j=pair;groups[j]|=groups.pop(i)
 summ={}
 for rad in [25,50]:
  y=x[x.radius_km.eq(rad)];v=y[y.quality].site_code.tolist();groups=cluster(v,rad);countries=len({a.rsplit(".",1)[1] for a in v})
  summ[str(rad)]=dict(eligible_sites=len(v),eligible_countries=countries,overlap_clusters=groups,n_clusters=len(groups),fit_gate=len(v)>=10 and countries>=3 and len(groups)>=8)
 status=dict(status="SOURCE_COMPLETE" if all(r["status"]=="OK" for r in results.values()) else "SOURCE_PARTIAL",pilot_pass=True,source_sha=SHA,common94=sorted(COMMON),n_unique_queries=len(tasks),n_success=sum(r["status"]=="OK" for r in results.values()),summary=summ,observed_pool_not_occupancy_or_absence=True)
 (out/"receipt.json").write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--archive",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.archive,a.out)

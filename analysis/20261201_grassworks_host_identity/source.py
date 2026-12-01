#!/usr/bin/env python3
import argparse,csv,gzip,hashlib,io,json,pathlib,re,zipfile,collections
import pandas as pd
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def binomial(s):
 s=" ".join(str(s).strip().split())
 return s.casefold() if re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-z-]+",s) else None
def table(b):
 s=b.decode("utf-8-sig");m=re.match(r"\s*/\*.*?\*/\s*\n",s,re.S);assert m
 return pd.read_csv(io.StringIO(s[m.end():]),sep="\t",dtype=str,keep_default_na=False),s[:m.end()]
def main(path,audit,out):
 out.mkdir(parents=True,exist_ok=True)
 raw=path.read_bytes();assert sha(raw)=="f9a7882b90a88c3cd441275df692515654b7ccf72c548e99d55f5b1a76fc599f"
 assert sha(audit.read_bytes())=="d4289738eee7556c93ca060784d0a100af18afb5f5fd6775417a156e18f18a1f"
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  names={pathlib.PurePosixPath(x).name:x for x in z.namelist() if not x.endswith("/")}
  rec=json.loads(z.read(names["receipt.json"]));assert rec["status"]=="SOURCE_COMPLETE"
  for n,r in rec["github"].items():
   b=z.read(names[n]);assert sha(b)==r["sha256"] and gitsha(b)==r["git_blob_sha1"]
  for k,r in rec["pangaea"].items():
   b=z.read(names[k+".tab"]);assert r["status"]=="OK" and sha(b)==r["sha256"]
  plant,meta=table(z.read(names["plant_species.tab"]))
  def df(n):return pd.read_csv(z.open(names[n]),dtype=str,keep_default_na=False)
  env=df("data_site_environment.csv");tr=df("data_butterfly_rl_traits_grassworks.csv");obs=df("data_butterfly_raw.csv")
 assert len(env)==187 and len(plant)==19271
 ids=set(env["id.site"]);assert len(ids)==187
 with gzip.open(audit,"rt",encoding="utf8",newline="") as f:cl=list(csv.DictReader(f))
 assert len(cl)==5589
 rel=collections.defaultdict(set)
 # The original Clarke accepted plant labels include botanical author strings.
 # Reuse the archived strict author/rank parser, not fuzzy matching or synonyms.
 rank=re.compile(r"\b(?:subsp|ssp|var|subvar|forma|nothosubsp|nothovar|agg|sensu|auct|cf|aff)\b|\bs\.\s*l\.\b|\bf\.\s+[a-z][a-z-]+\b",re.I)
 def plant_binomial(s):
  s=" ".join(s.split())
  if "×" in s or rank.search(s):return None
  m=re.match(r"^([A-Z][A-Za-z-]+ [a-z][a-z-]+)(?:\s+(.*))?$",s)
  if not m:return None
  n,author=m.groups()
  if author and re.match(r"^[a-z][a-z-]+(?:\s|$)",author):return None
  return n.casefold()
 forms=collections.defaultdict(set)
 for row in cl:
  p=plant_binomial(row["accepted_plant"])
  assert (p or "")==row["plant_binomial"],row["accepted_plant"]
  if p:forms[p].add(" ".join(row["accepted_plant"].split()))
 filter_qc=collections.Counter()
 for row in cl:
  if int(row["status"])>2 or row["valid_country_present"]!="True":continue
  filter_qc["reliable_evidence_rows"]+=1
  b=binomial(row["accepted_butterfly"]);p=plant_binomial(row["accepted_plant"])
  if not b or not p:
   filter_qc["nonbinomial"]+=1;continue
  if len(forms[p])!=1:
   filter_qc["ambiguous_source_author_forms"]+=1;continue
  filter_qc["strict_eligible_rows"]+=1
  rel[b].add(p)
 assert len(rel)>100 and len(set().union(*rel.values()))>500,"strict catalogue unexpectedly empty"
 allhost=set().union(*rel.values())
 obs=obs[obs["observation"].isin(["May","June","July","August"]) & obs["sub.transect"].isin(["A1","A2","A3","A4"])] if set(["May","June","July","August"])<=set(obs.observation) else obs[obs["observation"].ne("April") & obs["sub.transect"].isin(["A1","A2","A3","A4"])]
 # Only structural label coverage, do not read butterfly.no or cover.
 species=tr[(tr.rang=="SPE") & (tr.family!="Zygaenidae")]
 trnames={binomial(s):s for s in species["butterfly.name"] if binomial(s)}
 rawlabels=set(obs.loc[obs.cf.str.casefold()=="false","butterfly.name"])
 bnames={k:v for k,v in trnames.items() if v in rawlabels}
 overlap=set(bnames)&set(rel)
 localhosts=set().union(*(rel[k] for k in overlap)) if overlap else set()
 schema=[];events=[]
 for c in plant:
  v=plant[c].astype(str).str.strip()
  ev=v.str.replace("-","_",regex=False)
  exact=set(ev)&ids
  if exact:events.append(dict(column=c,matched_sites=len(exact),matched_rows=int(ev.isin(ids).sum()),unique_labels=int(v.nunique())))
  p={binomial(s) for s in set(v)}-{None}
  schema.append(dict(column=c,n_distinct=int(v.nunique()),n_exact_binomials=len(p),catalogue_host_overlap=len(p&allhost),observed_butterfly_host_overlap=len(p&localhosts)))
 # No cover extraction or model until exact source metadata fields reviewed.
 taxcols=[x for x in schema if x["observed_butterfly_host_overlap"]>0]
 taxcols.sort(key=lambda x:-x["observed_butterfly_host_overlap"])
 outrec={"status":"SOURCE_SCHEMA_REVIEW_REQUIRED","plant_rows":len(plant),"sites":len(ids),"source_butterfly_species_labels":len(bnames),"strict_catalogue_butterfly_overlap":len(overlap),"strict_catalogue_host_labels_for_overlap":len(localhosts),"strict_catalogue_global_butterfly_labels":len(rel),"event_field_candidates":events,"plant_field_candidates":taxcols,"all_plant_columns":schema,"butterfly_labels_without_strict_catalogue":sorted(set(bnames)-set(rel)),"catalogue_filter_QA":dict(filter_qc),"plant_author_parser_replayed_all_5589_rows":True,"no_counts_or_cover_used":True,"no_ecological_models":True}
 (out/"receipt.json").write_text(json.dumps(outrec,indent=2,allow_nan=False)+"\n")
 print("HOST_SOURCE_GATE",json.dumps(outrec,allow_nan=False),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",type=pathlib.Path,required=True);p.add_argument("--audit",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.source,a.audit,a.out)

#!/usr/bin/env python3
"""French public trait source inventory and strict original Swiss synonym evidence.
No fuzzy, transitive, or genus inheritance; no ecological effects opened."""
import collections as C,csv,hashlib,io,json,pathlib,re,sys,urllib.parse,urllib.request
import trait_fit as tf
import paired_size as ps
import compensation as cp
import semantics as sem
import numpy as np
DOI="10.15454/GJGIAH"
MD5="e086eb6b112f37fd71b28c4d5bcae46c"
HOSTS={"entrepot.recherche.data.gouv.fr","data.inrae.fr","api.datacite.org"}
def need(x,m):
    if not x:raise ValueError(m)
def get(url,cap):
    u=urllib.parse.urlsplit(url);need(u.scheme=="https" and u.hostname in HOSTS,"official data URL")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"academic trait source audit/1.0","Accept-Encoding":"identity"}),timeout=35) as r:
        b=r.read(cap+1);need(len(b)<=cap,"size cap");return b
def french():
    errors=[]
    for host in ("entrepot.recherche.data.gouv.fr","data.inrae.fr"):
        try:
            url=f"https://{host}/api/datasets/:persistentId/versions/2.0?persistentId=doi%3A10.15454%2FGJGIAH"
            raw=get(url,4*1024**2);j=json.loads(raw)["data"]
            need(j.get("versionNumber")==2 and j.get("versionMinorNumber")==0,"version 2.0 identity")
            need(j.get("versionState")=="RELEASED","released version")
            fs=[x for x in j["files"] if x["dataFile"]["filename"]=="FRENCH_PHYTOPLANKTON_TRAITS.csv"]
            need(len(fs)==1,"exact original CSV")
            f=fs[0];df=f["dataFile"]
            need(not f.get("restricted",False) and not df.get("restricted",False),"public access")
            need(df["checksum"]["type"].upper()=="MD5" and df["checksum"]["value"].lower()==MD5,"published MD5 identity")
            rights=j.get("license") or {}
            terms=j.get("termsOfUse") or ""
            lic=json.dumps(rights,ensure_ascii=True)
            # No assumption from article OA: require public dataset reuse terms.
            if not re.search(r"cc0|cc.by|creativecommons.org/(licenses/by|publicdomain/zero)|etalab|open licence|licence ouverte",lic+" "+terms,re.I):
                d=json.loads(get("https://api.datacite.org/dois/"+DOI,2*1024**2))["data"]["attributes"]
                need(d["doi"].lower()==DOI.lower(),"DOI identity")
                lic=json.dumps(d.get("rightsList",[]),ensure_ascii=True)
                need(re.search(r"cc0|cc.by|creativecommons.org/(licenses/by|publicdomain/zero)|etalab|open licence|licence ouverte",lic,re.I),"reuse license unresolved")
            n=df["filesize"];need(0<n<2*1024**2,"file size cap")
            b=get(f"https://{host}/api/access/datafile/{df['id']}?format=original",n)
            need(len(b)==n and hashlib.md5(b).hexdigest()==MD5,"original data bytes")
            for enc in ("utf-8-sig","cp1252"):
                try:t=b.decode(enc);break
                except UnicodeError:continue
            else:raise ValueError("encoding HOLD")
            rd=csv.DictReader(io.StringIO(t),delimiter=";");rr=list(rd)
            need(len(rd.fieldnames)>40 and len(rd.fieldnames)==len(set(rd.fieldnames)),"literal trait header")
            need(all(None not in r for r in rr),"invalid row widths")
            return {"status":"FRENCH_SOURCE_VERIFIED","doi":DOI,"version":"2.0","host":host,"file_id":df["id"],"bytes":len(b),"md5":MD5,"sha256":hashlib.sha256(b).hexdigest(),"license":lic,"metadata_sha256":hashlib.sha256(raw).hexdigest(),"encoding":enc,"rows":len(rr),"header":rd.fieldnames,"examples":rr[:3],"category_values":{k:sorted({r[k] for r in rr if r[k] is not None})[:30] for k in rd.fieldnames if re.search(r"life.?form|nutrition|troph|toxin|colon|filament|size.?class|phylum|group|class",k,re.I)}}
        except Exception as e:errors.append({"host":host,"type":type(e).__name__,"reason":str(e)[:250]})
    return {"status":"FRENCH_SOURCE_HOLD","errors":errors}
def source_synonyms():
    lookup,receipt=tf.read_traits()
    lakes,phyla,chem,_=ps.native()
    old,rank,base=tf.native_map(lakes,lookup)
    need(sum(v=="species" for v in rank.values())==125 and len(old)==126,"PR252 mapping replay")
    ids=sorted({t for _,taxa,_ in lakes.values() for t in taxa})
    z=sem.retrieve();meta=cp.read(z,*cp.META,sep=";")
    rr={r["id_CH"]:r for r in meta if r["id_CH"] in ids}
    need(len(rr)==len(ids)==551,"native ID replay")
    def binomial(s):
        # No authority removal, fuzzy match, infraspecific collapse, or name inference.
        m=re.fullmatch(r"([A-Z][A-Za-z]+)\s+([a-z][a-z-]+)",s.strip())
        return (tf.norm(m[1]),tf.norm(m[2])) if m and tf.species(*m.groups()) else None
    # Swiss source explicitly labels synonyms; use only direct same-phylum exact species pairs.
    # A name shared by multiple native species concepts is not accepted.
    owners=C.defaultdict(set);names={}
    for t,r in rr.items():
        p=tf.norm(r["phylum"]);direct=binomial((r["genus"]+" "+r["species"]).strip())
        ss=[x.strip() for x in re.split(r"[,;|\n]",r["synonyms"] or "") if x.strip()]
        syn={v for x in ss if (v:=binomial(x))}
        names[t]=(p,direct,syn)
        if direct:
            for v in syn|{direct}:owners[(p,*v)].add(direct)
    mp=dict(old);rk=dict(rank);st=C.Counter();links=[];unmatched=[]
    for t,(p,direct,syn) in sorted(names.items()):
        r=rr[t]
        if t in old:continue
        if not tf.blank(r["size"]) or direct is None:st["native_qualification_hold"]+=1;continue
        cand=[(p,*v) for v in sorted(syn) if (p,*v) in lookup and len(owners[p,*v])==1 and direct in owners[p,*v]]
        if len(cand)==1:
            k=cand[0];mp[t]=lookup[k];rk[t]="species"
            links.append({"native_id":t,"native_name":" ".join(direct),"reference_name":" ".join(k[1:]),"evidence":"original Swiss synonyms column; direct literal same-phylum link"})
            st["source_synonym_added"]+=1
        elif len(cand)>1:st["multiple_reference_candidates_hold"]+=1
        else:st["no_unambiguous_author_synonym"]+=1
        if t not in mp:
            unmatched.append({"id":t,"name":" ".join(direct),"phylum":p,"source_literal_synonyms":[" ".join(v) for v in sorted(syn)]})
    by={}
    for l,(monthly,taxa,ph) in sorted(lakes.items()):
        a=np.array([t in old and rank[t]=="species" for t in taxa]);b=np.array([t in mp and rk[t]=="species" for t in taxa])
        need(np.all(~a|b),"prior roster removed")
        before=[];after=[];q=[]
        for m,x in monthly.items():
            c=x[:,a].sum(1)/x.sum(1);d=x[:,b].sum(1)/x.sum(1)
            before.append(c);after.append(d)
            if min(d)>=.7:q.append(m)
        qs=set(q);pairs=[m for m in q if m-12 in qs]
        by[l]={"old_labels":int(a.sum()),"new_labels":int(b.sum()),"median_old_count_volume":np.median(before,axis=0).tolist(),"median_new_count_volume":np.median(after,axis=0).tolist(),"eligible_months":len(q),"annual_pairs":len(pairs),"chemistry_pairs":sum((l,m) in chem and (l,m-12) in chem for m in pairs),"years":len({m//12 for m in pairs})}
    return {"old_species":125,"new_species":sum(v=="species" for v in rk.values()),"disposition":dict(st),"source_synonym_links":links,"by_lake":by,"unmatched_species":unmatched,"note":"Author-recorded synonym evidence only, not current accepted-name authority. No trait effects fitted."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    fr=french()
    try:syn=source_synonyms()
    except Exception as e:
        import traceback;traceback.print_exc()
        syn={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    j={"status":"AUDIT_COMPLETE","french":fr,"swiss_synonyms":syn,"model_fitted":False}
    (o/"harmonization.json").write_text(json.dumps(j,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    print("HARMONIZATION",json.dumps(j,ensure_ascii=True,allow_nan=False),flush=True)

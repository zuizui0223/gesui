"""Family dispersion of post-assignment eclosion days. Pass source.zip and output directory."""
import csv, io, hashlib, zipfile, sys
from pathlib import Path
from datetime import datetime
import numpy as np

src,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(src.read_bytes()).hexdigest()=='d871ff0aa2092ca205665c0254aa61bb047a3da8cf53819bb96ed9f44f25eb2a'
raw=zipfile.ZipFile(src).read('1_Butterfly_Species_performance.csv')
rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
families=sorted({int(r['Family']) for r in rows})
assert len(families)==23 and len(rows)==660
days=np.arange(60)
doses=['Low N','Medium N','High N']
den=np.zeros((2,3,23))
flags=np.zeros_like(den,bool)
events={}
calendar={}
def date(s):
    return datetime.strptime(s,'%m/%d/%Y')
for r in rows:
    key=['18','25'].index(r['Plant.temperature']),doses.index(r['Plant.nitrogen']),families.index(int(r['Family']))
    den[key]+=1
    if r['Day.of.adult.eclosion']=='NA':
        continue
    t=(date(r['Day.of.adult.eclosion'])-date(r['Day.of.allocation.to.treatment'])).days
    assert t==int(r['Pupal.time'])+int(r['Larval.time']) and t in days
    m=float(r['Adult.mass_mg']) if r['Adult.mass_mg']!='NA' else np.nan
    flags[key] |= not np.isfinite(m) or float(r['Ab.fresh.mass_mg'])+float(r['Th.fresh.mass_mg'])>m+.150000001
    calendar.setdefault(key,[]).append(date(r['Day.of.adult.eclosion']).toordinal())
    events.setdefault(key,[]).append((t,m,r['Sexes']))
assert len(events)==138 and sum(map(len,events.values()))==521
table=[['group','contrast','panel','families','endpoint','family_ids','low_arm','high_arm','delta','lo','hi','loo_min','loo_max']]
def weights(n):
    return np.vstack([np.ones(n),np.random.default_rng(20261218).multinomial(n,np.ones(n)/n,4999),1-np.eye(n)])
def summarize(panel,ids,a,b):
    for name,x in a.items():
        z=b[name]-x
        lo,hi=np.quantile(z[1:5000],[.025,.975])
        table.append([['18','25'][g],['medium-low','high-medium'][d],panel,len(ids),name,
                      ' '.join(str(families[i]) for i in ids),
                      *[f'{v:.6f}' for v in (x[0],b[name][0],z[0],lo,hi,z[5000:].min(),z[5000:].max())]])

def components(j,ids,mass):
    hist=np.zeros((len(ids),60))
    for h,i in enumerate(ids):
        for t,m,s in events[g,j,i]:
            hist[h,t]+=(m if mass else 1)/den[g,j,i]
    q=hist.sum(1)
    F=hist.cumsum(1)/q[:,None]
    mu=hist@days/q
    w=weights(len(ids))*q
    w/=w.sum(1,keepdims=True)
    mix=w@F
    total=2*(mix*(1-mix)).sum(1)
    within=w@(2*(F*(1-F)).sum(1))
    between=2*((w@(F**2).sum(1))-(mix**2).sum(1))
    assert np.max(abs(total-within-between))<1e-9
    var=w@(hist@(days**2)/q-mu**2)
    centers=w@(mu**2)-(w@mu)**2
    assert np.allclose(var+centers,w@(hist@(days**2)/q)-(w@mu)**2)
    return dict(total_gap=total,within_gap=within,between_cdf=between,
                within_var=var,between_mean_var=centers,between_mean_sd=np.sqrt(np.maximum(0,centers)))

def by_sex(j,i,kind):
    cell=events[g,j,i]
    return [abs(t-u) for h,(t,_,s) in enumerate(cell) for u,_,r in cell[:h]
            if ''.join(sorted((s,r)))==kind]

def pairs(j,i,same):
    cell=events[g,j,i]
    return [abs(t-u) for h,(t,_,s) in enumerate(cell) for u,_,r in cell[:h]
            if not same or (s==r and s in ('F','M'))]

for g,d in np.ndindex(2,2):
    latest=max((t,i) for i in range(23) for t,_,_ in events[g,d,i])[1]
    for label,ids in [('all',list(range(23))),('omit_latest_family',[i for i in range(23) if i!=latest]),
                      ('screen',np.where(~flags[g,d:d+2].any(0))[0].tolist()),
                      ('common16',np.where(~flags.any((0,1)))[0].tolist())]:
        for mass in ([False,True] if label in ('screen','common16') else [False]):
            summarize(label+('_mass' if mass else '_count'),ids,
                      *[components(j,ids,mass) for j in (d,d+1)])
        def calendar_metrics(j,eligible):
            def gap(i):
                times=calendar[g,j,i]
                return np.mean([abs(t-u) for h,t in enumerate(times) for u in times[:h]])
            observed=w@np.array([gap(i) for i in eligible])
            duration=w@np.array([np.mean(pairs(j,i,False)) for i in eligible])
            return dict(calendar_gap=observed,calendar_minus_duration_gap=observed-duration)
        for same in (False,True):
            eligible=[i for i in ids if all(pairs(j,i,same) for j in (d,d+1))]
            w=weights(len(eligible))
            w/=w.sum(1,keepdims=True)
            if not same:
                summarize(label+"_calendar",eligible,*[calendar_metrics(j,eligible) for j in (d,d+1)])
            summarize(label+('_same_sex' if same else '_siblings'),eligible,
                      *[dict(distinct_gap=w@np.array([np.mean(pairs(j,i,same)) for i in eligible])) for j in (d,d+1)])
    # Hold sex-pair types fixed inside each family across both doses.
    for mode,types in [('same',['FF','MM']),('mixed',['FM']),('fixed',['FF','MM','FM'])]:
        common={i:[t for t in types if all(by_sex(j,i,t) for j in (d,d+1))] for i in range(23)}
        ids=[i for i in common if common[i]]
        w=weights(len(ids))
        w/=w.sum(1,keepdims=True)
        def paired(j):
            return dict(fixed_gap=w@np.array([np.mean([np.mean(by_sex(j,i,t)) for t in common[i]]) for i in ids]),
                        unrestricted_gap=w@np.array([np.mean(pairs(j,i,False)) for i in ids]))
        summarize('matched_'+mode,ids,paired(d),paired(d+1))
        if mode=='mixed':
            def sexlag(j):
                def mean_time(i,s):
                    return np.mean([t for t,_,sex in events[g,j,i] if sex==s])
                return dict(female_minus_male=w@np.array([mean_time(i,'F')-mean_time(i,'M') for i in ids]))
            summarize('matched_mixed',ids,sexlag(d),sexlag(d+1))
with (out/'families.csv').open('w',newline='') as f:
    csv.writer(f,lineterminator='\n').writerows(table)

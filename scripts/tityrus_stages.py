"""Stage dispersion, matched maternal families and observed attrition."""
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
def date(s):
    return datetime.strptime(s,'%m/%d/%Y').toordinal()

from itertools import product
rng=np.random.default_rng(20261218)
table=[['group','contrast','panel','stage','metric','ids','families','n_a','n_b','a','b','change','lo','hi','p']]
def block(g,d):
    data={i:[] for i in families}
    for r in rows:
        if r['Plant.temperature']!=g or r['Plant.nitrogen']!=d+' N':
            continue
        lar,pup=[float(r[k]) if r[k]!='NA' else np.nan for k in ('Larval.time','Pupal.time')]
        start=date(r['Day.of.allocation.to.treatment'])-737560
        fate=[int(r[k]!='NA') for k in ['Day.of.larval.death','Day.of.diapause','Day.of.pupal.death','Day.of.adult.eclosion']]
        assert sum(fate)==1 and np.isfinite(lar)==bool(sum(fate[2:]))
        if fate[3]:
            assert start+lar+pup==date(r['Day.of.adult.eclosion'])-737560
        else:
            assert r['Sexes']=='NA'
        data[int(r['Family'])].append([lar,pup,lar+pup,start+lar+pup,start,*fate,int(r['Sexes']=='F'),int(r['Sexes']=='M')])
    assert sum(map(len,data.values()))==110
    return {i:np.array(a) for i,a in data.items()}

def report(panel,stage,metric,ids,counts,a,b,stat=np.mean):
    n=len(ids)
    x,y=stat(a),stat(b)
    w=rng.integers(0,n,(4999,n))
    lo,hi=np.quantile(stat(b[w],axis=1)-stat(a[w],axis=1),[.025,.975])
    p=np.nan
    if n<=16:
        flip=np.array(list(product([False,True],repeat=n)))
        dif=stat(np.where(flip,a,b),axis=1)-stat(np.where(flip,b,a),axis=1)
        p=np.mean(abs(dif)>=abs(y-x)-1e-9)
    if n>16:
        flip=rng.integers(2,size=(19999,n),dtype=np.int8)
        dif=stat(np.where(flip,a,b),axis=1)-stat(np.where(flip,b,a),axis=1)
        p=(1+np.sum(abs(dif)>=abs(y-x)-1e-9))/20000
    table.append([g,contrast,panel,stage,metric,' '.join(map(str,ids)),n,*counts,x,y,y-x,lo,hi,p])
def raw(panel,stage,metric,ids,counts,x,y,p=np.nan):
    table.append([g,contrast,panel,stage,metric,' '.join(map(str,ids)),len(ids),*counts,x,y,y-x,np.nan,np.nan,p])

for g in ('18','25'):
    for da,db in [('Low','Medium'),('Medium','High')]:
        contrast=(db+'-'+da).lower()
        arms=[block(g,d) for d in (da,db)]
        for j,label in enumerate(['larval_death','diapause','pupal_death','adult','female'],5):
            report('assigned',label,'percent',families,[110,110],*[np.array([100*a[i][:,j].sum()*23/110 for i in families]) for a in arms])
        for panel,select in [('female',lambda v:v[:,9]==1),('no48',lambda v:v[:,9]==1),
                             ('pupated_no48',lambda v:np.isfinite(v[:,0])),('male',lambda v:v[:,10]==1),('all_pupated',lambda v:np.isfinite(v[:,0])),('all_adults',lambda v:v[:,8]==1)]:
            groups=[{i:v[select(v)] for i,v in a.items() if panel not in ('no48','pupated_no48') or i!=48} for a in arms]
            full=[np.vstack(list(a.values())) for a in groups]
            for j,stage in enumerate(['larva','pupa','development','calendar','allocation']):
                if panel in ('all_pupated','pupated_no48') and j!=0:
                    continue
                if panel in ('all_adults','male') and j>1:
                    continue
                raw(panel,stage,'sd',[i for i in groups[0] if any(len(a[i]) for a in groups)],list(map(len,full)),*[v[:,j].std() for v in full])
                if panel=='no48':
                    continue
                for minimum in (1,2):
                    ids=[i for i in groups[0] if min(len(a[i]) for a in groups)>=minimum]
                    counts=[sum(len(a[i]) for i in ids) for a in groups]
                    means=[np.array([a[i][:,j].mean() for i in ids]) for a in groups]
                    report(panel,stage,'between_sd'+str(minimum),ids,counts,*means,stat=np.std)
                    if minimum==2:
                        variances=[np.array([a[i][:,j].var(ddof=1) for i in ids]) for a in groups]
                        report(panel,stage,'within_var',ids,counts,*variances)
                        gaps=[np.array([abs(np.subtract.outer(a[i][:,j],a[i][:,j])).sum()/(len(a[i])*(len(a[i])-1)) for i in ids]) for a in groups]
                        report(panel,stage,'within_gap',ids,counts,*gaps)
                        corrected=[m.var(ddof=1)-np.mean([v0/len(a[i]) for i,v0 in zip(ids,v)]) for m,v,a in zip(means,variances,groups)]
                        raw(panel,stage,'between_corrected_var',ids,counts,*corrected)
            if panel in ('female','no48'):
                for j,label in [(2,'development'),(3,'calendar')]:
                    for k,component in enumerate(['larval_var','pupal_var','twice_cov','start_and_cov']):
                        def part(v):
                            l,p=v[:,:2].T
                            return [l.var(),p.var(),2*np.mean((l-l.mean())*(p-p.mean())),v[:,j].var()-(l+p).var()][k]
                        raw(panel,label,component,[i for i in groups[0] if any(len(a[i]) for a in groups)],list(map(len,full)),*map(part,full))
        # Keep the same sex strata in both arms and average within mother first.
        by_id={}
        for i in families:
            strata=[s for s in [9,10] if all(a[i][:,s].sum()>=2 for a in arms)]
            if strata:
                by_id[i]=strata
        for j,stage in enumerate(['larva','pupa','development','calendar']):
            def gap(z):
                return abs(np.subtract.outer(z,z)).sum()/(len(z)*(len(z)-1))
            vals=[np.array([np.mean([gap(a[i][a[i][:,s]==1,j]) for s in ss]) for i,ss in by_id.items()]) for a in arms]
            counts=[int(sum(a[i][:,s].sum() for i,ss in by_id.items() for s in ss)) for a in arms]
            report('sex_matched',stage,'within_gap',list(by_id),counts,*vals)
        # Use the unused third dose as an independent proxy for slow families.
        proxy=block(g, next(d for d in ['Low','Medium','High'] if d not in (da,db)))
        ids=[i for i,v in proxy.items() if np.isfinite(v[:,0]).any()]
        for js,label in [([5],'death'),([5,6],'death_or_diapause')]:
            xy=np.array([[np.nanmean(proxy[i][:,0]),*[100*a[i][:,js].sum()/len(a[i]) for a in arms]] for i in ids])
            def slope(x):
                z=x[:,0]-x[:,0].mean()
                return z@x[:,1:]/(z@z)
            slopes=slope(xy)
            bs=np.array([slope(xy[rng.integers(len(ids),size=len(ids))]) for _ in range(4999)])
            diff=slopes[1]-slopes[0]
            table.append([g,contrast,'third_dose',label,'pp_per_day',' '.join(map(str,ids)),len(ids),
                          *[sum(len(a[i]) for i in ids) for a in arms],*slopes,diff,
                          *np.quantile(bs[:,1]-bs[:,0],[.025,.975]),np.nan])
        # Retain the family-specific number of pupal deaths and shuffle within mother.
        nulls=[]
        obs=[]
        for d,a in zip([da,db],arms):
            diff=0
            null=np.zeros(1)
            from itertools import combinations
            for v in a.values():
                v=v[np.isfinite(v[:,0])]
                deaths=int(v[:,7].sum())
                if deaths:
                    z=v[:,0]-v[:,0].mean()
                    diff+=z[v[:,7]==1].sum()
                    null=np.add.outer(null,[sum(t) for t in combinations(z,deaths)]).ravel()
            n=sum(v[:,7].sum() for v in a.values())
            nulls.append(null/n)
            obs.append(diff/n)
            raw(d,'pupal_death','larval_delay_vs_family',families,[110,int(n)],0,diff/n,np.mean(abs(null)>=abs(diff)-1e-9))
        raw('pupal_selection','pupal_death','delay_contrast',families,[int(sum(v[:,7].sum() for v in a.values())) for a in arms],
            *obs,np.mean(abs(np.subtract.outer(*nulls))>=abs(obs[1]-obs[0])-1e-9))
with (out/'stages.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in table:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

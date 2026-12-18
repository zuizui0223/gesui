"""Calendar gaps between observed female and male eclosions."""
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
obs={}
for r in rows:
    if r['Day.of.adult.eclosion']=='NA':
        continue
    if r['Sexes'] not in ('F','M'):
        assert r['Sample']=='475'
        continue
    key=r['Plant.temperature'],r['Plant.nitrogen'],r['Sexes'],int(r['Family'])
    t=date(r['Day.of.adult.eclosion'])
    start=date(r['Day.of.allocation.to.treatment'])
    assert t-start==int(r['Larval.time'])+int(r['Pupal.time'])
    obs.setdefault(key,[]).append((t,start))
assert sum(map(len,obs.values()))==520
doses=['Low N','Medium N','High N']
labels=['lag','start_lag','duration_lag','abs_gap','same_day_pp','within1_pp','within3_pp','within7_pp']
def measure(f,m):
    dt,ds=(np.array(f)[:,None,:]-np.array(m)[None,:,:]).reshape(-1,2).T
    return [dt.mean(),ds.mean(),(dt-ds).mean(),abs(dt).mean(),
            *[100*(abs(dt)<=k).mean() for k in (0,1,3,7)]]

table=[['group','contrast','panel','families','metric','family_ids','lower','higher','change','lo','hi','loo_min','loo_max','lower_blocks','higher_blocks']]
for g in ['18','25']:
    for d in (0,1):
        pair=doses[d:d+2]
        both=[i for i in families if all((g,a,s,i) in obs for a in pair for s in 'FM')]
        for panel in ['same','cross_same_panel','cross_paired','cross_all']:
            blocks=[]
            for a in pair:
                b={}
                for i in families:
                    for j in families:
                        if (i==j)!=(panel=='same'):
                            continue
                        if panel=='cross_same_panel' and (i not in both or j not in both):
                            continue
                        f,m=obs.get((g,a,'F',i)),obs.get((g,a,'M',j))
                        if f and m:
                            b[i,j]=measure(f,m)
                blocks.append(b)
            if panel!='cross_all':
                common=blocks[0].keys() & blocks[1].keys()
                blocks=[{k:b[k] for k in sorted(common)} for b in blocks]
            ids=sorted({i for b in blocks for k in b for i in k})
            n=len(ids)
            w=np.vstack([np.ones(n),np.random.default_rng(20261218).multinomial(n,np.ones(n)/n,4999),1-np.eye(n)])
            def aggregate(b):
                i,j=np.array([[ids.index(i),ids.index(j)] for i,j in b]).T
                weight=w[:,i] if panel=='same' else w[:,i]*w[:,j]
                assert np.all(weight.sum(1)>0)
                values=weight@np.array(list(b.values()))/weight.sum(1,keepdims=True)
                assert np.allclose(values[:,0],values[:,1]+values[:,2])
                return values
            x,y=map(aggregate,blocks)
            if panel=='same':
                expected={('18',0):-1.660714,('25',0):-3.425,('18',1):-.572222,('25',1):-.198718}
                assert abs(y[0,2]-x[0,2]-expected[g,d])<1e-6
                same_lag=(y-x)[:,0]
            if panel=='cross_same_panel':
                assert ids==both and len(blocks[0])==n*(n-1)
                assert abs((y-x)[0,0]-same_lag[0])<1e-10
            for name,l,h in zip(labels,x.T,y.T):
                delta=h-l
                lo,hi=np.quantile(delta[1:5000],[.025,.975])
                table.append([g,['medium-low','high-medium'][d],panel,n,name,' '.join(map(str,ids)),
                              *[f'{v:.6f}' for v in (l[0],h[0],delta[0],lo,hi,delta[5000:].min(),delta[5000:].max())],
                              *map(len,blocks)])
with (out/'sex_calendar.csv').open('w',newline='') as f:
    csv.writer(f,lineterminator='\n').writerows(table)

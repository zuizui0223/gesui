"""Larval timing tails, competing outcomes, and within-mother mass contrasts."""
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

table=[['group','contrast','panel','endpoint','metric','families','n0','n1','a','b','difference','lo','hi']]
def output(endpoint,metric,x,y):
    d=y-x
    table.append([g,contrast,panel,endpoint,metric,n,*counts,x[0],y[0],d[0],*np.quantile(d[1:],[.025,.975])])
def draws(n):
    return np.vstack([np.ones(n),np.random.default_rng(20261218).multinomial(n,np.ones(n)/n,4999)])
def data(d):
    a=[r for r in rows if r['Plant.temperature']==g and r['Plant.nitrogen']==d+' N']
    assert len(a)==110
    b={}
    for i in families:
        v=[]
        for r in a:
            if int(r['Family'])!=i:
                continue
            if r['Larval.time']!='NA':
                t,m,s=[float(r[k]) for k in ('Larval.time','pupal.mass_mg','Growth.rate')]
                assert abs(s-np.log(m)/t)<.0001
                assert date(r['Day.of.pupation'])-date(r['Day.of.allocation.to.treatment'])==t
                v.append([t,m,s,0,0,{"NA":0,"M":1,"F":2}[r["Sexes"]]])
            else:
                death=int(r['Day.of.larval.death']!='NA')
                assert death+int(r['Day.of.diapause']!='NA')==1
                v.append([999,np.nan,np.nan,death,1-death,0])
        b[i]=np.array(v)
    return b

def qfit(pair,w):
    # Profile mother intercepts. Piecewise linear loss has integer breakpoints.
    grid=np.arange(-60,61)
    estimates=[]
    for q in [.1,.25,.5,.75,.9]:
        losses=[]
        for x,y in zip(*pair):
            z=np.hstack((np.broadcast_to(x[:,0],(len(grid),len(x))),y[:,0]-grid[:,None]))
            r=z-np.quantile(z,q,axis=1,method='inverted_cdf')[:,None]
            losses.append(np.maximum(q*r,(q-1)*r).sum(1))
        cost=w@np.array(losses)
        mask=cost<=cost.min(1)[:,None]+1e-8
        beta=(grid[mask.argmax(1)]+grid[::-1][mask[:,::-1].argmax(1)])/2
        estimates.append(beta)
        output('family_qr','q'+str(int(q*100)),np.zeros(len(w)),beta)
    output('family_qr','q90_minus_q10_effect',estimates[0],estimates[-1])

for g in ['18','25']:
    for da,db in [('Low','Medium'),('Medium','High')]:
        contrast=(db+'-'+da).lower()
        arms=[data(da),data(db)]
        for panel in ['assigned','pupated','without48','replicated']:
            ids=[i for i in families if not (panel=='without48' and i==48)
                 and (panel!='replicated' or min(sum(a[i][:,0]<999) for a in arms)>=2)]
            n=len(ids)
            w=draws(n)
            pair=[[a[i] if panel=='assigned' else a[i][a[i][:,0]<999] for i in ids] for a in arms]
            counts=[sum(map(len,b)) for b in pair]
            if panel=='replicated':
                for j,label in enumerate(['days','mass_mg','growth']):
                    def gap(t):
                        return abs(np.subtract.outer(t,t)).sum()/(len(t)*(len(t)-1))
                    for metric,fun in [('mean',np.mean),('gap',gap),('relative_gap',lambda t:gap(t)/t.mean())]:
                        output(label,metric,*[w@np.array([fun(v[:,j]) for v in b])/n for b in pair])
                def joint(a):
                    return np.array([gap(v[:,1])/v[:,1].mean()-gap(v[:,0])/v[:,0].mean() for v in a])
                output('mass_minus_days','relative_gap',*[w@joint(a)/n for a in pair])
                panel='sex_matched'
                strata=[[s for s in (1,2) if all(sum(a[i][:,5]==s)>=2 for a in arms)] for i in ids]
                keep=[(i,ss) for i,ss in zip(ids,strata) if ss]
                n=len(keep)
                w=draws(n)
                counts=[sum(sum(a[i][:,5]==s) for i,ss in keep for s in ss) for a in arms]
                for j,label in enumerate(['days','mass_mg','growth']):
                    for key,fun in [('gap',gap),('relative_gap',lambda t:gap(t)/t.mean())]:
                        output(label,key,*[w@np.array([np.mean([fun(a[i][a[i][:,5]==s,j]) for s in ss]) for i,ss in keep])/n for a in arms])
                continue
            if panel=='pupated':
                # Random maternal intercept ML. Profile residual scale over a variance ratio grid.
                for j,label in enumerate(['days','mass_mg']):
                    groups=[]
                    for x,y in zip(*pair):
                        z=np.r_[x[:,j],y[:,j]]
                        design=np.column_stack((np.ones(len(z)),np.r_[np.zeros(len(x)),np.ones(len(y))],z))
                        groups.append((len(z),design.T@design,np.outer(design.sum(0),design.sum(0))))
                    def cross(r):
                        return np.array([v-r/(1+r*k)*u for k,v,u in groups])
                    def score(r):
                        c=cross(r).sum(0)
                        rss=c[2,2]-c[2,:2]@np.linalg.solve(c[:2,:2],c[:2,2])
                        return sum(counts)*np.log(rss/sum(counts))+sum(np.log1p(k*r) for k,v,u in groups)
                    ratio=min(np.r_[0,np.logspace(-5,3,321)],key=score)
                    c=(w@cross(ratio).reshape(n,9)).reshape(-1,3,3)
                    coef=np.linalg.solve(c[:,:2,:2],c[:,:2,2:])[:,:,0]
                    output(label,'random_intercept_mean',coef[:,0],coef.sum(1))
            if panel!='assigned':
                qfit(pair,w)
            values=[]
            for b in pair:
                den=w@np.array(list(map(len,b)))
                cdf=w@np.array([np.bincount(v[v[:,0]<999,0].astype(int),minlength=61).cumsum() for v in b])/den[:,None]
                val={}
                if panel=='assigned':
                    for day in [14,16,18,20,21,24,28,35,60]:
                        val['by_day_'+str(day)]=100*cdf[:,day]
                    for j,key in [(3,'death'),(4,'diapause')]:
                        val[key]=100*(w@np.array([v[:,j].sum() for v in b]))/den
                    assert np.allclose(val['death']+val['diapause']+val['by_day_60'],100)
                    val['after21']=val['by_day_60']-val['by_day_21']
                else:
                    for q in [10,25,50,75,90]:
                        val['q'+str(q)]=(cdf>=q/100-1e-12).argmax(1)
                    val['spread']=val['q90']-val['q10']
                    val['upper']=val['q90']-val['q50']
                    val['lower']=val['q50']-val['q10']
                values.append(val)
            for key in values[0]:
                output('percent' if panel=='assigned' else 'days',key,values[0][key],values[1][key])
with (out/'tails.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in table:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

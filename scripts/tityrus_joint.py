"""Joint time-size dispersion and calendar-weighted female mass."""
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

from math import comb

def arm(g,d):
    r=[x for x in rows if x['Plant.temperature']==g and x['Plant.nitrogen']==d+' N']
    assert len(r)==110
    def num(x,k):
        return float(x[k]) if x[k]!='NA' else np.nan
    return np.array([[int(x['Family']),{'F':1,'M':2,'NA':0}[x['Sexes']],
        date(x['Day.of.adult.eclosion']) if x['Day.of.adult.eclosion']!='NA' else 0,
        *[num(x,k) for k in ['Larval.time','pupal.mass_mg','Adult.mass_mg','Ab.fresh.mass_mg','Ab.dry.mass_mg','Th.fresh.mass_mg']]] for x in r])

def bivar(cells,panel):
    pieces=[]
    for i in families:
        if panel=='no48' and i==48:
            continue
        if panel=='same_ids':
            if not any(all(sum((a[:,0]==i)&(a[:,1]==s))>=2 for a in cells) for s in [1,2]):
                continue
        blocks=[]
        for sex in ([1,2] if panel=='same_sex' else [0]):
            sub=[a[(a[:,0]==i)&np.isfinite(a[:,3])&((a[:,1]==sex) if sex else True),3:5] for a in cells]
            if min(map(len,sub))<2:
                continue
            def summary(x):
                z=np.log(x)
                v=np.cov(z.T)
                gap=np.abs(x[:,None]-x).sum((0,1))/(len(x)*(len(x)-1))
                return [v[0,0],v[1,1],v[0,1],*gap,*(gap/x.mean(0))]
            blocks.append([summary(x) for x in sub])
        if blocks:
            pieces.append(np.mean(blocks,axis=0))
    v=np.mean(pieces,axis=0).T
    return dict(log_day_var=v[0],log_mass_var=v[1],log_cov=v[2],corr=v[2]/np.sqrt(v[0]*v[1]),
                slope=v[2]/v[0],day_gap=v[3],mass_gap=v[4],relative_divergence=100*(v[6]-v[5]),
                log_variance_ratio=np.log(v[1]/v[0]),mothers=np.full(len(cells),len(pieces)))

def female(a,clean=False):
    f=a[a[:,1]==1]
    m=a[a[:,1]==2]
    if clean:
        f=f[f[:,6]+f[:,8]<=f[:,5]+.1500001]
    assert np.isfinite(f[:,3:7]).all()
    k=((f[:,0,None]!=m[:,0])&(abs(f[:,2,None]-m[:,2])<=3)).sum(1)
    p=np.array([1-comb(len(a)-1-i,5)/comb(len(a)-1,5) for i in k])
    out=dict(n=len(f),overlap=100*p.mean())
    for col,name in enumerate(['pupa','adult','abdomen','dry'],4):
        ok=np.isfinite(f[:,col])
        y=f[ok,col]
        out[name]=y.mean()
        out[name+'_covered']=np.average(y,weights=p[ok])
        out[name+'_sorting']=out[name+'_covered']-out[name]
        out[name+'_per_assigned']=np.dot(y,p[ok])/len(a)
        if col==7:
            for which,fun in [('min',min),('max',max)]:
                filled=np.where(ok,f[:,col],fun(y))
                out['dry_assigned_'+which]=np.dot(filled,p)/len(a)
        if col>4:
            x=f[ok,4]
            h=f[ok,0]
            def center(v):
                return v-np.array([v[h==i].mean() for i in h])
            xx,yy=center(x),center(y)
            out[name+'_slope']=xx@yy/(xx@xx)
            out[name+'_fraction']=100*np.mean(y/x)
    return out

tab=[['contrast','panel','group','metric','unit','deletions','a','b','delta','lo','hi','loo_min','loo_max']]
for d0,d1 in [('Low','Medium'),('Medium','High')]:
    arms=[arm(g,d) for g in ['18','25'] for d in [d0,d1]]
    for panel in ['matched','no48','same_ids','same_sex','female','clean']:
        runs=[]
        for drop in [None]+families:
            cells=[a[a[:,0]!=drop] for a in arms]
            if panel in ['female','clean']:
                info=[female(a,panel=='clean') for a in cells]
                runs.append({key:np.array([q[key] for q in info]) for key in info[0]})
            else:
                runs.append(bivar(cells,panel))
        for key in runs[0]:
            z=np.array([v[key] for v in runs])
            unit='index'
            if key in ['mothers','n']: unit='count'
            elif key in ['overlap','relative_divergence'] or key.endswith('fraction'): unit='percent'
            elif key=='day_gap': unit='days'
            elif key=='mass_gap' or (panel in ['female','clean'] and not key.endswith('slope')): unit='mg'
            for label,x,y in [('18',z[:,0],z[:,1]),('25',z[:,2],z[:,3]),
                              ('18-minus-25',z[:,3]-z[:,2],z[:,1]-z[:,0])]:
                delta=y-x
                u=delta[1:]
                h=2.073873*np.sqrt(22/23*((u-u.mean())**2).sum())
                if unit=='count':
                    h=np.nan
                tab.append([(d1+'-'+d0).lower(),panel,label,key,unit,len(u),x[0],y[0],delta[0],
                            delta[0]-h,delta[0]+h,min(u),max(u)])
with (out/'joint.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in tab:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

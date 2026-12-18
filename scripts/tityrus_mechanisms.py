"""Partition female temporal coverage by switching observed distribution features."""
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

from itertools import permutations

def profile(group,dose,drop):
    a=[r for r in rows if r['Plant.temperature']==group and r['Plant.nitrogen']==dose+' N'
       and int(r['Family'])!=drop]
    def sex(s):
        b=[r for r in a if r['Sexes']==s and r['Day.of.adult.eclosion']!='NA']
        t=np.array([date(r['Day.of.adult.eclosion']) for r in b],float)
        t-=730000
        return t,np.array([int(r['Family']) for r in b])
    f,i=sex('F')
    m,j=sex('M')
    ok=i[:,None]!=j
    return (f.mean()-m.mean(),f.std(),m.std(),(f-f.mean())/f.std(),
            (m-m.mean())/m.std(),ok,len(a)-1)

windows=[(4,4),(1,4),(1,7),(2,7),(4,7),(7,4),(7,2),(7,7)]
settings=[(a,b,'phase') for a,b in windows]+[(4,4,'nearest')]
def calculate(pair):
    res=[]
    for mask in range(16):
        gap,fs,ms=[pair[(mask>>j)&1][j] for j in range(3)]
        f,m,ok,n=pair[mask>>3][3:]
        diff=np.round(gap+fs*f[:,None]-ms*m,9)
        # Same fractional shift for all signed gaps within a scenario.
        q=np.arange(21)/21+0.5/21
        possible=ok.sum(1)
        outvals=[]
        for a,b,method in settings:
            phase=q if method=='phase' else np.array([.5])
            # rounded female minus male must lie in [1-a,b-1]
            good=((diff[None]+phase[:,None,None]>=1-a)&
                  (diff[None]+phase[:,None,None]<b)&ok).sum(2)
            p=1-np.prod([(n-good-h)/(n-h) for h in range(5)],axis=0)
            p2=1-(possible-good)*(possible-good-1)/(possible*(possible-1))
            outvals.append([100*p.mean(),100*p2.mean()])
        res.append(outvals)
    v=np.array(res)
    parts=np.zeros((4,*v.shape[1:]))
    for order in permutations(range(4)):
        k=0
        for j in order:
            nxt=k | (1<<j)
            parts[j]+=(v[nxt]-v[k])/24
            k=nxt
    assert np.allclose(parts.sum(0),v[-1]-v[0])
    assert np.allclose(v[[0,15],0],v[[0,15],-1])
    return np.array([v[0],v[-1],v[-1]-v[0],*parts,parts[1]+parts[2]])

table=[['group','contrast','female_days','male_days','method','measure','low','high','delta','lo','hi',
        'lag_part','female_sd_part','male_sd_part','remaining','sd_total','sd_lo','sd_hi','lag_lo','lag_hi',
        'lag_a','lag_b','fs_a','fs_b','ms_a','ms_b','without48_delta','without48_lag','without48_sd','loo_delta_min','loo_delta_max','loo_lag_min','loo_lag_max','loo_sd_min','loo_sd_max']]
for group in ['18','25']:
    for da,db in [('Low','Medium'),('Medium','High')]:
        trials=[]
        for drop in [None]+families:
            pair=[profile(group,d,drop) for d in [da,db]]
            if drop is None:
                stats=[v[j] for j in range(3) for v in pair]
            trials.append(calculate(pair))
        vals=np.array(trials)
        for j,setting in enumerate(settings):
            for k,measure in enumerate(['six','two_males']):
                x=vals[:,:,j,k]
                def ci(col):
                    z=x[1:,col]
                    h=2.073873*np.sqrt(22/23*((z-z.mean())**2).sum())
                    return [x[0,col]-h,x[0,col]+h]
                table.append([group,(db+'-'+da).lower(),*setting,measure,*x[0,:3],*ci(2),
                              *x[0,3:],*ci(7),*ci(3),*stats,*x[1+families.index(48),[2,3,7]],
                              *[fn(x[1:,c]) for c in (2,3,7) for fn in (min,max)]])
with (out/'mechanisms.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in table:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

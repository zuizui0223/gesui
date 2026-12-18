"""Cross-mother calendar proximity per assigned cohort."""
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

assert len({r['Sample'] for r in rows})==660
assert sum(r['Day.of.adult.eclosion']!='NA' for r in rows)==521
w=np.vstack([np.ones(23),np.random.default_rng(20261218).multinomial(23,np.ones(23)/23,4999),1-np.eye(23)])
a,b=np.triu_indices(23,1)
weights=w[:,a]*w[:,b]
def arm(group,dose,unknown,k):
    cohort=[r for r in rows if r['Plant.temperature']==group and r['Plant.nitrogen']==dose+' N']
    assert len(cohort)==110
    fam=np.array([families.index(int(r['Family'])) for r in cohort])
    t=np.array([date(r['Day.of.adult.eclosion']) if r['Day.of.adult.eclosion']!='NA' else 0 for r in cohort])
    s=np.array([unknown if r['Sample']=='475' else r['Sexes'] for r in cohort])
    i,j=np.where(fam[:,None]<fam)
    def count(mask):
        mat=np.zeros((23,23))
        np.add.at(mat,(fam[i[mask]],fam[j[mask]]),1)
        return weights@mat[a,b]
    both=(t[i]>0)&(t[j]>0)
    opp=both&(((s[i]=='F')&(s[j]=='M'))|((s[i]=='M')&(s[j]=='F')))
    close=opp&(abs(t[i]-t[j])<=k)
    n,e,o,c=map(count,[np.ones(len(i),bool),both,opp,close])
    unique=len(np.unique(np.r_[i[close],j[close]]))
    assert unique<=sum(t>0) and np.all((n>=e)&(e>=o)&(o>=c)&(o>0))
    rate=(w@np.bincount(fam[t>0],minlength=23))/(w@np.bincount(fam,minlength=23))
    return np.array([rate,e/n,o/e,c/o,c/n]),[int(x[0]) for x in (n,e,o,c)]+[unique]
result=[['group','contrast','unknown475','window_days','metric','unit','lower','higher','change','lo','hi','loo_min','loo_max']]
for g in ('18','25'):
    for u in (['NA','F','M'] if g=='18' else ['NA']):
        for k in (0,1,3,7):
            arms=[arm(g,d,u,k) for d in ('Low','Medium','High')]
            for idx,contrast in enumerate(('medium-low','high-medium')):
                if idx and u!='NA':
                    continue
                (x,cx),(y,cy)=arms[idx:idx+2]
                for name,l,h in zip(['assigned_pairs','both_eclosed','known_opposite','close_pairs','unique_adults'],cx,cy):
                    result.append([g,contrast,u,k,name,'count',l,h,h-l,'nan','nan','nan','nan'])
                for name,l,h in zip(['eclosion','both_rate','opposite_given_both','close_given_opposite','joint'],100*x,100*y):
                    d=h-l
                    result.append([g,contrast,u,k,name,'percent',l[0],h[0],d[0],*np.quantile(d[1:5000],[.025,.975]),min(d[5000:]),max(d[5000:])])
                # Symmetric allocation of the product change across all six orders
                import itertools
                parts=np.zeros_like(x)
                for order in itertools.permutations([1,2,3]):
                    tmp=x.copy()
                    for j in order:
                        before=tmp[1:4].prod(axis=0)
                        tmp[j]=y[j]
                        parts[j]+=(tmp[1:4].prod(axis=0)-before)/6
                assert np.allclose(parts.sum(axis=0),y[4]-x[4])
                for name,d in zip(['emergence_part','sex_part','timing_part'],100*parts[1:4]):
                    result.append([g,contrast,u,k,name,'pp','nan','nan',d[0],*np.quantile(d[1:5000],[.025,.975]),min(d[5000:]),max(d[5000:])])
with (out/'cohort.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in result:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

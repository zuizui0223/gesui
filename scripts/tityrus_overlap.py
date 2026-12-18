"""Finite-cohort overlap conditional on a female, and simulated cohort coverage."""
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
sizes=[2,4,6,10,20,50]
males=[1,2,3,5,10,20]
life=[1,2,4,7,14]
rng=np.random.default_rng(20261218)
reps=50000
def hits(pool,good,k):
    # exact probability at least one of k draws succeeds
    assert np.min(pool)>=k
    return np.array([1-comb(int(n-r),k)/comb(int(n),k) for n,r in zip(pool,good)])

def arm(group,dose,unknown,aligned=False):
    cohort=[r for r in rows if r['Plant.temperature']==group and r['Plant.nitrogen']==dose+' N']
    assert len(cohort)==110
    fam=np.array([int(r['Family']) for r in cohort])
    t=np.array([date(r['Day.of.adult.eclosion']) if r['Day.of.adult.eclosion']!='NA' else 0 for r in cohort])
    if aligned:
        t=np.array([day-date(r['Day.of.allocation.to.treatment']) if day else 0 for day,r in zip(t,cohort)])
        assert np.all(t>=0)
    s=np.array([unknown if r['Sample']=='475' else r['Sexes'] for r in cohort])
    f=(s=='F')&(t>0)
    m=(s=='M')&(t>0)
    eligible=f[:,None]&m&(fam[:,None]!=fam)
    gap=np.where(eligible,abs(t[:,None]-t),999)
    values={}
    for drop in [None]+families:
        keep=fam!=drop
        filt=keep&f
        pool=np.full(sum(filt),sum(keep)-1)
        cand=eligible[filt][:,keep].sum(1)
        for d in life:
            good=(gap[filt][:,keep]<d).sum(1)
            for n,k in zip(sizes,males):
                p=hits(pool,good,n-1).mean()
                for label,count,v in [('female',n,p),('per_larva',n,p*filt.sum()/keep.sum()),
                                      ('fixed_males',k,hits(cand,good,k).mean())]:
                    values.setdefault((label,count,d),[]).append(v)
    values={key:100*np.array(v) for key,v in values.items()}
    for d in life:
        for label,small,large in [('female',6,50),('fixed_males',2,20)]:
            values[label+'_small_minus_large',small,d]=values[label,small,d]-values[label,large,d]
    if unknown=='NA' and not aligned:
        # Independent random permutations per cohort. Track first appearance
        # of a cross-mother pair, retaining unsexed and uneclosed individuals.
        gap=np.minimum(gap,gap.T).astype(np.int16)
        order=rng.permuted(np.tile(np.arange(110,dtype=np.int16),(reps,1)),axis=1)
        best=np.full(reps,999)
        for j in range(1,max(sizes)):
            best=np.minimum(best,gap[order[:,j,None],order[:,:j]].min(1))
            if j+1 in sizes:
                for d in life:
                    prob=(best<d).mean()
                    if j==1:
                        exact=(gap<d).sum()/(110*109)
                        assert abs(prob-exact)<0.01
                        assert abs(100*exact-2*values['per_larva',2,d][0])<1e-9
                        prob=exact
                    values['any_pair',j+1,d]=np.array([100*prob])
    return values

table=[['group','contrast','unknown475','measure','size','life_days','lower','higher','change_pp','lo','hi','loo_min','loo_max']]
reference={}
for g in ['18','25']:
    arms=[arm(g,d,'NA') for d in ('Low','Medium','High')]
    comparisons=[('medium-low','NA',arms[0],arms[1]),('high-medium','NA',arms[1],arms[2]),('high-low','NA',arms[0],arms[2])]
    if g=='18':
        comparisons.extend(('medium-low',u,arm(g,'Low',u),arms[1]) for u in 'FM')
    comparisons.append(('aligned-medium-low','NA',arm(g,'Low','NA',True),arm(g,'Medium','NA',True)))
    for name,u,x,y in comparisons:
        for key,l in x.items():
            h=y[key]
            z=h-l
            if u=='NA' and len(z)>1 and name in ['medium-low','aligned-medium-low']:
                if g=='18':
                    reference[name,key]=z
                else:
                    contrast=reference[name,key]-z
                    se=np.sqrt(22/23*np.sum((contrast[1:]-contrast[1:].mean())**2))
                    table.append(['18-minus-25',name,u,*key,z[0],reference[name,key][0],contrast[0],
                                  contrast[0]-2.073873*se,contrast[0]+2.073873*se,min(contrast[1:]),max(contrast[1:])])
            limits=['nan']*4
            if len(z)>1:
                # paired delete-one-mother jackknife, t(22)
                se=np.sqrt(22/23*np.sum((z[1:]-z[1:].mean())**2))
                limits=[z[0]-2.073873*se,z[0]+2.073873*se,min(z[1:]),max(z[1:])]
            table.append([g,name,u,*key,l[0],h[0],z[0],*limits])
with (out/'overlap.csv').open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    for r in table:
        writer.writerow([f'{v:.6f}' if isinstance(v,float) else v for v in r])

"""Cumulative recorded emergence and associated adult mass. Run with source.zip and output directory."""
import csv, io, hashlib, zipfile, sys
from pathlib import Path
from datetime import datetime
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)
assert hashlib.sha256(src.read_bytes()).hexdigest() == 'd871ff0aa2092ca205665c0254aa61bb047a3da8cf53819bb96ed9f44f25eb2a'
raw = zipfile.ZipFile(src).read('1_Butterfly_Species_performance.csv')
rows = list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
families = sorted({int(r['Family']) for r in rows})
assert len(families)==23 and len({r['Sample'] for r in rows})==len(rows)==660
days = np.arange(60)
groups = ['18','25']
doses = ['Low N','Medium N','High N']
def date(x):
    return datetime.strptime(x,'%m/%d/%Y')
den = np.zeros((2,3,23),int)
y = np.zeros((2,3,23,2,len(days)))
missing = np.zeros_like(den,bool)
flags = np.zeros_like(den,bool)
for r in rows:
    key = groups.index(r['Plant.temperature']), doses.index(r['Plant.nitrogen']), families.index(int(r['Family']))
    den[key] += 1
    if r['Day.of.adult.eclosion']=='NA':
        continue
    t = (date(r['Day.of.adult.eclosion'])-date(r['Day.of.allocation.to.treatment'])).days
    assert t == int(r['Larval.time'])+int(r['Pupal.time']) and t in days
    y[key][0,t:] += 1
    if r['Adult.mass_mg']=='NA':
        assert r['Sample']=='475'
        missing[key] = True
        continue
    mass = float(r['Adult.mass_mg'])
    flags[key] |= float(r['Ab.fresh.mass_mg'])+float(r['Th.fresh.mass_mg']) > mass+.150000001
    y[key][1,t:] += mass
assert (den.sum(2)==110).all() and den.min()>0 and missing.sum()==1
assert y[:,:,:,0,-1].sum(2).tolist()==[[88,86,87],[82,84,94]]
assert flags.any(axis=(0,1)).sum()==7
def write(name,table):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerows(table)
counts=[['group','dose','assigned','day','cumulative_eclosed']]
for g,d in np.ndindex(2,3):
    for t in days:
        counts.append([groups[g],doses[d],110,t,int(y[g,d,:,0,t].sum())])
write('counts.csv',counts)
y /= den[...,None,None]
y[:,:,:,0,:] *= 100
table=[['group','higher_minus_lower','metric','panel','families','assigned_lower','assigned_higher','day','lower_mean','higher_mean','difference','point_lo','point_hi','band_lo','band_hi','difference_minus_final','gap_lo','gap_hi']]
fig, axes=plt.subplots(2,2,figsize=(10,6.8),sharex=True,sharey='row',layout='constrained')
for g,d,k in np.ndindex(2,2,2):
    metric=['eclosed_pp','mass_mg_per_assigned'][k]
    pair=slice(d,d+2)
    valid=~missing[g,pair].any(0) if k else np.ones(23,bool)
    for label,keep in [('recorded',valid),('pair_screen',valid & ~flags[g,pair].any(0)),('common16',valid & ~flags.any((0,1)))]:
        n=int(keep.sum())
        if label=='common16':
            assert n==16
        a,b=y[g,pair][:,keep,k,:]
        v=b-a
        delta=v.mean(0)
        # Keep all days and both arms together in each family resample.
        weights=np.random.default_rng(20261215).multinomial(n,np.ones(n)/n,size=4999)/n
        draws=weights@v
        lo,hi=np.quantile(draws,[.025,.975],axis=0)
        width=np.quantile(np.max(abs(draws-delta),axis=1),.95)
        gl,gh=np.quantile(draws-draws[:,[-1]],[.025,.975],axis=0)
        for t in days:
            vals=[a[:,t].mean(),b[:,t].mean(),delta[t],lo[t],hi[t],delta[t]-width,delta[t]+width,delta[t]-delta[-1],gl[t],gh[t]]
            table.append([groups[g],['medium-low','high-medium'][d],metric,label,n,*den[g,pair][:,keep].sum(1),t,*[f'{x:.6f}' for x in vals]])
        if label==('pair_screen' if k else 'recorded'):
            ax=axes[k,d]
            c=['#15645f','#ac4819'][g]
            ax.step(days,delta,where='post',color=c,label='Group '+groups[g],lw=2)
            ax.fill_between(days,delta-width,delta+width,step='post',color=c,alpha=.12)
write('curves.csv',table)
for (k,d),ax in np.ndenumerate(axes):
    ax.axhline(0,color='#344656',lw=.9)
    ax.set(xticks=[21,28,35,42,49,59],xlim=(20,59))
    ax.grid(axis='x',alpha=.3)
    ax.spines[['right','top']].set_visible(False)
    if not k:
        ax.set_title(['Medium minus low N','High minus medium N'][d],weight='bold')
    else:
        ax.set_xlabel('Days since treatment assignment')
    if not d:
        ax.set_ylabel(['Cumulative eclosion difference (pp)','Cumulative adult mass difference\n(mg per assigned larva)'][k])
axes[0,1].legend(frameon=False,loc='upper right')
fig.suptitle('Lycaena tityrus   /   Emergence from the initial cohort',weight='bold',fontsize=16)
fig.supxlabel('Equal family weights   •   95% bootstrap bands across days per curve\nEclosion uses all families. Mass excludes families with missing or inconsistent mass in either arm.',size=10)
fig.savefig(out/'emergence.png',dpi=165)

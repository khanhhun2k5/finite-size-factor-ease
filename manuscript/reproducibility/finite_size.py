"""Run from any directory. Requires numpy, scipy, matplotlib."""
import numpy as np
from scipy.stats import t
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261129)
N=40000; M=200000; grid=[.1,.25,.5,1,2,4]; dims=[5,20,80]
rows=[]
for df in [3,5]:
    e=rng.standard_t(df,500000); z=(1-rng.random(len(e)))**(-1/df)
    for lam in grid:
        h=np.abs(2*t.cdf(e-lam*z,df)-1)
        rows.append(dict(df=df,p=0,lam=lam,threshold='',tail_probability='',psi=h.mean(),se=h.std(ddof=1)/np.sqrt(len(h)),ess=len(h)))
    for p in dims:
        a=np.full(p,-1/p); a[0]=1-1/p
        ref=[]
        for start in range(0,M,10000):
            v=rng.standard_t(df,(min(10000,M-start),p)); ref.append(v[:,1]-v.mean(axis=1))
        ref=np.sort(np.concatenate(ref))
        for lam in grid:
            x=p*lam
            cuts=np.full(p,x/(2*(p-1))); cuts[0]=x/2
            bounds=cuts/np.abs(a); probs=t.sf(bounds,df)
            mix=np.full(p,.15/(p-1)); mix[0]=.85
            v=rng.standard_t(df,(N,p)); j=rng.choice(p,N,p=mix)
            v[np.arange(N),j]=np.sign(a[j])*t.isf(rng.random(N)*probs[j],df)
            ratio=((v*a>cuts)*(mix/probs)).sum(axis=1)
            avg=v.mean(axis=1); event=v[:,0]-avg>x
            w=event/ratio
            h=np.abs(2*np.searchsorted(ref,v[:,1]-avg,side='right')/M-1)
            est=(w*h).sum()/w.sum(); se=np.std(w*(h-est),ddof=1)/(np.sqrt(N)*w.mean())
            rows.append(dict(df=df,p=p,lam=lam,threshold=x,tail_probability=w.mean(),psi=est,se=se,ess=w.sum()**2/(w*w).sum()))
with open(root/'reproducibility/finite_size_results.csv','w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
fig,ax=plt.subplots(1,2,figsize=(8,3.3),sharey=True)
for axis,df in zip(ax,[3,5]):
    for p,style in [(0,'k--'),(5,'o-'),(20,'s-'),(80,'^-')]:
        a=[r for r in rows if r['df']==df and r['p']==p]
        axis.errorbar([r['lam'] for r in a],[r['psi'] for r in a],yerr=[1.96*r['se'] for r in a],fmt=style,label='Limit' if p==0 else f'p={p}',capsize=2,ms=4)
    axis.set(xscale='log',xlabel='Threshold / dimension',title=f'Student-t({df})',ylim=(.48,1.02));axis.grid(alpha=.2);axis.legend(fontsize=8)
ax[0].set_ylabel('Two-sided tail coefficient');fig.tight_layout();fig.savefig(root/'figures/main/finite_size.pdf');plt.close(fig)

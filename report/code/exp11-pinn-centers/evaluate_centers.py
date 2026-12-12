"""Score the saved conditional models at held-out positions and extrapolated positions."""
import csv
import sys
import json
from pathlib import Path

import numpy as np
import torch
from scipy.integrate import quad_vec
from test_centers import A,D,WIDTH,TEST,TIMES,TRAIN,Conditional,scale,exact

def independent_ref(c,x,t):
    # Conjugate drift out and impose the two Dirichlet boundaries with heat-kernel images.
    shifts=2*np.arange(-4,5)[:,None]
    def integrand(y):
        kernel=(np.exp(-(x-y+shifts)**2/(4*D*t))-np.exp(-(x+y+shifts)**2/(4*D*t))).sum(axis=0)
        return (kernel/np.sqrt(4*np.pi*D*t)*np.exp(A*(y-x)/(2*D)-A*A*t/(4*D))*
                scale_value*(y*(1-y))**3*np.exp(-((y-c)/WIDTH)**2))
    scale_value=scale(c)
    return quad_vec(integrand,0,1,epsabs=2e-12,epsrel=2e-12)[0]

def save(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def main():
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'results'
    xf=np.arange(1,64)/64
    groups={'interpolation':TEST,'extrapolation':(.10,.90)}
    notes=[];rows=[];wide=[]
    for region,centers in groups.items():
        for c in centers:
            for t in TIMES:
                ref=exact(c,xf,t)
                check=float(np.max(np.abs(ref-independent_ref(c,xf,t))))
                assert check<1e-11
                notes.append(dict(coverage=region,center=c,t=t,max_reference_difference=check))
                coords=torch.tensor(np.column_stack((xf,np.full_like(xf,t))))
                with torch.no_grad():
                    for method in ('envelope','vanilla','guided'):
                        for seed in ((7,) if method=='envelope' else (7,17,27)):
                            model=Conditional(method)
                            if method!='envelope':model.load_state_dict(torch.load(out/f'{method}_{seed}.pt',weights_only=True))
                            pred=model(coords,torch.full_like(coords[:,:1],c),scale(c)).numpy().ravel()
                            rmse=float(np.sqrt(np.mean((pred-ref)**2)))
                            rows.append(dict(coverage=region,method=method,seed=seed,center=c,t=t,rmse=rmse,
                                  relative_rmse=rmse/np.sqrt(np.mean(ref**2)),minimum=float(pred.min()),negative=int((pred< -1e-8).sum())))
                            wide.extend(dict(coverage=region,method=method,seed=seed,center=c,t=t,x=x,reference=r,prediction=v)
                                        for x,r,v in zip(xf,ref,pred))
    summary=[]
    for region,centers in groups.items():
        for method in ('envelope','vanilla','guided'):
            for t in TIMES:
                sample=[r for r in rows if (r['coverage'],r['method'],r['t'])==(region,method,t)]
                summary.append(dict(coverage=region,method=method,t=t,n_pairs=len(sample),
                     median_rmse=np.median([r['rmse'] for r in sample]),median_relative_rmse=np.median([r['relative_rmse'] for r in sample]),
                     min_rmse=min(r['rmse'] for r in sample),max_rmse=max(r['rmse'] for r in sample),
                     negative_pairs=sum(r['negative']>0 for r in sample)))
    save(out/'heldout_by_seed.csv',rows);save(out/'heldout_summary.csv',summary)
    save(out/'reference_checks.csv',notes);save(out/'heldout_points.csv',wide)
    # The scored network only consumes (x,t,c) and the known peak-normalization constant.
    for r in summary:
        if r['t']==.5:print(r)
if __name__=='__main__':main()

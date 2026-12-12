"""Train once per seed on five peak centers; evaluate held-out centers without retraining."""
import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre
import torch
from torch import nn

A, D, T, WIDTH = 0.2, 0.05, 0.5, 0.08
TRAIN = (0.20, 0.35, 0.50, 0.65, 0.80)
TEST = (0.275, 0.425, 0.575, 0.725)
TIMES = (1/32, 1/8, 0.5)
xpeak = math.atan(math.pi/2)/math.pi
HEIGHT = math.exp(-2*xpeak)*math.sin(math.pi*xpeak)
torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)
torch.use_deterministic_algorithms(True)

def scale(c):
    mode = brentq(lambda x: 3/x-3/(1-x)-2*(x-c)/WIDTH**2, 1e-10,1-1e-10)
    return HEIGHT / ((mode*(1-mode))**3 * math.exp(-((mode-c)/WIDTH)**2))

def exact(c,x,t,n=128):
    # External score only: project the supplied initial profile onto the zero-boundary sine basis.
    y,weights=roots_legendre(2*n)
    y=(1+y)/2
    k=np.pi*np.arange(1,n+1)
    f=scale(c)*(y*(1-y))**3*np.exp(-((y-c)/WIDTH)**2)
    coeff=np.sin(k[:,None]*y)@(weights*np.exp(2*y)*f)
    return np.exp(-2*x)*((coeff*np.exp(-(.05*k*k+.2)*t))@np.sin(k[:,None]*x))

class Conditional(nn.Module):
    def __init__(self,method):
        super().__init__()
        self.method=method
        self.net=nn.Sequential(nn.Linear(3,32),nn.Tanh(),nn.Linear(32,32),nn.Tanh(),nn.Linear(32,1))
        for layer in self.net:
            if isinstance(layer,nn.Linear):
                nn.init.xavier_normal_(layer.weight);nn.init.zeros_(layer.bias)

    def forward(self,z,c,constant):
        x,t=z[:,0:1],z[:,1:2]
        q=x*(1-x)
        if self.method=='vanilla':
            f=constant*q**3*torch.exp(-((x-c)/WIDTH)**2)
            return f+(t/T)*4*q*self.net(torch.cat((x,t/T,c),1))
        variance=WIDTH**2+4*D*t
        g=4*D*t/variance
        mapped=(1-g)*(x+A*t)+g*c
        envelope=(constant*q*(mapped*(1-mapped))**2*WIDTH/torch.sqrt(variance)
                  *torch.exp(-(x+A*t-c)**2/variance))
        if self.method=='envelope':return envelope
        # A bounded smooth correction is one at t=0 and positive everywhere.
        raw=self.net(torch.cat((x,t/T,c),1))
        return envelope*torch.exp(g*4*torch.tanh(raw/4))

def train(model,z,c,constant,adam_steps,lbfgs_steps):
    def loss():
        v=model(z,c,constant)
        grad=torch.autograd.grad(v.sum(),z,create_graph=True)[0]
        grad2=torch.autograd.grad(grad[:,0].sum(),z,create_graph=True)[0][:,:1]
        return ((grad[:,1:2]-A*grad[:,:1]-D*grad2)**2).mean()
    adam=torch.optim.Adam(model.parameters(),lr=.001)
    for _ in range(adam_steps):
        adam.zero_grad(set_to_none=True);obj=loss();obj.backward();adam.step()
    optim=torch.optim.LBFGS(model.parameters(),lr=1,max_iter=lbfgs_steps,max_eval=2*lbfgs_steps,
             history_size=50,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    calls=0
    def closure():
        nonlocal calls
        optim.zero_grad(set_to_none=True);obj=loss();obj.backward();calls+=1;return obj
    optim.step(closure)
    return calls

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent/'results')
    p.add_argument('--seeds',type=int,nargs='+',default=[7,17,27])
    p.add_argument('--methods',nargs='+',default=['envelope','guided','vanilla'],choices=['envelope','guided','vanilla'])
    p.add_argument('--adam',type=int,default=2000);p.add_argument('--lbfgs',type=int,default=400)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    g=torch.Generator().manual_seed(2026)
    z=torch.rand(1024,2,generator=g);z[:,1]*=T;z.requires_grad_()
    c=torch.tensor([TRAIN[i%len(TRAIN)] for i in range(len(z))]).reshape(-1,1)
    scales=torch.tensor([scale(v) for v in TRAIN])[torch.arange(len(z))%len(TRAIN)].reshape(-1,1)
    xf=np.arange(257)/256
    truth={(c,t):exact(c,xf,t) for c in TRAIN+TEST for t in TIMES}
    referr=max(float(np.max(np.abs(val-exact(c,xf,t,256)))) for (c,t),val in truth.items())
    assert referr<1e-12
    (args.out/'settings.json').write_text(json.dumps(dict(train_centers=TRAIN,test_centers=TEST,times=TIMES,points=1024,points_seed=2026,width=WIDTH,drift=A,diffusion=D,T=T,adam_steps=args.adam,lbfgs_max_iter=args.lbfgs,refinement_max_abs=referr,torch=torch.__version__,threads=1),indent=2))
    for seed in args.seeds:
        for method in args.methods:
            if method=='envelope' and seed!=args.seeds[0]:continue
            torch.manual_seed(seed);model=Conditional(method)
            begin=time.perf_counter()
            calls=train(model,z,c,scales,args.adam,args.lbfgs) if method!='envelope' else 0
            seconds=time.perf_counter()-begin
            out=[]
            with torch.no_grad():
                for cc in TRAIN+TEST:
                    for t in TIMES:
                        inp=torch.tensor(np.column_stack((xf,np.full_like(xf,t))))
                        pred=model(inp,torch.full_like(inp[:,:1],cc),scale(cc)).numpy().ravel()
                        assert np.max(np.abs(pred[[0,-1]]))<1e-12 and np.isfinite(pred).all()
                        diff=pred-truth[cc,t]
                        rmse=lambda v: float(np.sqrt(np.mean(v*v)))
                        out.append(dict(method=method,seed=seed,center=cc,set='unseen' if cc in TEST else 'training_center',time=t,
                           rmse63=rmse(diff[4:-4:4]),rmse255=rmse(diff[1:-1]),min255=float(pred[1:-1].min()),negative255=int((pred[1:-1]<-1e-8).sum()),seconds=seconds,lbfgs_grad_calls=calls))
                ic=torch.tensor(np.column_stack((xf,0*xf)))
                for cc in TEST:
                    f=scale(cc)*(xf*(1-xf))**3*np.exp(-((xf-cc)/WIDTH)**2)
                    np.testing.assert_allclose(model(ic,torch.full_like(ic[:,:1],cc),scale(cc)).numpy().ravel(),f,rtol=1e-12,atol=1e-12)
            key=f'{method}_{seed}'
            with (args.out/(key+'.csv')).open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
            if method!='envelope':torch.save(model.state_dict(),args.out/(key+'.pt'))
            vals=[r['rmse63'] for r in out if r['set']=='unseen' and r['time']==T]
            print(key,'unseen terminal RMSE',vals,'elapsed',round(seconds,1),flush=True)
if __name__=='__main__':main()

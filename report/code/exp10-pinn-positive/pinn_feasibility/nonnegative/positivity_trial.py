"""Compare positive PINNs to the saved unconstrained-in-the-interior PINNs.
python positivity_trial.py --project /path/to/final/initial_function_comparison --output results --variant positive
"""
import argparse, csv, sys, time, json
from pathlib import Path
from dataclasses import asdict
import numpy as np
import torch

def execute(project, out, cases, seeds, variant):
    sys.path.insert(0,str(project/'scripts'))
    from run_pinn import ProfileProblem, TrainConfig, PINN, evaluate, load_model
    from pinn import DTYPE, make_training_points, train_adam, refine_lbfgs
    from profiles import initial_numpy
    from make_reference import sine_solution
    F = torch.nn.functional
    out.mkdir(exist_ok=True,parents=True)
    def write(path, rows):
        with path.open('w',newline='',encoding='utf-8') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    class PositiveNetwork(PINN):
        def __init__(self, problem, config):
            super().__init__(problem, config)
            grid=np.linspace(0,1,2049)
            f0=initial_numpy(problem.initial_condition,grid)
            self.mu=float(np.sum(grid*f0)/np.sum(f0))
            self.var=float(np.sum((grid-self.mu)**2*f0)/np.sum(f0))
            self.height=float(np.max(f0))
        def forward(self,coordinates):
            x,t=coordinates[:,:1],coordinates[:,1:2]
            b=4*x*(1-x); s=t/self.problem.T
            # Fade rate derives from the initial spatial variance, no true solutions needed.
            rate=max(2.0, 1.5*self.problem.D/self.var)
            w=-torch.expm1(-rate*t)
            raw=self.net(torch.cat((x,s),dim=1))
            scale=self.height
            if variant=='positive_gaussian':
                # Gaussian heat transport is an envelope, not a PDE solution on this bounded interval.
                variance=self.var+2*self.problem.D*t
                center=self.mu-self.problem.a*t
                scale=scale*torch.sqrt(self.var/variance)*torch.exp(-(x-center)**2/(2*variance))/(4*self.mu*(1-self.mu))
            return (1-w)*self.problem.initial(x) + w*b*scale*F.softplus(raw)
    ref_points=np.linspace(0,1,65)
    times=np.array([1/32,1/8,0.5])
    # Independent space-time grid, equally spaced at 40 positive times.
    dense_x=np.linspace(0,1,257)
    dense_t=np.linspace(0,.5,41)[1:]
    metrics=[];nodes=[]; checks=[]
    for case in cases:
        ref=sine_solution(case,ref_points,times,128,256)[:,1:-1]
        dense_ref=sine_solution(case,dense_x,dense_t,128,256)[:,1:-1]
        for seed in seeds:
            torch.set_num_threads(1); torch.use_deterministic_algorithms(True); torch.manual_seed(seed);np.random.seed(seed)
            problem=ProfileProblem(initial_condition=case)
            cfg=TrainConfig(seed=seed,steps=2000,lbfgs_iterations=400)
            m=PositiveNetwork(problem,cfg)
            pts=make_training_points(problem,cfg)
            adam=torch.optim.Adam(m.parameters(),lr=cfg.learning_rate)
            _,adam_s=train_adam(m,pts,adam,cfg.steps)
            lb=refine_lbfgs(m,pts,cfg.lbfgs_iterations)
            torch.save(dict(case=case, variant=variant, config=asdict(cfg), weights=m.state_dict()),out/f'{case}-{seed}-{variant}.pt')
            for name,model in [(variant,m),('original',load_model(project/f'results/pinn/{case}_seed{seed}.pt'))]:
                _,_,diag=evaluate(model)
                def predict(xs,ts):
                    tx=torch.from_numpy(np.stack(np.meshgrid(xs,ts),-1).reshape(-1,2))
                    with torch.no_grad():return model(tx).numpy().reshape(len(ts),len(xs))
                pred=predict(ref_points,times)[:,1:-1]; dense=predict(dense_x,dense_t)[:,1:-1]
                for j,t in enumerate(times):
                    error=pred[j]-ref[j]; metrics.append(dict(case=case,seed=seed,variant=name,t=t,rmse=float(np.mean(error**2)**.5),minimum=pred[j].min(),negative=int((pred[j]<-1e-8).sum()),max_error=np.abs(error).max()))
                    for i,x in enumerate(ref_points[1:-1]):nodes.append(dict(case=case,seed=seed,variant=name,t=t,x=x,prediction=pred[j,i],reference=ref[j,i]))
                checks.append(dict(case=case,seed=seed,variant=name,dense_space_time_rmse=float(np.mean((dense-dense_ref)**2)**.5),dense_max_err=float(np.abs(dense-dense_ref).max()),dense_min=float(dense.min()),dense_negative=int((dense< -1e-8).sum()),**diag,train_seconds=adam_s+lb['lbfgs_train_seconds'] if name==variant else '',extra_gradients=lb['lbfgs_gradient_evaluations'] if name==variant else ''))
            write(out/'metrics.csv',metrics);write(out/'nodes.csv',nodes);write(out/'checks.csv',checks)
            print(case,seed,variant,[(r['variant'],np.round(r['rmse'],8)) for r in metrics[-6:] if r['t']==.5], flush=True)
    (out/'settings.json').write_text(json.dumps(dict(variant=variant,cases=cases,seeds=seeds,adam_steps=2000,lbfgs_iterations=400,fixed_interior=1024,collocation_seed=2026,dense_grid=[255,40],torch_version=str(torch.__version__)),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',required=True,type=Path);p.add_argument('--output',required=True,type=Path)
    p.add_argument('--variant',choices=['positive','positive_gaussian'],default='positive')
    p.add_argument('--cases',nargs='+',default=['center','compact','near','baseline'])
    p.add_argument('--seeds',nargs='+',type=int,default=[7,17,27])
    a=p.parse_args();execute(a.project.resolve(),a.output,a.cases,a.seeds,a.variant)

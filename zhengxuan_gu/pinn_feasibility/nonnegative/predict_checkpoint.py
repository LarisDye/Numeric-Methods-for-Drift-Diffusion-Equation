"""Query a saved positive model without retraining or modifying the original project."""
from pathlib import Path
import argparse,sys

def load_positive_model(checkpoint, project):
    import numpy as np
    import torch
    project=Path(project).resolve()
    sys.path.insert(0,str(project/'scripts'))
    from run_pinn import ProfileProblem, TrainConfig, PINN
    from profiles import initial_numpy
    saved=torch.load(checkpoint,map_location='cpu',weights_only=True)
    problem=ProfileProblem(initial_condition=saved['case'])
    cfg=TrainConfig(**saved['config'])
    probe=np.linspace(0.,1.,2049)
    f0=initial_numpy(saved['case'],probe)
    mu=float(np.sum(f0*probe)/np.sum(f0))
    var=float(np.sum(f0*(probe-mu)**2)/np.sum(f0))
    amp=float(f0.max())
    rate=max(2.,1.5*problem.D/var)
    class Loaded(PINN):
        def forward(self,x_t):
            x,t=x_t[:,:1],x_t[:,1:2]
            s=t/problem.T
            w=-torch.expm1(-rate*t)
            envelope=amp
            if saved['variant']=='positive_gaussian':
                v=var+2*problem.D*t
                envelope=envelope*torch.sqrt(var/v)*torch.exp(-(x-(mu-problem.a*t))**2/(2*v))/(4*mu*(1-mu))
            return (1-w)*problem.initial(x)+w*4*x*(1-x)*envelope*torch.nn.functional.softplus(self.net(torch.cat((x,s),dim=1)))
    model=Loaded(problem,cfg);model.load_state_dict(saved['weights'])
    return model.eval()

if __name__=='__main__':
    import torch
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--project',required=True);ap.add_argument('model');ap.add_argument('x',type=float);ap.add_argument('t',type=float);a=ap.parse_args()
    m=load_positive_model(a.model,a.project)
    with torch.no_grad():print(m(torch.tensor([[a.x,a.t]],dtype=torch.float64)).item())

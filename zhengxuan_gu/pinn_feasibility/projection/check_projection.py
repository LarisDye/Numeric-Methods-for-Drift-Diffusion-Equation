"""Measure what clipping alone changes, using the archived, unmodified predictions."""
import argparse
import csv
import statistics
from collections import defaultdict
from math import sqrt
from pathlib import Path

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))

def save(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

def main():
    here=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=here.parents[1]/'initial_function_comparison')
    p.add_argument('--out',type=Path,default=here/'results')
    args=p.parse_args();base=args.project/'results'
    ref={(r['case'],float(r['t']),float(r['x'])):float(r['reference']) for r in read(base/'reference/profiles.csv')}
    groups=defaultdict(list)
    for r in read(base/'pinn/profiles.csv'):
        x,t=float(r['x']),float(r['t'])
        if 0<x<1 and t>0:
            truth=ref[r['case'],t,x]
            pred=float(r['prediction'])
            groups[r['case'],int(r['seed']),t].append((pred,truth))
    records=[]
    for (case,seed,t),pts in sorted(groups.items()):
        assert len(pts)==63
        original=sqrt(sum((v-u)**2 for v,u in pts)/len(pts))
        clipped=sqrt(sum((max(v,0)-u)**2 for v,u in pts)/len(pts))
        assert clipped<=original+1e-13
        records.append(dict(case=case,seed=seed,t=t,n=len(pts),negative_before=sum(v < -1e-8 for v,u in pts),
                            negative_after=0,rmse_raw=original,rmse_projected=clipped))
    summary=[]
    for case,t in sorted({(r['case'],r['t']) for r in records}):
        group=[r for r in records if (r['case'],r['t'])==(case,t)]
        summary.append(dict(case=case,t=t,runs=len(group),rmse_raw=statistics.median(r['rmse_raw'] for r in group),
              rmse_projected=statistics.median(r['rmse_projected'] for r in group),
              negative_runs_raw=sum(r['negative_before']>0 for r in group)))
    args.out.mkdir(parents=True,exist_ok=True)
    save(args.out/'per_seed.csv',records);save(args.out/'summary.csv',summary)
if __name__=='__main__':main()

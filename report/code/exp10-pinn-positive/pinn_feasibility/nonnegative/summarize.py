"""Aggregate paired profiles without assuming that different seeds are independent cases."""
from pathlib import Path
import argparse, csv, statistics
from collections import defaultdict

def collect(root, filename):
    allrows={}
    for run in sorted(root.iterdir()):
        if not (run/filename).is_file(): continue
        with (run/filename).open() as fin:
            for row in csv.DictReader(fin):
                key=tuple(row[k] for k in ['case','seed','variant']+(['t'] if 't' in row else []))
                if key in allrows and row['variant']!='original':
                    raise ValueError('Duplicate experiment rows',key)
                allrows[key]=row
    return list(allrows.values())

def summary(root):
    rows=collect(root,'metrics.csv')
    cols=['case','variant','time','seeds','rmse_median','rmse_range_min','rmse_range_max','negative_runs','minimum']
    agg=defaultdict(list)
    for row in rows:agg[row['case'],row['variant'],row['t']].append(row)
    with (root/'grouped_snapshots.csv').open('w',newline='') as fout:
        writer=csv.writer(fout);writer.writerow(cols)
        for (case,variant,t),group in sorted(agg.items()):
            rmse=[float(row['rmse']) for row in group]
            writer.writerow([case,variant,t,len(group),statistics.median(rmse),min(rmse),max(rmse),sum(int(row['negative'])>0 for row in group),min(float(row['minimum']) for row in group)])
    cols=['case','variant','seeds','space_time_rmse_median','residual_rms_median','dense_min','dense_negative_runs','initial_rmse_max','boundary_error_max','train_seconds_median']
    agg=defaultdict(list)
    for row in collect(root,'checks.csv'):agg[row['case'],row['variant']].append(row)
    with (root/'grouped_checks.csv').open('w',newline='') as fout:
        writer=csv.writer(fout);writer.writerow(cols)
        for (case,variant),group in sorted(agg.items()):
            def vals(col):return [float(row[col]) for row in group if row[col]!='']
            tt=vals('train_seconds')
            writer.writerow([case,variant,len(group),statistics.median(vals('dense_space_time_rmse')),statistics.median(vals('residual_rms')),min(vals('dense_min')),sum(int(row['dense_negative'])>0 for row in group),max(vals('initial_rmse')),max(vals('boundary_max_error')),statistics.median(tt) if tt else ''])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('results',type=Path);summary(p.parse_args().results)

import argparse
from pathlib import Path
import pandas as pd
import numpy as np
parser = argparse.ArgumentParser()
parser.add_argument('--harmonized-dir', type=Path, required=True)
parser.add_argument('--output-dir', type=Path, required=True)
args = parser.parse_args()
args.output_dir.mkdir(parents=True, exist_ok=True)
co = {k: pd.read_csv(args.harmonized_dir / (k + '_harmonized.csv')) for k in ['WAW-TACE-2', 'WAW-TACE', 'TCIA']}
names = {'WAW-TACE-2': 'WAW-TACE-2', 'WAW-TACE': 'WAW-TACE', 'TCIA': 'TCIA'}
groups = ['<65', '65-74', '75+']
labels = ['Under 65', '65–74', '75 or older']
def reversekm(d):
 s=1.
 for t,g in d.groupby('days',sort=True):
  s*=1- (1-g.death).sum()/sum(d.days>=t)
  if s<=.5: return float(t)
 return np.nan
follow={k:reversekm(d) for k,d in co.items()}; print('reverseKM',follow)
# Baseline with available denominators, explicit missing counts
rows=[]
def cont(d,col,transform=lambda x:x):
 x=transform(d[col].dropna()); return f'{x.median():.2f} ({x.quantile(.25):.2f} to {x.quantile(.75):.2f}); {len(x)}/{len(d)}'
def binary(d,col,level=1):
 x=d[col].dropna(); n=(x==level).sum(); return f'{n}/{len(x)} ({100*n/len(x):.1f}%)' if len(x) else 'Not available'
m=co['WAW-TACE-2']; ds=[m[m.age_group==g] for g in groups]
for label,col,kind in [('Age, years','age','cont'),('Female sex','female','bin'),('Child-Pugh B/C','cp_nonA','bin'),('BCLC stage B','stage_nonA','bin'),('ALBI score','albi','cont'),('Largest recorded tumor diameter, cm','max_recorded_diam_cm','cont'),('Multifocal disease','multifocal','bin'),('AFP, ng/mL','log_afp','afp'),('Death during recorded follow-up','death','bin')]:
 rows.append([label]+[cont(d,col,np.expm1 if kind=='afp' else lambda x:x) if kind!='bin' else binary(d,col) for d in ds])
rows.append(['Reverse Kaplan–Meier median follow-up, days']+[f'{reversekm(d):.0f}' for d in ds]); print(rows)
pd.DataFrame(rows,columns=['Characteristic',*labels]).to_csv(args.output_dir/'baseline_by_age.csv',index=False)
pd.DataFrame([{'cohort':names[k],'reverse_KM_median_days':v} for k,v in follow.items()]).to_csv(args.output_dir/'reverse_KM_followup.csv',index=False)

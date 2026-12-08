import pandas as pd,numpy as np,zipfile,statsmodels.api as sm
from pathlib import Path
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--data-dir',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
p=args.data_dir; m=pd.read_csv(p/'clinical_data_wawtace2.csv'); zf=zipfile.ZipFile(p/'follow_up_wawtace2.zip'); t=pd.read_csv(zf.open('follow_up_wawtace2/follow_up_treatment_timeline.csv')); print(t.head());
m=m[m.patient_id!=284].copy();m['age10']=(m.age-70)/10;m['albi']=.66*np.log10(m.lab_bilirubin*17.1)-.085*m.lab_albumin*10;m['log_afp']=np.log1p(m.lab_afp);m['tx']=m.patient_id.map(t[t.event_type.eq('liver_transplant')].groupby('patient_id').days_from_first_tace.min());m['end']=np.minimum(m.survival_time,365);m['end']=np.minimum(m.end,m.tx.fillna(np.inf));m['count']=[sum((t.patient_id==r.patient_id)&(t.event_type=='TACE')&(t.days_from_first_tace>0)&(t.days_from_first_tace<=r.end)&(t.days_from_first_tace!=r.tx)) for r in m.itertuples()];m['py']=m.end/365.25;m['age_group']=pd.cut(m.age,[0,64,74,120],labels=['<65','65–74','75+']); print(m.groupby('age_group',observed=True)[['count','py']].sum());
rows=[]
for cols in [['age10','gender_woman','albi','bclc'],['age10','gender_woman','albi','bclc','log_afp']]:
 q=m.dropna(subset=cols);f=sm.GLM(q['count'],sm.add_constant(q[cols]),family=sm.families.Poisson(),offset=np.log(q.py)).fit(cov_type='HC0'); ci=f.conf_int().loc['age10']; print(len(q),np.exp(f.params.age10),np.exp(ci),f.pvalues.age10);rows.append(dict(n=len(q),model=' + '.join(cols),rr=np.exp(f.params.age10),lo=np.exp(ci.iloc[0]),hi=np.exp(ci.iloc[1]),p=f.pvalues.age10, pearson_chi2=f.pearson_chi2, residual_df=f.df_resid, dispersion=f.pearson_chi2/f.df_resid))
pd.DataFrame(rows).to_csv(args.output,index=False)

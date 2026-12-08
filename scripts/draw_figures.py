import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import zipfile
parser = argparse.ArgumentParser()
parser.add_argument('--harmonized-dir', type=Path, required=True)
parser.add_argument('--results-dir', type=Path, required=True)
parser.add_argument('--data-dir', type=Path, required=True)
parser.add_argument('--output-dir', type=Path, required=True)
args = parser.parse_args()
P = args.data_dir
co = {k: pd.read_csv(args.harmonized_dir / (k + '_harmonized.csv')) for k in ['WAW-TACE-2', 'WAW-TACE', 'TCIA']}
names = {'WAW-TACE-2': 'WAW-TACE-2', 'WAW-TACE': 'WAW-TACE', 'TCIA': 'TCIA'}
groups = ['<65', '65-74', '75+']
def csv(name):
    return pd.read_csv(args.results_dir / name)
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
plt.rcParams.update({'font.family':'Tinos','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':9,'savefig.dpi':300})
F=args.output_dir;F.mkdir(parents=True,exist_ok=True)
colors=['#2166ac','#b35806','#1b7837']; styles=['-','--','-.']; labs=['<65','65–74','≥75']
def save(fig,n):
 p=F/(n+'.tif');fig.savefig(p,dpi=300,facecolor='white');plt.close(fig);im=Image.open(p).convert('RGB');im.save(p,compression='tiff_lzw',dpi=(300,300));print(n,im.size)
# Fig1
v=csv('unadjusted_repeat_counts.csv').set_index('group').loc[groups];fig,ax=plt.subplots(figsize=(4.8,3.4)); y=v.mean_count365 if 'mean_count365' in v else v.mean_cumulative_repeat365
ax.errorbar(range(3),y,yerr=[y-v.lo,v.hi-y],fmt='o',capsize=4,color=colors[0]); ax.set(xticks=range(3),xticklabels=labs,ylabel='Mean cumulative repeat TACE procedures',xlabel='Age (years)',ylim=(0,2.1));fig.tight_layout();save(fig,'Fig1')
# Fig2
v=csv('timing_adjusted.csv');a=csv('adjusted_repeat_counts.csv');a=a[(a.term=='age10')&a.analysis.isin(['direct_tumor','age_strat_censor'])];c=csv('conditional_censor.csv');rows=[('Primary analysis',*v.iloc[0][['difference_per_decade','lo','hi']]),('Direct tumor measures',*a[a.analysis=='direct_tumor'].iloc[0][['estimate_count_difference','lo','hi']]),('Age-stratified censoring',*a[a.analysis=='age_strat_censor'].iloc[0][['estimate_count_difference','lo','hi']]),('Covariate-dependent censoring',*c.iloc[0][['difference','lo','hi']])];rows += [(s,*v[v.window==w].iloc[0][['difference_per_decade','lo','hi']]) for s,w in [('Days 1–90','days1_90'),('Days 91–365','days91_365'),('Days 1–180','days1_180'),('Days 181–365','days181_365'),('Before transplantation','before_transplant365')]]
fig,ax=plt.subplots(figsize=(7,4.4));x=np.array([r[1:] for r in rows]);ax.errorbar(x[:,0],range(len(rows)),xerr=[x[:,0]-x[:,1],x[:,2]-x[:,0]],fmt='o',capsize=3,color=colors[0]);ax.axvline(0,color='gray',ls='--',lw=1);ax.set(yticks=range(len(rows)),yticklabels=[r[0] for r in rows],xlabel='Adjusted count difference per decade of age');ax.invert_yaxis();fig.tight_layout();save(fig,'Fig2')
# Competing events. source first transplant, death-first
zfu=zipfile.ZipFile(P/'follow_up_wawtace2.zip');print(zfu.namelist()); t=pd.read_csv(zfu.open(next(x for x in zfu.namelist() if x.endswith('follow_up_treatment_timeline.csv'))));m=co['WAW-TACE-2'].copy();tx=t[t.event_type=='liver_transplant'].groupby('patient_id').days_from_first_tace.min();m['tx']=m.id.map(tx);m['event']=np.where((m.tx.notna())&(m.tx<m.days),1,np.where(m.death==1,2,np.where(m.tx==m.days,1,0)));m['time']=np.where(m.event==1,m.tx,m.days)
def aj(d):
 s=1.;a=b=0.;times=[0];aa=[0];bb=[0]
 for t,g in d.groupby('time',sort=True):
  n=sum(d.time>=t);a+=s*sum(g.event==1)/n;b+=s*sum(g.event==2)/n;s*=1-sum(g.event!=0)/n;times.append(t);aa.append(a);bb.append(b)
 return np.array(times),np.array(aa),np.array(bb)
ci=csv('competing_risk_summary.csv');ci=ci[ci.transplant_first_ties==False];fig,axes=plt.subplots(2,1,figsize=(6.5,7.8));
for j,ax in enumerate(axes):
 for i,g in enumerate(groups):
  d=m[m.age_group==g];tt,a,b=aj(d); ax.step(tt,a if j==0 else b,where='post',color=colors[i],ls=styles[i],label=labs[i]);r=ci[(ci.group==g)&(ci.outcome==['transplant','death_before_transplant'][j])];r=r[~((r.lo==0)&(r.hi==0))];ax.errorbar(r.horizon,r.estimate,yerr=[r.estimate-r.lo,r.hi-r.estimate],fmt='none',color=colors[i],capsize=3,lw=1)
 ax.set(xlim=(0,760),ylim=(0,.7),xticks=[0,365,730],ylabel='Cumulative incidence',title=['A  Liver transplantation','B  Death before transplantation'][j]);ax.legend(loc='upper left',frameon=False);ax.set_xlabel('Days since first TACE',labelpad=3)
 # risk table outside axes
 for i,g in enumerate(groups):
  d=m[m.age_group==g];ax.text(-.14,-.21-i*.075,labs[i],transform=ax.transAxes,ha='left',va='center',fontsize=8)
  for h in [0,365,730]:ax.text(h,-.21-i*.075,str(sum(d.time>=h)),transform=ax.get_xaxis_transform(),ha='center',va='center',fontsize=8)
 ax.text(-.14,-.135,'At risk',transform=ax.transAxes,ha='left',fontsize=8)
fig.subplots_adjust(left=.20,right=.96,bottom=.15,top=.95,hspace=.85);save(fig,'Fig3')
# KM with log-log Greenwood
from scipy.stats import norm
def km(d):
 s=1.;v=0.;tt=[0];ss=[1];lo=[1];hi=[1]
 for t,g in d.groupby('days',sort=True):
  n=sum(d.days>=t);de=g.death.sum();s*=1-de/n
  if de and n>de:v+=de/(n*(n-de))
  if 0<s<1:
   y=np.log(-np.log(s));se=np.sqrt(v)/abs(np.log(s));l=np.exp(-np.exp(y+1.96*se));h=np.exp(-np.exp(y-1.96*se))
  else:l=h=s
  tt.append(t);ss.append(s);lo.append(l);hi.append(h)
 return np.array(tt),np.array(ss),np.array(lo),np.array(hi)
# vertical panels within max height 2625
fig,axes=plt.subplots(3,1,figsize=(6.7,8.6));
for j,(k,d) in enumerate(co.items()):
 ax=axes[j]
 for i,g in enumerate(groups):
  q=d[d.age_group==g];tt,s,l,h=km(q);ax.step(tt,s,where='post',color=colors[i],ls=styles[i],label=labs[i]);ax.fill_between(tt,l,h,step='post',color=colors[i],alpha=.13)
  ax.text(-.14,-.20-i*.095,labs[i],transform=ax.transAxes,ha='left',va='center',fontsize=8)
  for day in [0,365,730]:ax.text(day,-.20-i*.095,str(sum(q.days>=day)),transform=ax.get_xaxis_transform(),ha='center',va='center',fontsize=8)
 ax.text(-.14,-.11,'At risk',transform=ax.transAxes,ha='left',fontsize=8);ax.set(xlim=(0,760),ylim=(0,1.02),xticks=[0,365,730],ylabel='Overall survival',title=f'{"ABC"[j]}  {names[k]}');ax.set_xlabel('Recorded survival time (days)' if k=='TCIA' else 'Days since first TACE');ax.xaxis.set_label_coords(.5,-.53);ax.legend(loc='lower left',frameon=False,ncol=3)
fig.subplots_adjust(left=.19,right=.96,top=.965,bottom=.11,hspace=1.27);save(fig,'Fig4')
v=csv('age_spline.csv');fig,ax=plt.subplots(figsize=(5.2,3.7));ax.plot(v.age.to_numpy(),v.difference_vs70.to_numpy(),color=colors[0]);ax.fill_between(v.age.to_numpy(),v.lo.to_numpy(),v.hi.to_numpy(),color=colors[0],alpha=.2);ax.axhline(0,ls='--',color='gray');ax.set(xlabel='Age (years)',ylabel='Adjusted count difference versus age 70');fig.tight_layout();save(fig,'S2_Fig')

# S1 Fig: participant flow diagram
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
import zipfile,io
W,H=2100,1530
im=Image.new('RGB',(W,H),'white'); d=ImageDraw.Draw(im)
from matplotlib.font_manager import findfont, FontProperties
f=findfont(FontProperties(family='Liberation Sans')); b=findfont(FontProperties(family='Liberation Sans',weight='bold'))
reg=ImageFont.truetype(f,46); bold=ImageFont.truetype(b,48); head=ImageFont.truetype(b,52); small=ImageFont.truetype(f,40)
black='#222222'; gray='#5b5b5b'
def box(x,y,w,h,lines,fill='white'):
 d.rectangle((x,y,x+w,y+h),fill=fill,outline=black,width=4)
 heights=[d.textbbox((0,0),s,font=ft)[3]-d.textbbox((0,0),s,font=ft)[1] for s,ft in lines]
 hh=sum(heights)+15*(len(lines)-1); yy=y+(h-hh)/2
 for (s,ft),h1 in zip(lines,heights):
  bb=d.textbbox((0,0),s,font=ft); d.text((x+w/2-(bb[2]-bb[0])/2,yy-bb[1]),s,font=ft,fill=black); yy+=h1+15

def arrow(x,y,xx,yy):
 d.line((x,y,xx,yy),fill=gray,width=5)
 if xx==x: d.polygon([(xx,yy),(xx-13,yy-24),(xx+13,yy-24)],fill=gray)
 else: d.polygon([(xx,yy),(xx-24,yy-13),(xx-24,yy+13)],fill=gray)
# Panel A: only actual exclusions, no branching over text.
d.text((60,35),'A   Longitudinal treatment analysis',font=head,fill=black)
box(70,130,1050,172,[('WAW-TACE-2',bold),('204 clinical records',reg)])
box(70,430,1050,172,[('203 patients',bold),('Unadjusted recurrent-event analysis',reg)])
box(70,730,1050,172,[('200 patients',bold),('Primary adjusted recurrent-event analysis',reg)],'#f3f3f3')
for y1,y2,ex,lines in [(302,430,366,[('Excluded (n = 1)',bold),('Inconsistent treatment record',small)]),(602,730,666,[('Excluded (n = 3)',bold),('Missing adjustment covariates',small)])]:
 arrow(595,y1,595,y2); arrow(595,ex,1260,ex); box(1260,ex-78,765,156,lines)
d.line((60,975,2040,975),fill='#a0a0a0',width=3)
d.text((60,1015),'B   Cohort-specific adjusted survival analysis',font=head,fill=black)
for x,name,n,nn in [(65,'WAW-TACE-2',204,201),(735,'WAW-TACE',233,233),(1405,'HCC-TACE-Seg',105,105)]:
 box(x,1120,625,125,[(name,bold),(f'{n} records',small)])
 arrow(x+312,1245,x+312,1325)
 box(x,1325,625,125,[(f'{nn} patients analysed',reg)],'#f3f3f3')
# 542 records, nine overlaps reported in caption/manuscript, not falsely pooled.

im.save(F/'S1_Fig.tif', compression='tiff_lzw', dpi=(300,300))

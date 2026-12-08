"""Compute horizon-specific event-status completeness from WAW-TACE-2 original public files. Run in a folder containing both input files. Writes a new timestamped output."""
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import datetime, timezone
import zipfile
m=pd.read_csv("clinical_data_wawtace2.csv")
with zipfile.ZipFile("follow_up_wawtace2.zip") as z:
    t=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith("/follow_up_treatment_timeline.csv"))))
t=t.merge(m[["patient_id","survival_time","death"]],on="patient_id",validate="many_to_one")
t=t[t.days_from_first_tace.between(0,t.survival_time)]
tr=t[t.event_type.eq("liver_transplant")].groupby("patient_id").days_from_first_tace.min()
m["tx"]=m.patient_id.map(tr)
m["group"]=pd.cut(m.age,[-np.inf,65,75,np.inf],right=False,labels=["<65","65–74","75+"])
rows=[]
for g,d in m.groupby("group",observed=True):
    for h in [365,730]:
        event=d.tx.le(h)&d.tx.le(d.survival_time)&~(d.tx.eq(d.survival_time)&d.death.eq(1))
        known=event|d.survival_time.ge(h)|(d.death.eq(1)&d.survival_time.lt(h))
        rows.append([g,h,len(d),int(event.sum()),int(known.sum()),int((~known).sum())])
out=pd.DataFrame(rows,columns=["Age group","Day","N","Transplants","Known","Unknown"])
p=Path("transplant_status_completeness_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")+".csv")
with p.open("x") as f: out.to_csv(f,index=False)
print(out.to_string(index=False))

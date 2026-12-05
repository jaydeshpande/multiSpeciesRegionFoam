import os
_HERE = os.path.dirname(os.path.abspath(__file__))
import json, math, numpy as np, odcfd, rom, od_model as om
from scipy.optimize import brentq
exec(open('calib_rom.py').read().split('out={}')[0])
cal=json.load(open(_HERE+'/../results/calib_eta.json'))
res={}
for mm in ('1.0','2.29'):
    rows=cal[mm]['rows']; mmf=float(mm)
    loo=[]
    for i,(run,qf,Re,eta) in enumerate(rows):
        oth=[r for j,r in enumerate(rows) if j!=i]
        n,lc=np.polyfit(np.log([r[2] for r in oth]),np.log([r[3] for r in oth]),1)
        e=math.exp(lc)*Re**n
        tp=t_batch(qf,e,mmf); loo.append((run,qf,MEAS[run][1],tp))
        print('mm',mm,'LOO run',run,'Qf',qf,'t_meas',MEAS[run][1],'t_pred %.1f'%tp)
    # all-data fit: run 2 (Vs=375) and Fig.9 flux as hold-outs
    c,n=cal[mm]['c'],cal[mm]['n']
    def eta_of(qf): return c*shell_Re(qf)**n
    t2=t_batch(65,eta_of(65),mmf,Vs=375e-6)
    r9=t_batch(74,eta_of(74),mmf,Vw=250e-6,Vs=125e-6,target=0.0,tmax=1500,flux=True)
    fl=r9['etoh_removed_g']/0.18/1500
    print('mm',mm,'hold-out run2 (Vs=375) t_pred %.1f (meas 45); Fig9 flux %.4f (meas 0.025+-0.005)'%(t2,fl))
    res[mm]={'loo':loo,'run2':t2,'fig9_flux':fl,'c':c,'n':n}
json.dump(res,open(_HERE+'/../results/calib_loo.json','w'),indent=1)

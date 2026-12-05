import os
_HERE = os.path.dirname(os.path.abspath(__file__))
import json, math, numpy as np, odcfd, rom, od_model as om
from scipy.optimize import brentq
ex=json.load(open(_HERE+'/../results/val_all.json'))
MEAS={3:(65,45),4:(21,96),5:(40,66),6:(74,50)}
key={65:'U65',21:'U21',40:'U40',74:'U74'}
def t_batch(qf, eta, mm, Vw=375e-6, Vs=187.5e-6, target=11.5, tmax=6*3600, flux=False):
    d=dict(odcfd.DEFAULT); d.update(ex[key[qf]]['design']); d.update(V_w=Vw, V_s=Vs, abv_target=target)
    T=rom.transfer_table(d,[14.5,13.0,11.5],[0,7,14],eta_s=eta,mm=mm)
    r=odcfd.batch(d,T,dt=10.0,t_max=tmax)
    return r if flux else r['time_min']
def shell_Re(qf):
    d=dict(odcfd.DEFAULT); d.update(ex[key[qf]]['design'])
    rH,Ul,Us=odcfd.geometry(d); dh=2*(rH**2-d['r_o']**2)/d['r_o']
    mu=om.mu_wine(d['T'],om.gL_from_abv(14.5)); return 990*Us*dh/mu
out={}
for mm in (1.0, 2.29):
    rows=[]
    for run,(qf,tm) in sorted(MEAS.items()):
        eta=brentq(lambda e: t_batch(qf,e,mm)-tm, 1e-4, 1.0, xtol=1e-6)
        rows.append((run,qf,shell_Re(qf),eta))
        print('mm',mm,'run',run,'Qf',qf,'Re_s=%.3f'%shell_Re(qf),'eta_req=%.5f'%eta)
    Re=np.array([r[2] for r in rows]); et=np.array([r[3] for r in rows])
    n,lc=np.polyfit(np.log(Re),np.log(et),1); print('   fit eta = %.4f Re^%.3f'%(math.exp(lc),n))
    out[str(mm)]={'rows':rows,'n':n,'c':math.exp(lc)}
json.dump(out,open(_HERE+'/../results/calib_eta.json','w'),indent=1)

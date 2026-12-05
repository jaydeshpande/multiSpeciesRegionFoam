import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import lit_val as lv
# Diban 2008, Liqui-Cel Extra-Flow 2.5x8 X50: 1.4 m2 outer area; 220/300 um; L ~0.15 m
G=dict(n_fib=9950, ri=110e-6, ro=150e-6, L=0.149, phi=0.35, eps=0.40, tau=2.5, d_pore=0.04e-6)
# per-pass ethanol drops read from Fig. 5 (Qf/Qs = 0.58, 0.72, 0.33)
EXP={3:dict(abv=13.32,Qf=5.6e-6,Qs=9.6e-6,drop=2.40),4:dict(abv=12.88,Qf=5.4e-6,Qs=7.6e-6,drop=2.30),5:dict(abv=13.39,Qf=1.7e-6,Qs=5.0e-6,drop=5.30)}
LOSS={3:{"ethyl acetate":38.5,"isoamyl acetate":31.3,"isoamyl alcohol":24.2,"ethyl hexanoate":29.3,"ethyl octanoate":57.5,"linalool":24.6,"2-phenylethyl acetate":9.7,"2-phenylethanol":0.0},
      4:{"ethyl acetate":48.2,"isoamyl acetate":38.6,"isoamyl alcohol":23.9,"ethyl hexanoate":45.8,"ethyl octanoate":68.4,"linalool":30.3,"2-phenylethyl acetate":20.3,"2-phenylethanol":0.9},
      5:{"ethyl acetate":65.2,"isoamyl acetate":51.8,"isoamyl alcohol":50.9,"ethyl hexanoate":65.5,"ethyl octanoate":98.1,"linalool":41.8,"2-phenylethyl acetate":20.1,"2-phenylethanol":5.6}}
comps=list(LOSS[3])
res={}
for props in ("model","paper"):
    lv.use_properties(props, lv.H_D08)
    r={}
    d3=lv.module(**G, wine_side="shell", Qw=EXP[3]['Qf'], Qs=EXP[3]['Qs'], T=298.15)
    # calibrate one shell efficiency on Exp.3 ethanol, predict the rest
    eta=lv.fit_eta(lambda e: lv.single_pass_losses(d3,EXP[3]['abv'],[],e)['ethanol_drop_abv'], EXP[3]['drop'])
    eta_ideal=1.0
    print('==',props,'eta fitted on Exp3 ethanol = %.4f, Re_shell %.1f'%(eta, lv.shell_Re(d3,13.3)))
    for k,e in EXP.items():
        d=lv.module(**G, wine_side="shell", Qw=e['Qf'], Qs=e['Qs'], T=298.15)
        for lab,et in (("calibrated",eta),("ideal",eta_ideal)):
            p=lv.single_pass_losses(d,e['abv'],comps,et)
            r.setdefault(k,{})[lab]=p
            print(' Exp%d %-10s EtOH drop %.2f (meas %.1f) | '%(k,lab,p['ethanol_drop_abv'],e['drop'])+' '.join('%s %.0f/%.0f'%(c.split()[-1][:6],100*p[c],LOSS[k][c]) for c in comps))
    # error stats (calibrated, aroma)
    err=[100*r[k]['calibrated'][c]-LOSS[k][c] for k in EXP for c in comps]
    print('  aroma loss error (pts) calibrated: mean %+.1f, MAE %.1f, max %.1f'%(np.mean(err),np.mean(np.abs(err)),np.max(np.abs(err))))
    res[props]={'eta':eta,'runs':r,'err_pts':err}
lv.use_properties("model")
json.dump({'meas':LOSS,'exp':EXP,'geom':G,'sim':res},open(RES+'lit_D08.json','w'),indent=1,default=float)

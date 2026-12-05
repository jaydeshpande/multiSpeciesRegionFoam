import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import lit_val as lv, rom, od_model as om, odcfd
# Corona 2019 / Russo 2019: Liqui-Cel MiniModule 1.7x5.5 (same family as the Unizar 1x5.5 used for calibration)
G=dict(n_fib=5450, ri=110e-6, ro=150e-6, L=0.113, phi=0.45, eps=0.40, tau=2.5, d_pore=0.03e-6)
comps=["isoamyl acetate","ethyl hexanoate","ethyl octanoate","isoamyl alcohol","2-phenylethanol","ethyl acetate","2-phenylethyl acetate","linalool"]
meas={"isoamyl acetate":64,"ethyl hexanoate":77,"ethyl octanoate":94,"isoamyl alcohol":58,"2-phenylethanol":2,"ethyl acetate":70,"2-phenylethyl acetate":38}
cal=json.load(open(RES+'calib_eta.json'))
d=lv.module(**G, wine_side='shell', Qw=1.5e-3/60, Qs=0.5e-3/60, T=283.15)
Re=lv.shell_Re(d,13.2)
out={}
for mm in ('1.0','2.29'):
    eta=min(1,cal[mm]['c']*Re**cal[mm]['n'])
    orig=rom.per_pass
    rom.per_pass=lambda dd,c,aw,as_,**kw: orig(dd,c,aw,as_,**dict(kw,mm=float(mm)))
    lv.one_pass=lambda dd,c,aw,as_,e: rom.per_pass(dd,c,aw,as_,eta_s=e)
    b=lv.batch(d,1e-3,0.5e-3,13.23,40*60,comps,eta,dt=5.0)
    rom.per_pass=orig
    print('membrane x%s, eta(Re=%.1f)=%.4f: ethanol %.2f after 40 min (meas 8.31; closed-strip equilibrium 8.8)'%(mm,Re,eta,b['abv']))
    print('   aroma loss model/meas: '+' '.join('%s %.0f/%s'%(c,100*b['loss'][c],meas.get(c,'-')) for c in comps))
    out[mm]={'eta':eta,'abv':b['abv'],'loss':b['loss']}
# equilibrium upper bound on loss to a closed 0.5 L strip (paper partition coefficients where available)
print('closed-strip equilibrium bound on loss (Vs/Vw=0.5), using D08 measured H(wine)/H(water):')
for c,(hw,hwine) in lv.H_D08['H'].items():
    r=0.5*hwine/hw; print('   %-22s %.0f %%  (measured %s %%)'%(c,100*r/(1+r),meas.get(c,'-')))
json.dump({'meas':meas,'sim':out},open(RES+'lit_C19.json','w'),indent=1,default=float)

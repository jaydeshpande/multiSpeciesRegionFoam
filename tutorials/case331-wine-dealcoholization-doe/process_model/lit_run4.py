import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import lit_val as lv, rom
from functools import partial
# Diban 2013: Liqui-Cel 4x28 Extra-Flow X50, 19.3 m2, 32,500 fibres, 220/300 um, L 0.63 m, wine shell, 15 C
G=dict(n_fib=32500, ri=110e-6, ro=150e-6, L=0.63, phi=0.32, eps=0.40, tau=2.5, d_pore=0.04e-6)
RUNS={1:dict(wine='Xarelo',abv=11.5,Q=600/3.6e6,Vw=75e-3,Vs=50e-3,t=20*60,drop=1.4,loss={"isoamyl acetate":27,"ethyl hexanoate":37,"ethyl octanoate":28,"ethyl decanoate":24}),
      2:dict(wine='Garnacha',abv=13.9,Q=300/3.6e6,Vw=75e-3,Vs=35e-3,t=60*60,drop=4.6,loss={"isoamyl acetate":24,"ethyl hexanoate":36}),
      3:dict(wine='Tempranillo',abv=13.3,Q=350/3.6e6,Vw=75e-3,Vs=35e-3,t=60*60,drop=4.3,loss={"isoamyl alcohol":21,"ethyl hexanoate":20})}
P=json.load(open(RES+'lit_D08_fit2.json'))
res={}
for key in ('model_fit34','model_fit3'):
    eta,mm=P[key]['eta'],P[key]['mm']
    lv.use_properties('model')
    orig=rom.per_pass
    rom.per_pass=lambda d,c,aw,as_,**kw: orig(d,c,aw,as_,**dict(kw,mm=mm))
    lv.one_pass=lambda d,c,aw,as_,e: rom.per_pass(d,c,aw,as_,eta_s=e)
    print('== D08-fitted parameters (%s): eta %.3f, membrane x%.2f'%(key,eta,mm))
    for k,r in RUNS.items():
        d=lv.module(**G, wine_side='shell', Qw=r['Q'], Qs=r['Q'], T=288.15)
        comps=list(r['loss'])
        b=lv.batch(d,r['Vw'],r['Vs'],r['abv'],r['t'],comps,eta,dt=10.0)
        print('  Exp%d %-11s Re_sh %.1f  EtOH drop %.2f (meas %.1f) | '%(k,r['wine'],lv.shell_Re(d,r['abv']),r['abv']-b['abv'],r['drop'])+' '.join('%s %.0f/%.0f'%(c,100*b['loss'][c],r['loss'][c]) for c in comps))
        res.setdefault(key,{})[k]={'drop':r['abv']-b['abv'],'loss':b['loss'],'meas':r}
    rom.per_pass=orig
json.dump(res,open(RES+'lit_D13.json','w'),indent=1,default=float)

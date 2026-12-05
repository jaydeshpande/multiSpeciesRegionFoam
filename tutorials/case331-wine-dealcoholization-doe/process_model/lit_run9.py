import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
from scipy.optimize import minimize_scalar
import lit_val as lv, rom, od_model as om
P=json.load(open(RES+'lit_D08_fit2.json'))['model_fit34']; eta,mm=P['eta'],P['mm']
# Liguori: X50 micromodule
G=dict(n_fib=700, ri=100e-6, ro=150e-6, L=0.0152, phi=0.40, eps=0.40, tau=2.5, d_pore=0.04e-6)
def JL(T,qs,s):
    lv.set_T_slope(s)
    d=lv.module(**G, wine_side='shell', Qw=1.2/6e7, Qs=qs/6e7, T=T+273.15)
    p=rom.per_pass(d,'ethanol',10.0,0.0,eta_s=eta,mm=mm); lv.set_T_slope(1.0); return 1-p['a']
obs=[(35,1.2,0.031/0.028),(35,2.4,0.039/0.029),(15,2.4,0.032/0.029)]
def err(s): return sum((math.log(JL(T,q,s)/JL(20,q,s))-math.log(r))**2 for T,q,r in obs)
f=minimize_scalar(err,bounds=(0.0,1.2),method='bounded'); s_L=f.x
print('Liguori-fitted temperature slope factor s = %.2f (s=1 thermodynamic)'%s_L)
for T,q,r in obs: print('   T%d Qs%.1f exp %.2f  s=1: %.2f  s=fit: %.2f'%(T,q,r,JL(T,q,1)/JL(20,q,1),JL(T,q,s_L)/JL(20,q,s_L)))
# Varavuth 30->40 (PVDF lumen) with same s
GV=dict(n_fib=36, ri=0.325e-3, ro=0.5e-3, L=0.18, phi=0.57, eps=0.64, tau=2.0, d_pore=0.2e-6)
al=36*math.pi*0.325e-3**2; As=20.73e-6
def JV(T,s):
    lv.set_T_slope(s); d=lv.module(**GV, wine_side='lumen', Qw=0.4*al, Qs=0.5*As, T=T+273.15)
    p=rom.per_pass(d,'ethanol',13.0,0.0); lv.set_T_slope(1.0); return 1-p['a']
print('Varavuth J40/J30: exp 1.55, s=1 %.2f, s=%.2f %.2f, s=0.5 %.2f'%(JV(40,1)/JV(30,1),s_L,JV(40,s_L)/JV(30,s_L),JV(40,0.5)/JV(30,0.5)))
# D13 industrial (15 C) and Corona (10 C) ethanol with the fitted s
exec(open(_os.path.join(_HERE,'lit_run4.py')).read().split("P=json.load")[0].split("from functools")[0])
GD=dict(n_fib=32500, ri=110e-6, ro=150e-6, L=0.63, phi=0.32, eps=0.40, tau=2.5, d_pore=0.04e-6)
RUNS={1:(11.5,600/3.6e6,75e-3,50e-3,20*60,1.4),2:(13.9,300/3.6e6,75e-3,35e-3,3600,4.6),3:(13.3,350/3.6e6,75e-3,35e-3,3600,4.3)}
orig=rom.per_pass
rom.per_pass=lambda d,c,aw,as_,**kw: orig(d,c,aw,as_,**dict(kw,mm=mm))
lv.one_pass=lambda d,c,aw,as_,e: rom.per_pass(d,c,aw,as_,eta_s=e)
out={'s_L':s_L}
for s in (1.0,s_L,0.0):
    lv.set_T_slope(s); line=[]
    for k,(abv,Q,Vw,Vs,t,drop) in RUNS.items():
        d=lv.module(**GD, wine_side='shell', Qw=Q, Qs=Q, T=288.15)
        b=lv.batch(d,Vw,Vs,abv,t,["isoamyl acetate","ethyl hexanoate","isoamyl alcohol"],eta,dt=10.0)
        line.append('Exp%d drop %.2f/%.1f est-hex loss %.0f'%(k,abv-b['abv'],drop,100*b['loss']['ethyl hexanoate']))
    GC=dict(n_fib=5450, ri=110e-6, ro=150e-6, L=0.113, phi=0.45, eps=0.40, tau=2.5, d_pore=0.04e-6)
    d=lv.module(**GC, wine_side='shell', Qw=1.5e-3/60, Qs=0.5e-3/60, T=283.15)
    b=lv.batch(d,1e-3,0.5e-3,13.23,2400,[],eta,dt=5.0)
    line.append('Corona(10C, ExtraFlow params) abv %.2f/8.31'%b['abv'])
    print('s=%.2f: '%s+' | '.join(line)); lv.set_T_slope(1.0)
rom.per_pass=orig
json.dump(out,open(RES+'lit_Tslope.json','w'))

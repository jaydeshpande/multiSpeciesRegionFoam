import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
_P=__import__("json").load(open(RES+"lit_D08_fit2.json"))["model_fit34"]
import lit_val as lv, rom, od_model as om
# Varavuth 2009: PVDF 0.2 um, eps 0.64, 36 fibres 0.65/1.0 mm, L 0.18 m, packing 0.57; WINE IN LUMEN; co-current in paper (we use counter-current)
G=dict(n_fib=36, ri=0.325e-3, ro=0.5e-3, L=0.18, phi=0.57, eps=0.64, tau=2.0, d_pore=0.2e-6)
A=36*math.pi*1.0e-3*0.18   # outer area 0.0204 m2 (paper: 132 cm2 effective)
Aeff=132.26e-4
al=36*math.pi*0.325e-3**2; As=20.73e-6
def flux(vf,vs,T,eta=1.0,mm=1.0,abv=13.0):
    d=lv.module(**G, wine_side='lumen', Qw=vf*al, Qs=vs*As, T=T+273.15)
    p=rom.per_pass(d,'ethanol',abv,0.0,eta_s=eta,mm=mm)
    return vf*al*(1-p['a'])*om.gL_from_abv(abv)/Aeff*3600   # kg/m2/h
exp_T={30:0.95,35:None,40:1.47}; exp_vf={0.3:0.79,0.5:None,0.7:1.04}; exp_vs={0.1:0.82,0.7:1.01}
for lab,eta,mm in (("ideal films, DGM membrane",1.0,1.0),("X50-type deficit (Diban08 fit)",_P["eta"],_P["mm"])):
    print('==',lab)
    j30,j40=flux(0.4,0.5,30,eta,mm),flux(0.4,0.5,40,eta,mm)
    print('  T: J30 %.2f J40 %.2f  ratio %.2f (exp 1.55, 0.95->1.47)'%(j30,j40,j40/j30))
    a,b=flux(0.3,0.4,30,eta,mm),flux(0.7,0.4,30,eta,mm); print('  feed velocity 0.3->0.7: %.2f->%.2f ratio %.2f (exp 1.32, 0.79->1.04 EtOH soln)'%(a,b,b/a))
    a,b=flux(0.4,0.1,30,eta,mm),flux(0.4,0.7,30,eta,mm); print('  strip velocity 0.1->0.7: %.2f->%.2f ratio %.2f (exp 1.23, 0.82->1.01)'%(a,b,b/a))

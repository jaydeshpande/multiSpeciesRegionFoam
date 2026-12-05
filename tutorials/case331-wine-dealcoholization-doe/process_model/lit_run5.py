import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import lit_val as lv, rom, od_model as om
# Liguori 2013 micromodule 0.5x1 (Celgard X50 PP): 700 fibres 200/300 um, 100 cm2 -> L 1.52 cm; wine shell, single pass
G=dict(n_fib=700, ri=100e-6, ro=150e-6, L=0.0152, phi=0.40, eps=0.40, tau=2.5, d_pore=0.04e-6)
rows=[(15,10,1.2,1.2,0.010),(15,10,1.2,2.4,0.032),(20,10,1.2,1.2,0.028),(20,10,1.2,2.4,0.029),(20,10,1.2,3.6,0.017),(20,10,1.2,5.6,0.019),
      (20,10,2.4,2.4,0.026),(20,10,2.4,5.6,0.022),(20,10,2.4,8.6,0.025),(20,10,0.6,2.4,0.026),(20,10,1.2,2.4,0.029),(20,10,3.6,2.4,0.026),
      (20,10,5.6,2.4,0.032),(20,12.5,1.2,2.4,0.032),(20,15,1.2,2.4,0.031),(35,10,1.2,1.2,0.031),(35,10,1.2,2.4,0.039)]
P=json.load(open(RES+'lit_D08_fit2.json'))['model_fit34']
eta,mm=P['eta'],P['mm']
out=[]
A=700*math.pi*300e-6*0.0152
for T,c,qf,qs,jexp in rows:
    d=lv.module(**G, wine_side='shell', Qw=qf/6e7, Qs=qs/6e7, T=T+273.15)
    p=rom.per_pass(d,'ethanol',c,0.0,eta_s=eta,mm=mm)
    J=qf/6e7*(1-p['a'])*om.gL_from_abv(c)/A   # g/m2/s (kg/m3 * m3/s / m2 = kg/m2/s ... gL = kg/m3)
    J*=1000
    out.append((T,c,qf,qs,jexp,J))
for o in out: print('T %2d C %4.1f Qf %.1f Qs %.1f  Jexp %.3f  Jmodel %.3f  ratio %.2f'%(o[0],o[1],o[2],o[3],o[4],o[5],o[5]/o[4]))
r=np.array([o[5]/o[4] for o in out if not (o[0]==15 and o[3]==1.2)])
print('model/exp (excluding the 15C/1.2 outlier): median %.2f, range %.2f-%.2f'%(np.median(r),r.min(),r.max()))
# temperature ratios at Qf 1.2
for qs in (1.2,2.4):
    e={o[0]:o for o in out if o[2]==1.2 and o[3]==qs and o[1]==10}
    print('Qs %.1f: J(35)/J(20) exp %.2f model %.2f ; J(15)/J(20) exp %.2f model %.2f'%(qs,e[35][4]/e[20][4],e[35][5]/e[20][5],e[15][4]/e[20][4],e[15][5]/e[20][5]))
json.dump(out,open(RES+'lit_L13.json','w'),indent=1)

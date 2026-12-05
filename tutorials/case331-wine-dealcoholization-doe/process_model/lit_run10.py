import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, numpy as np
_P=__import__("json").load(open(RES+"lit_D08_fit2.json"))["model_fit34"]
import odcfd, rom, doe_eval as de
from analysis import strat_B
ex=json.load(open(DAT+'doe_extract.json')); prior=de.load_prior()
res={}
for k in ("DL07","DS07","DL24","DS24","DL16"):
    v=ex[k]; d=dict(odcfd.DEFAULT); d.update(v["design"])
    lev=[d["abv0"],0.5*(d["abv0"]+d["abv_target"]),d["abv_target"]]
    Tc=odcfd.transfer({"fo":v["fo"]},{"design":v["design"]}); anc=de.anchors(d,Tc,prior)
    T=rom.transfer_table(d,lev,[0.0,5.0],eta_s=_P["eta"],anchor=anc,mm=_P["mm"])
    A=de.responses(v["design"],T,"A"); B=de.responses(v["design"],T,"B")
    m={}
    for sp in (0.5,1,2,3,5):
        for lk in (0,0.02,0.05,0.1,0.2,1.0):
            m["%g/%g"%(sp,lk)]=strat_B(v["design"],T,leak=lk,regen_abv=sp)
    m["pre@target,0.05,sp3"]=strat_B(v["design"],T,leak=0.05,regen_abv=3,preload_abv=d["abv_target"])
    res[k]={"A":A,"B":B,"map":m,"values":{q:v["design"].get(q) for q in ("T","phi","wine_side")}}
    print(k,'A: est %.3f t %.2f h m2h %.1f usd %.3f | B(0.5): est %.3f t %.2f usd %.3f'%(A['esters'],A['time_h'],A['m2h_per_hL'],A['usd_per_hL'],B['esters'],B['time_h'],B['usd_per_hL']))
    for sp in (0.5,2,3,5):
        print('   sp %g: '%sp+' '.join('leak %g %.3f'%(lk,m["%g/%g"%(sp,lk)]['esters']) for lk in (0,0.02,0.05,0.1,1.0))+'  t=%.2f h'%m["%g/0.05"%sp]['time_h'], ' lin %.3f ac %.3f ia %.3f pe %.3f'%tuple(m["%g/0.05"%sp][q] for q in ('linalool','acetaldehyde','isoamyl_alcohol','phenylethanol')))
    print('   preload@target sp3 leak .05: %.3f'%m["pre@target,0.05,sp3"]['esters'])
json.dump(res,open(RES+'lit_recalc.json','w'),indent=1,default=float)

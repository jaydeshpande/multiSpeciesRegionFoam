import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
_P=__import__("json").load(open(RES+"lit_D08_fit2.json"))["model_fit34"]
import odcfd, rom, doe_eval as de
ex=json.load(open(DAT+'doe_extract.json'))
prior=de.load_prior()
res={}
for k in ("DL24","DS24","DL07","DS07","DL02","DS02"):
    v=ex[k]; d=dict(odcfd.DEFAULT); d.update(v["design"])
    lev=[d["abv0"],0.5*(d["abv0"]+d["abv_target"]),d["abv_target"]]
    Tc=odcfd.transfer({"fo":v["fo"]},{"design":v["design"]}); anc=de.anchors(d,Tc,prior)
    row={}
    for lab,eta,mm in (("ParallelFlow (Unizar cal.)",de.eta_module(d),1.0),("ParallelFlow mm2.29",min(1,0.009286*de.shell_Re(d)**0.979),2.29),("ExtraFlow (Diban08 cal.)",_P["eta"],_P["mm"])):
        T=rom.transfer_table(d,lev,[0.0,5.0],eta_s=eta,anchor=anc,mm=mm)
        row[lab]={s:de.responses(v["design"],T,s) for s in "AB"}
    res[k]=row
    print(k, ' | '.join('%s: A est %.3f t %.2fh, B est %.3f, usd %.2f'%(lab,r['A']['esters'],r['A']['time_h'],r['B']['esters'],r['B']['usd_per_hL']) for lab,r in row.items()))
json.dump(res,open(RES+'lit_moduletype.json','w'),indent=1,default=float)

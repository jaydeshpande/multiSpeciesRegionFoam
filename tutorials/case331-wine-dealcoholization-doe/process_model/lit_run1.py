import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import lit_val as lv, od_model as om, odcfd
R=8.314
out={}
# 1. partition coefficients: model vs papers (H in Pa m3/mol)
rows=[]
for tab,name in ((lv.H_D08,'D08 25C'),(lv.H_D13,'D13 15C')):
    T=tab['T']; g13=om.gL_from_abv(13.0)
    for c,(hw,hwine) in tab['H'].items():
        sp=odcfd.sp_of(c)
        mw=lv._ORIG_KAW(sp,T,0.0)*R*T; mwine=lv._ORIG_KAW(sp,T,g13)*R*T
        rows.append((name,c,hw,mw,hwine,mwine))
        print('%-8s %-22s water: paper %7.2f model %7.2f (x%.2f) | wine: paper %7.2f model %7.2f (x%.2f) | wine/water paper %.2f model %.2f'%(name,c,hw,mw,mw/hw,hwine,mwine,mwine/hwine,hwine/hw,mwine/mw))
sp=odcfd.sp_of('ethanol'); print('ethanol H model %.3f (Snider-Dawson 0.53)'%(lv._ORIG_KAW(sp,298.15,0)*R*298.15))
out['partition']=rows
json.dump(out,open(RES+'lit_partition.json','w'),indent=1)

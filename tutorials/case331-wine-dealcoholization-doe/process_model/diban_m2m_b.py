import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, diban as db
base=db.D13['DKn_EtOH']
out={}
for lab,f in (('as published (D_Kn = 7.7e-7)',1.0),('eps/tau applied twice (x0.16)',0.16)):
    db.D13['DKn_EtOH']=base*f
    K,Hf,Hs,sh=db.diban_K('ethanol',300,300)
    line=['R_G(300/300) %.2e s/m'%(1/(K*Hf))]
    o={}
    for k,r in db.D13['runs'].items():
        w,s,h=db.diban_batch([],r['abv'],{},r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'],record=range(5,61,5))
        o[k]={'wine':w['ethanol'],'strip':s['ethanol'],'hist':{t:(v[0]['ethanol'],v[1]['ethanol']) for t,v in h.items()}}
        line.append('Exp%d %.2f/%.2f strip %.2f/%.1f'%(k,w['ethanol'],r['final_sim']['ethanol'],s['ethanol'],db.D13['fig3_sim_end'][k][1]))
    w,s,_=db.diban_batch([],14.4,{},1000,300,1000,500,300,pH=3)
    line.append('Fig7 %.2f/12.25'%w['ethanol']); o['fig7']=w['ethanol']
    print('%-32s '%lab+' | '.join(line)); out[lab]=o
db.D13['DKn_EtOH']=base
json.dump(out,open(RES+'diban_m2m_ethanol.json','w'),indent=1,default=float)

import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, numpy as np, diban as db
res={}
# 1) ethanol resistance budget vs the paper (R_G 3.4-3.7e5 s/m; membrane 75-80 %, strip 15-20 %, feed ~5 %)
for qf,qs in ((300,300),(1000,300),(300,1000),(1000,1000)):
    K,Hf,Hs,sh=db.diban_K('ethanol',qf,qs)
    print('EtOH Qf %4d Qs %4d: R_G=%.2e s/m  shares feed/mem/strip %.2f/%.2f/%.2f'%(qf,qs,1/(K*Hf),*sh))
K,Hf,Hs,sh=db.diban_K('ethyl hexanoate',300,300); print('EH  (300/300, Table-5 H): R_liq=%.2e s/m shares %.2f/%.2f/%.2f  [paper: R_G 7.7e3, strip 57-63 %%, feed <10 %%]'%(1/(K*Hf),*sh))
# 2) reproduce the published simulations with two partition-coefficient sets
D08pairs={c:(v[1],v[0]) for c,v in db.D08['H'].items()}   # (Hf wine, Hs water) at 25 C
D08pairs['ethyl decanoate']=None
for Hset in ('table5','d08'):
    print('== partition set:',Hset)
    out={}
    for k,r in db.D13['runs'].items():
        comps=list(r['init'])
        kw={}
        if Hset=='d08':
            # compounds without a 2008 value keep Table 5
            Cw,Cs,_=None,None,None
        pairs={c:(D08pairs.get(c) if Hset=='d08' else None) for c in comps}
        # run per compound so each can carry its own H pair
        Cw={}; Cs={}
        for c in comps+['ethanol']:
            if c=='ethanol': continue
            w,s,_=db.diban_batch([c],r['abv'],r['init'],r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'],Hpair=pairs[c]) if pairs[c] else db.diban_batch([c],r['abv'],r['init'],r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'])
            Cw[c],Cs[c]=w[c],s[c]
        w,s,_=db.diban_batch([],r['abv'],{},r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'])
        Cw['ethanol'],Cs['ethanol']=w['ethanol'],s['ethanol']
        line=['EtOH %.2f/%.2f (paper sim), strip %.2f/%.1f'%(Cw['ethanol'],r['final_sim']['ethanol'],Cs['ethanol'],db.D13['fig3_sim_end'][k][1])]
        for c in comps:
            ps=db.D13['fig4_sim_end'].get((k,c))
            line.append('%s %.3g/%.3g'%(c,Cw[c],r['final_sim'][c])+(' strip %.3g/%.3g'%(Cs[c],ps[1]) if ps else ''))
        print('  Exp%d '%k+' | '.join(line)); out[k]={'wine':Cw,'strip':Cs}
    # Fig 7 industrial scenario
    f=db.D13['fig7']
    w,s,_=db.diban_batch(['isoamyl acetate','ethyl hexanoate'],f['abv0'],{'isoamyl acetate':0.25,'ethyl hexanoate':0.14},1000,300,1000,500,300,pH=3,
                         **({} if Hset=='table5' else {}))
    if Hset=='d08':
        wi,si,_=db.diban_batch(['isoamyl acetate'],f['abv0'],{'isoamyl acetate':0.25},1000,300,1000,500,300,pH=3,Hpair=D08pairs['isoamyl acetate'])
        we,se,_=db.diban_batch(['ethyl hexanoate'],f['abv0'],{'ethyl hexanoate':0.14},1000,300,1000,500,300,pH=3,Hpair=D08pairs['ethyl hexanoate'])
        w={'ethanol':w['ethanol'],'isoamyl acetate':wi['isoamyl acetate'],'ethyl hexanoate':we['ethyl hexanoate']}
    print('  Fig7 300 min: EtOH %.2f (paper 12.25) IA loss %.0f%% (paper 19 %% curve / 18 %% text) EH loss %.0f%% (paper 18 %% curve / 19 %% text)'%(w['ethanol'],100*(1-w['isoamyl acetate']/0.25),100*(1-w['ethyl hexanoate']/0.14)))
    out['fig7']=w; res[Hset]=out
json.dump(res,open(RES+'diban_m2m.json','w'),indent=1,default=float)

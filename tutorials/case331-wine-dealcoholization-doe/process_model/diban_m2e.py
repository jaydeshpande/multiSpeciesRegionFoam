import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
import diban as db, lit_val as lv, rom, od_model as om
P=json.load(open(RES+'lit_D08_fit2.json'))['model_fit34']; ETA,MM=P['eta'],P['mm']
orig=rom.per_pass
def pp(d,c,aw,as_,**kw): return orig(d,c,aw,as_,**dict(kw,mm=MM))
out={'eta':ETA,'mm':MM}
# ---------------------------------------------------------------- Diban 2008
G8=dict(n_fib=9950, ri=110e-6, ro=150e-6, L=0.149, phi=0.35, eps=0.40, tau=2.5, d_pore=0.04e-6)
print('== Diban 2008 (once-through, 25 C). Calibration used Exp 3-4 only; Exp 1, 2, 5 and the real wine are hold-outs.')
d8={}
for props in ('model','paper'):
    lv.use_properties(props, lv.H_D08)
    for k,r in db.D08['runs'].items():
        d=lv.module(**G8, wine_side='shell', Qw=r['Qf'], Qs=r['Qs'], T=298.15)
        p=pp(d,'ethanol',r['abv'],0.0,eta_s=ETA)
        drop=r['abv']*(1-p['a'])
        e={'drop_model':drop,'drop_exp':db.d08_drop(k) if r['kG'] else 2.05}
        if k in db.D08['loss']:
            e['loss']={c:100*(1-pp(d,c,r['abv'],0.0,eta_s=ETA)['a']) for c in db.D08['loss'][k]}
            # overall K_G^i implied by the model, via the paper's Eq. 10 (same H, flows, area)
            KG={}
            for c,L in e['loss'].items():
                Hf,Hs=db.D08['H'][c]; Mi=odc_M=om.SPECIES[om.IDX[c]].M*1e3
                x=1-L/100; alpha=Hs*(r['Qf']/r['Qs'])
                # Eq. 10 with C_s(L)=0 inlet: K = -Qf M/(A (Hf-alpha)) ln[Hf x /(alpha x + (Hf-alpha))]  (Qf in kg/s ~ m3/s*1000)
                arg=Hf*x/(alpha*x+(Hf-alpha))
                KG[c]=-(r['Qf']*1000*Mi/1000)/(1.4*(Hf-alpha))*math.log(arg) if 0<arg<1 else float('nan')
            e['KG']=KG
        d8.setdefault(props,{})[str(k)]=e
    lv.use_properties('model')
for k in db.D08['runs']:
    e=d8['model'][str(k)]
    line='  Exp %-5s ethanol drop/pass: model %.2f, measured %.2f %%v/v'%(k,e['drop_model'],e['drop_exp'])
    if 'loss' in e:
        m=db.D08['loss'][k]; err=[e['loss'][c]-m[c] for c in m]
        line+=' | aroma loss model/meas: '+', '.join('%s %.0f/%.0f'%(c.split()[-1][:7],e['loss'][c],m[c]) for c in m)+' | MAE %.1f pts'%np.mean(np.abs(err))
    print(line)
out['D08']=d8
# Data consistency: Fig. 6 strip-side mass balance (Exp 4)
r4=db.D08['runs'][4]; q=r4['Qs']/r4['Qf']
mb={c:(v[2]*q)/(v[0]-v[1]) if v[0]!=v[1] else float('nan') for c,v in db.D08['fig6'].items()}
print('  D08 Exp4 data: strip gain / wine loss =',{c.split()[-1]:round(x,2) for c,x in mb.items() if abs(x)<50})
out['D08_massbalance']=mb
# ---------------------------------------------------------------- Diban 2013
G13=dict(n_fib=32500, ri=110e-6, ro=150e-6, L=0.63, phi=0.32, eps=0.40, tau=2.5, d_pore=0.04e-6)
rom.per_pass=pp
lv.one_pass=lambda d,c,aw,as_,e: rom.per_pass(d,c,aw,as_,eta_s=e)
def rmse(sim,exp): return math.sqrt(np.mean([(sim[t]-exp[t])**2 for t in exp]))
print('== Diban 2013 (industrial 19.3 m2, recirculated, 15 C): ethanol RMSE over the digitised series (%v/v)')
d13={}
variants=[('this model (thermodynamic T-dependence)',1.0,293.15),('this model, volatility held at 25 C (as Diban)',0.0,298.15)]
for lab,s,Tr in variants:
    lv.set_T_slope(s,Tref=Tr); res={}
    for k,r in db.D13['runs'].items():
        d=lv.module(**G13, wine_side='shell', Qw=r['Q']/3.6e6, Qs=r['Q']/3.6e6, T=288.15)
        comps=list(r['init'])
        Cw={'ethanol':r['abv'],**{c:1.0 for c in comps}}; Cs={c:0.0 for c in Cw}
        # time-resolved run with snapshots every 5 min
        hist={0:(r['abv'],0.0)}; t=0; dt=10.0; cache={}
        while t<r['t']*60-1e-9:
            key=(round(Cw['ethanol'],2),round(Cs['ethanol'],2))
            if key not in cache: cache[key]={c:lv.one_pass(d,c,key[0],key[1],ETA) for c in Cw}
            for c,m in cache[key].items():
                wo=m['a']*Cw[c]+m['b']*Cs[c]; so=m['c']*Cw[c]+m['d']*Cs[c]
                Cw[c]+=dt*r['Q']/3.6e6/(r['Vw']/1e3)*(wo-Cw[c]); Cs[c]+=dt*r['Q']/3.6e6/(r['Vs']/1e3)*(so-Cs[c])
            t+=dt
            if abs(t%300)<1e-6: hist[int(t/60)]=(Cw['ethanol'],Cs['ethanol'])
        exp=db.D13['fig3'][k]
        rw=rmse({t:hist[t][0] for t in exp},{t:v[0] for t,v in exp.items()}); rs=rmse({t:hist[t][1] for t in exp},{t:v[1] for t,v in exp.items()})
        aro={c:(Cw[c]*r['init'][c],Cs[c]*r['init'][c]) for c in comps}
        res[k]={'hist':hist,'rmse_wine':rw,'rmse_strip':rs,'aroma_end':aro}
    lv.set_T_slope(1.0)
    print('  %-48s '%lab+' | '.join('Exp%d wine %.2f strip %.2f (end %.2f/%.2f vs %.2f/%.2f)'%(k,v['rmse_wine'],v['rmse_strip'],v['hist'][max(v['hist'])][0],v['hist'][max(v['hist'])][1],*db.D13['fig3'][k][max(db.D13['fig3'][k])]) for k,v in res.items()))
    d13[lab]=res
# Diban's own model (re-implemented; membrane factor 0.20 recovered from their published simulations; D08 partition ratios)
base=db.D13['DKn_EtOH']; db.D13['DKn_EtOH']=base*0.20; res={}
D08pairs={c:(v[1],v[0]) for c,v in db.D08['H'].items()}
for k,r in db.D13['runs'].items():
    w,s,h=db.diban_batch([],r['abv'],{},r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'],record=range(5,61,5))
    hist={int(t):(v[0]['ethanol'],v[1]['ethanol']) for t,v in h.items()}
    exp=db.D13['fig3'][k]
    aro={}
    for c in r['init']:
        hp=D08pairs.get(c)
        ww,ss,_=db.diban_batch([c],r['abv'],r['init'],r['Q'],r['Q'],r['Vw'],r['Vs'],r['t'],pH=r['pH'],**({'Hpair':hp} if hp else {}))
        aro[c]=(ww[c],ss[c])
    res[k]={'hist':hist,'rmse_wine':rmse({t:hist[t][0] for t in exp},{t:v[0] for t,v in exp.items()}),'rmse_strip':rmse({t:hist[t][1] for t in exp},{t:v[1] for t,v in exp.items()}),'aroma_end':aro}
db.D13['DKn_EtOH']=base
print('  %-48s '%"Diban's model (re-implemented)"+' | '.join('Exp%d wine %.2f strip %.2f'%(k,v['rmse_wine'],v['rmse_strip']) for k,v in res.items()))
d13["Diban model"]=res
# aroma end-points: both tanks
print('== Diban 2013 aroma at end of run, wine/strip (mg/L): measured | this model | Diban model')
for (k,c),(we,se) in db.D13['fig4_exp_end'].items():
    a=d13[variants[0][0]][k]['aroma_end'][c]; b=d13["Diban model"][k]['aroma_end'][c]
    print('  Exp%d %-16s %.3g/%.3g | %.3g/%.3g | %.3g/%.3g   (loss %% meas %.0f, model %.0f, Diban %.0f)'%(k,c,we,se,a[0],a[1],b[0],b[1],100*(1-we/db.D13['runs'][k]['init'][c]),100*(1-a[0]/db.D13['runs'][k]['init'][c]),100*(1-b[0]/db.D13['runs'][k]['init'][c])))
# ethanol mass balance in the data
for k in (2,3):
    r=db.D13['runs'][k]; e=db.D13['fig3'][k][60]
    print('  D13 Exp%d data: strip gain / wine loss = %.2f'%(k,(e[1]*r['Vs'])/((r['abv']-e[0])*r['Vw'])))
out['D13']=d13
rom.per_pass=orig
json.dump(out,open(RES+'diban_m2e.json','w'),indent=1,default=lambda o: str(o))

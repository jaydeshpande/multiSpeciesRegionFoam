import os as _os
_HERE=_os.path.dirname(_os.path.abspath(__file__))
RES=_os.path.join(_HERE,'..','results','')
DAT=_os.path.join(_HERE,'..','data','')
import json, math, numpy as np
from scipy.optimize import least_squares
import lit_val as lv, rom
exec(open(_os.path.join(_HERE,'lit_run2.py')).read().split("comps=list")[0])   # G, EXP, LOSS
comps=list(LOSS[3])
def run(k, eta, mm, props_tab=lv.H_D08):
    e=EXP[k]; d=lv.module(**G, wine_side="shell", Qw=e['Qf'], Qs=e['Qs'], T=298.15)
    p=rom.per_pass(d,"ethanol",e['abv'],0.0,eta_s=eta,mm=mm); out={'drop':e['abv']*(1-p['a'])}
    for c in comps: out[c]=1-rom.per_pass(d,c,e['abv'],0.0,eta_s=eta,mm=mm)['a']
    return out
res={}
for props in ("model","paper"):
    lv.use_properties(props, lv.H_D08)
    def resid(x, ks):
        eta,mm=math.exp(x[0]),math.exp(x[1]); r=[]
        for k in ks:
            o=run(k,eta,mm)
            r.append((o['drop']-EXP[k]['drop'])/0.2)          # ethanol: +-0.2 %v/v
            r+= [(100*o[c]-LOSS[k][c])/5.0 for c in comps if c not in ('2-phenylethanol',)]   # aroma: +-5 pts
        return r
    for fitset in ([3],[3,4]):
        f=least_squares(resid,[math.log(0.1),0.0],args=(fitset,),bounds=([math.log(1e-3),math.log(0.2)],[0,math.log(50)]))
        eta,mm=math.exp(f.x[0]),math.exp(f.x[1])
        print('== %s  fit on Exp%s: eta_shell %.3f, membrane resistance x%.2f'%(props,fitset,eta,mm))
        for k in EXP:
            o=run(k,eta,mm)
            err=[100*o[c]-LOSS[k][c] for c in comps]
            print('  Exp%d EtOH %.2f/%.1f | '%(k,o['drop'],EXP[k]['drop'])+' '.join('%s %.0f/%.0f'%(c.split()[-1][:6],100*o[c],LOSS[k][c]) for c in comps)+' | MAE %.1f'%np.mean(np.abs(err)))
        res['%s_fit%s'%(props,''.join(map(str,fitset)))]={'eta':eta,'mm':mm,'pred':{k:run(k,eta,mm) for k in EXP}}
    # shares at Exp3 optimum
    e=EXP[3]; d=lv.module(**G, wine_side="shell", Qw=e['Qf'], Qs=e['Qs'], T=298.15)
    for c in ('ethanol','isoamyl acetate','linalool'):
        print('   resistance shares wine/membrane/strip', c, ['%.2f'%s for s in rom.films(d,c,13.3,0.0,eta_s=eta,mm=mm)[3]])
lv.use_properties("model")
json.dump(res,open(RES+'lit_D08_fit2.json','w'),indent=1,default=float)

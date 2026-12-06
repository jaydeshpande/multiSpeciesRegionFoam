"""lit_water.py : literature study 5 - water back-flux at the start of the Esteras-Saz 2021 runs.

Wine at 14.5 % v/v has a water activity below one, so water moves from a water strip into the
wine through the pore gas. Its flux is set by the membrane alone (liquid films are negligible
for the solvent). Compared with the measured ethanol flux (0.028-0.041 g/m2/s at the start,
Esteras-Saz Fig. 7), whose strip-weight and chromatographic values agree within ~20 %."""
import math, json
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
RES = _os.path.join(_HERE, '..', 'results', '')
import od_model as om, odcfd, es21 as E

d = E.design(65, 187.5)
T, ri, ro = d["T"], d["r_i"], d["r_o"]
aw_w = om.water_activity(om.gL_from_abv(14.5))
W = om.Sp("water", 0, 0, 0.018015, 18.9, 13.1, 1, 0, "")
km_gas = odcfd.membrane_Deff(W, T, d["d_pore"], d["eps"], d["tau"], "air") / (ri * math.log(ro / ri))
out = {"aw_wine": aw_w}
for mm, active in ((1.0, 1.0), (2.5, 0.5)):
    Nw = km_gas / mm * om.psat_water(T) * (1.0 - aw_w) / (8.314 * T)          # mol/m2/s, inner area
    Jw = Nw * 0.018015 * 1e3 * (2 * math.pi * ri * d["L"] * d["n_fib"]) * active / E.AREA   # g/s per 0.18 m2
    out["membrane_x%g_active_%g" % (mm, active)] = Jw
    print("membrane x%.1f, active fraction %.1f: water into the wine %.4f g/m2/s (ethanol measured 0.028-0.041)" % (mm, active, Jw))
json.dump(out, open(RES + "lit_water.json", "w"), indent=1)

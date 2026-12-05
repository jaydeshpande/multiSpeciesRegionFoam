"""analysis2.py <doe_extract.json> <out.json>
(a) aroma-locked loop: regenerator set-point x selectivity map at four design points
(b) sensitivity of module-scale results to the shell maldistribution efficiency eta (x0.5, x2)
"""
import json, sys
import numpy as np
import odcfd, rom, doe_eval as de
from analysis import tables, strat_B

ex = json.load(open(sys.argv[1])); out = {"setpoint_map": {}, "eta_sens": {}}
SP = [0.5, 1.0, 2.0, 3.0, 5.0]; LK = [0.0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
for k in ("DL07", "DL24", "DS07", "DS24"):
    d, Tc, Tm = tables(ex[k])
    m = {}
    for sp in SP:
        for lk in LK:
            m["%g/%g" % (sp, lk)] = strat_B(ex[k]["design"], Tm, leak=lk, regen_abv=sp)
    out["setpoint_map"][k] = m
    # eta sensitivity
    eta = de.eta_module(d)
    lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
    anchor = de.anchors(d, Tc)
    es = {}
    for lab, e in (("ideal", 1.0), ("eta_x2", min(1.0, 2 * eta)), ("eta", eta), ("eta_x0.5", 0.5 * eta)):
        T = Tc if lab == "ideal" else rom.transfer_table(d, lev, [0.0, 5.0], eta_s=e, anchor=anchor)
        es[lab] = {"A": de.responses(ex[k]["design"], T, "A"), "B": de.responses(ex[k]["design"], T, "B"), "eta": e}
    out["eta_sens"][k] = es
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
for k, m in out["setpoint_map"].items():
    print(k)
    print("  sp\\leak " + " ".join("%6g" % l for l in LK))
    for sp in SP:
        print("  %4g ret " % sp + " ".join("%6.3f" % m["%g/%g" % (sp, l)]["esters"] for l in LK) + "  t=%.2fh" % m["%g/0" % sp]["time_h"])
for k, es in out["eta_sens"].items():
    print(k, {lab: ("eta=%.3f usd=%.3f estB=%.3f estA=%.3f t=%.2f" % (v["eta"], v["B"]["usd_per_hL"], v["B"]["esters"], v["A"]["esters"], v["B"]["time_h"])) for lab, v in es.items()})

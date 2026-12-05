"""mesh_conf.py <doe_extract> <mesh_extract> <conf_extract> <conf_table> <doe_eval> <out>
(1) coarse vs medium mesh: per-pass transfer and batch responses
(2) confirmation runs off the DoE grid: CFD-evaluated responses vs quadratic-surface predictions"""
import json, sys, numpy as np
import odcfd, rom, doe_eval as de
from analysis import surf

ex, mx, cx = (json.load(open(p)) for p in sys.argv[1:4])
ctab = json.load(open(sys.argv[4])); ev = json.load(open(sys.argv[5]))
out = {"mesh": {}, "conf": {}}


def evaluate(v):
    d = dict(odcfd.DEFAULT); d.update(v["design"])
    Tc = odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]})
    anchor = de.anchors(d, Tc)
    lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
    Tm = rom.transfer_table(d, lev, [0.0, 5.0], eta_s=de.eta_module(d), anchor=anchor)
    r = {"%s_%s" % (sc, s): de.responses(v["design"], T, s) for sc, T in (("ideal", Tc), ("module", Tm)) for s in "AB"}
    return Tc, r


RESP = ("time_h", "esters", "linalool", "isoamyl_alcohol", "acetaldehyde", "usd_per_hL")
for k, v in mx.items():
    base = k[:-1]
    Tc_c, r_c = evaluate(ex[base]); Tc_m, r_m = evaluate(v)
    pp = {s: (1 - Tc_c[s]["a"]) / (1 - Tc_m[s]["a"]) - 1 for s in Tc_m}
    out["mesh"][base] = {"per_pass_rel_diff": pp, "max_abs_per_pass": max(abs(x) for x in pp.values()),
                         "resp": {sc: {q: [r_c[sc][q], r_m[sc][q]] for q in RESP} for sc in r_c}}
    print("%s per-pass coarse/medium-1: max %.2f%% mean %.2f%%" % (base, 100 * max(abs(x) for x in pp.values()), 100 * np.mean(list(pp.values()))),
          " | moduleB esters %.4f vs %.4f, usd %.4f vs %.4f | idealB est %.4f vs %.4f, t %.3f vs %.3f" % (
          r_c["module_B"]["esters"], r_m["module_B"]["esters"], r_c["module_B"]["usd_per_hL"], r_m["module_B"]["usd_per_hL"],
          r_c["ideal_B"]["esters"], r_m["ideal_B"]["esters"], r_c["ideal_B"]["time_h"], r_m["ideal_B"]["time_h"]))
for name, side, code, vals in ctab:
    if name not in cx:
        continue
    _, r = evaluate(cx[name])
    x = [code[f] for f in de.FACT]
    row = {}
    for sc in ("ideal_B", "module_B", "module_A"):
        for q in ("esters", "usd_per_hL", "linalool"):
            f = ev["fits"]["%s/%s/%s" % (side, sc, q)]
            row["%s/%s" % (sc, q)] = [r[sc][q], surf(f, x)]
    out["conf"][name] = {"side": side, "values": vals, "code": code, "cmp": row, "resp": r}
    print(name, side, vals, {k: "%.3f/%.3f" % tuple(v) for k, v in row.items()})
json.dump(out, open(sys.argv[6], "w"), indent=1, default=float)

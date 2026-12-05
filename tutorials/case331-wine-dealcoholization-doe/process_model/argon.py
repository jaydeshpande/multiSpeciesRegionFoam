import json, sys, numpy as np
import odcfd, rom, doe_eval as de, od_model as om
ex = json.load(open(sys.argv[1])); out = {}
for k in ("DL07", "DL24", "DS24"):
    v = ex[k]; row = {}
    for gas in ("air", "Ar"):
        des = dict(v["design"], pore_gas=gas)
        d = dict(odcfd.DEFAULT); d.update(des)
        Tc = odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]})
        dair = dict(odcfd.DEFAULT); dair.update(v["design"])
        anchor = de.anchors(dair, Tc)
        lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
        T = rom.transfer_table(d, lev, [0.0, 5.0], eta_s=de.eta_module(d), anchor=anchor)
        row[gas] = {s: de.responses(des, T, s) for s in "AB"}
        row[gas]["Dm_ethanol"] = odcfd.membrane_Deff(odcfd.sp_of("ethanol"), d["T"], d["d_pore"], d["eps"], d["tau"], gas)
    out[k] = row
    a, g = row["air"], row["Ar"]
    print(k, "Dm ratio %.3f" % (g["Dm_ethanol"] / a["Dm_ethanol"]),
          "time B ratio %.3f" % (g["B"]["time_h"] / a["B"]["time_h"]), "esters B %.3f->%.3f" % (a["B"]["esters"], g["B"]["esters"]),
          "esters A %.3f->%.3f" % (a["A"]["esters"], g["A"]["esters"]), "water A %.2f->%.2f" % (a["A"]["water_in_pct"], g["A"]["water_in_pct"]))
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)

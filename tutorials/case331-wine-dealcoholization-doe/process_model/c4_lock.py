"""c4_lock.py : study C4 - does a maldistributed shell leak the aroma lock?

A module's per-pass outlet is a flow-weighted average over channels that each respond linearly,
so in the batch model a maldistributed module is exactly a uniform module with lower effective
transfer. Here the shell side is slowed to 0.3x and 0.1x of the literature-validated
calibration, the membrane factor is lowered until the 3 % loop batch takes the same time, and
retention is recomputed (DL07 and DS07, 13.5 -> 8.5 % v/v). Writes results/c4_lock.json."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
RES = _os.path.join(_HERE, '..', 'results', '')
DAT = _os.path.join(_HERE, '..', 'data', '')
import json, math
from scipy.optimize import brentq
import odcfd, rom, doe_eval as de
from analysis import strat_B

_P = json.load(open(RES + "lit_D08_fit2.json"))["model_fit34"]
ex = json.load(open(DAT + "doe_extract.json"))
prior = de.load_prior()


def table(key, eta, mm):
    v = ex[key]; d = dict(odcfd.DEFAULT); d.update(v["design"])
    lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
    Tc = odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]}); anc = de.anchors(d, Tc, prior)
    return v["design"], rom.transfer_table(d, lev, [0.0, 5.0], eta_s=eta, anchor=anc, mm=mm)


def scenario(des, T):
    A = de.responses(des, T, "A")
    return {"B3": strat_B(des, T, leak=0.05, regen_abv=3),
            "B3pre": strat_B(des, T, leak=0.05, regen_abv=3, preload_abv=des["abv_target"]),
            "A": {k: A[k] for k in ("esters", "isoamyl_alcohol", "time_h")}}


out = {}
for key in ("DL07", "DS07"):
    des, T0 = table(key, _P["eta"], _P["mm"])
    out[key] = {"uniform": scenario(des, T0)}
    t0 = out[key]["uniform"]["B3"]["time_h"]
    for fac in (0.3, 0.1):
        g = lambda lm: strat_B(des, table(key, _P["eta"] * fac, math.exp(lm))[1], leak=0.05, regen_abv=3)["time_h"] - t0
        lm = brentq(g, math.log(0.05), math.log(_P["mm"]), xtol=2e-3)
        out[key]["shell_x%g" % fac] = {"mm": math.exp(lm), **scenario(des, table(key, _P["eta"] * fac, math.exp(lm))[1])}
    for k, v in out[key].items():
        print("%s %-10s loop 3%% esters %.3f  pre-loaded %.3f  water tank %.3f%s" % (
            key, k, v["B3"]["esters"], v["B3pre"]["esters"], v["A"]["esters"], "  (membrane x%.2f)" % v["mm"] if "mm" in v else ""))
json.dump(out, open(RES + "c4_lock.json", "w"), indent=1, default=float)

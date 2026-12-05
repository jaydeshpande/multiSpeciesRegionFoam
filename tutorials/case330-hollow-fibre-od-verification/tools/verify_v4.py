#!/usr/bin/env python3
"""verify_v4.py <runs dir>: Happel shell-side Graetz problem (CFD, speciesPartitionFluid)
versus the semi-analytical eigen solution; three-level GCI. Shell flows -x, inlet x=L,
so the distance from the shell inlet is L - x."""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_graetz import happel_ref
runs = sys.argv[1]
DIST = [0.01, 0.025, 0.05]
out = {}
res = {}
for l in "cmf":
    p = os.path.join(runs, "V4p_happel_" + l, "result.json")
    res[l] = json.load(open(p)) if os.path.exists(p) else None
spec = json.load(open(os.path.join(runs, "V4p_happel_m", "spec.json")))
g = spec["geom"]; L = g["L"]; Us = spec["flow"]["U_shell"]
for s in spec["species"]:
    n = s["name"]
    ref, lam, err = happel_ref(np.array(DIST + [L]), g["r_o"], g["r_H"], Us, s["D_shell"])
    row = {"D": s["D_shell"], "ref": ref.tolist(), "ref_griddiff": err}
    for l in "cmf":
        if res[l] is None:
            continue
        r = res[l]["regions"]["shell"]
        x = np.array(r["x"]); c = np.array(r[n])
        v = list(np.interp([L - d for d in DIST], x, c))
        fo = res[l]["fo"]["shell_x0"]
        f = [vv for k, vv in fo["flux"].items() if "(" + n + ")" in k][0]
        q = list(fo["Q"].values())[-1]
        v.append(f / q)
        row[l] = v
        row["err_" + l] = [(a - b) / b for a, b in zip(v, ref)]
    if all(res[l] is not None for l in "cmf"):
        gl = []
        for k in range(len(ref)):
            f1, f2, f3 = row["f"][k], row["m"][k], row["c"][k]
            e21, e32 = f2 - f1, f3 - f2
            if e21 != 0 and e32 / e21 > 0:
                pp = math.log(e32 / e21) / math.log(2)
                fe = f1 + (f1 - f2) / (2 ** pp - 1)
                gl.append({"p": pp, "f_ext": fe, "gci": 1.25 * abs((f1 - f2) / f1) / (2 ** pp - 1)})
            else:
                gl.append({"p": None, "f_ext": f1, "gci": None})
        row["gci"] = gl
        row["err_ext"] = [(q["f_ext"] - b) / b for q, b in zip(gl, ref)]
    out[n] = row
    print(n, "D=%g" % s["D_shell"], "ref", ["%.6g" % v for v in ref])
    for l in "cmf":
        if "err_" + l in row:
            print("   err_%s" % l, ["%+.3e" % v for v in row["err_" + l]])
    if "gci" in row:
        print("   p   ", [("%.2f" % q["p"]) if q["p"] else None for q in row["gci"]])
        print("   errX", ["%+.2e" % v for v in row["err_ext"]])
json.dump(out, open(os.path.join(runs, "verify_v4.json"), "w"), indent=1)

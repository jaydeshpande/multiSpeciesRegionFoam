#!/usr/bin/env python3
"""
verify_compare.py <runs dir>
Compares V1/V2 CFD cup-mixing concentrations with ref_graetz references at
x = 10, 25, 50 mm (cell-centre profile, linear interpolation) and at the outlet
(patch flux / patch flow rate), runs a three-level grid-convergence study
(observed order p, Richardson extrapolate, GCI_fine with Fs = 1.25), and checks
species conservation / partition for V3. Writes verify_summary.json.
"""
import json, math, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_graetz import cupmix_ref, h_membrane  # noqa: E402

runs = sys.argv[1]
P1 = sys.argv[2] if len(sys.argv) > 2 else "V1_graetz_"
P2 = sys.argv[3] if len(sys.argv) > 3 else "V2_robin_"
P3 = sys.argv[4] if len(sys.argv) > 4 else "V3_full_m"
OUT = sys.argv[5] if len(sys.argv) > 5 else "verify_summary.json"
XS = [0.01, 0.025, 0.05]
R, RO, UM = 110e-6, 150e-6, 0.01


def load(name):
    p = os.path.join(runs, name, "result.json")
    return json.load(open(p)) if os.path.exists(p) else None


def outlet(res, n, patch="lumen_x1"):
    fo = res["fo"][patch]
    f = [v for k, v in fo["flux"].items() if "(" + n + ")" in k][0]
    q = list(fo["Q"].values())[-1]
    return f / q


def values(res, n):
    r = res["regions"]["lumen"]
    v = list(np.interp(XS, r["x"], r[n]))
    return v + [outlet(res, n)]


def gci(f1, f2, f3, ratio=2.0):
    # f1 fine, f3 coarse
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 == 0 or e32 / e21 <= 0:
        return {"p": None, "f_ext": f1, "gci_fine": abs(e21 / f1) * 1.25 if f1 else None}
    p = math.log(abs(e32 / e21)) / math.log(ratio)
    f_ext = f1 + (f1 - f2) / (ratio ** p - 1)
    g = 1.25 * abs((f1 - f2) / f1) / (ratio ** p - 1)
    return {"p": p, "f_ext": f_ext, "gci_fine": g}


summary = {"x": XS + ["outlet"], "cases": {}}
sets = {
    "V1": {"C_a": dict(D=1e-9), "C_b": dict(D=3e-10), "C_c": dict(D=3e-9)},
    "V2": {"C_a": dict(D=1e-9, K=1e-4), "C_b": dict(D=1e-9, K=1e-3), "C_c": dict(D=1e-9, K=1e-2)},
}
for tag, prefix in (("V1", P1), ("V2", P2)):
    res = {l: load(prefix + l) for l in "cmf"}
    for n, prm in sets[tag].items():
        h = h_membrane(prm["K"], 5e-7, R, RO) if "K" in prm else None
        ref, _ = cupmix_ref(np.array(XS + [0.1]), R, UM, prm["D"], h)
        row = {"ref": ref.tolist(), "params": prm}
        if h is not None:
            row["Bi"] = h * R / prm["D"]
        for l in "cmf":
            if res[l] is not None:
                v = values(res[l], n)
                row[l] = v
                row["err_" + l] = [(a - b) / b for a, b in zip(v, ref)]
        if all(res[l] is not None for l in "cmf"):
            row["gci"] = [gci(row["f"][k], row["m"][k], row["c"][k]) for k in range(len(ref))]
            row["err_ext"] = [(g["f_ext"] - b) / b for g, b in zip(row["gci"], ref)]
        summary["cases"]["%s:%s" % (tag, n)] = row

# V3 conservation: lumen loss = shell gain (molar flow), and interface partition
v3 = load(P3)
if v3 is not None:
    fo = v3["fo"]
    cons = {}
    for k in fo["lumen_x0"]["flux"]:
        n = k[k.index("(") + 1:-1] if "(" in k else k
        lin, lout = fo["lumen_x0"]["flux"][k], fo["lumen_x1"]["flux"][k]
        kk = [c for c in fo["shell_x1"]["flux"] if n in c][0]
        sin, sout = fo["shell_x1"]["flux"][kk], fo["shell_x0"]["flux"][kk]
        # phi is signed: inlet flux negative (into domain), outlet positive
        lumen_loss = -(lin + lout)
        shell_gain = sin + sout
        cons[n] = {"lumen_in": lin, "lumen_out": lout, "shell_in": sin, "shell_out": sout,
                   "lumen_net_loss": lumen_loss, "shell_net_gain": shell_gain,
                   "imbalance_rel": (lumen_loss - shell_gain) / max(abs(lumen_loss), abs(shell_gain), 1e-300)}
    summary["V3_conservation"] = cons
    summary["V3_conv"] = v3["conv"]
json.dump(summary, open(os.path.join(runs, OUT), "w"), indent=1)

for k, row in summary["cases"].items():
    print(k, row.get("Bi", ""))
    print("   ref ", ["%.6g" % v for v in row["ref"]])
    for l in "cmf":
        if "err_" + l in row:
            print("   err_%s" % l, ["%+.3e" % v for v in row["err_" + l]])
    if "gci" in row:
        print("   p   ", [("%.2f" % g["p"]) if g["p"] else None for g in row["gci"]])
        print("   GCI ", ["%.2e" % g["gci_fine"] for g in row["gci"]])
        print("   errX", ["%+.2e" % v for v in row["err_ext"]])
if "V3_conservation" in summary:
    for n, c in summary["V3_conservation"].items():
        print("V3", n, "loss %.6e gain %.6e imbalance %.2e" % (c["lumen_net_loss"], c["shell_net_gain"], c["imbalance_rel"]))
    print("V3 conv", summary["V3_conv"])

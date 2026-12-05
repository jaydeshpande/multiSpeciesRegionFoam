#!/usr/bin/env python3
"""
setfields.py <case>   (monolithic speciesPartitionFluid cases)

From the cell centres written at time 0 (writeCellCentres), writes
  0/U        frozen fully developed velocity: Poiseuille in the lumen (+x),
             zero in the membrane, Happel free-surface annulus in the shell (-x);
             inlet patches carry the same profile at their face centres
  0/K_<n>    partition coefficient: K_lumen | 1 (gas-filled pores) | K_shell
  0/D_<n>    diffusivity: D_lumen | D_mem (effective, pore gas) | D_shell
Phase membership is by radius: y < r_i lumen, r_i < y < r_o membrane, y > r_o shell
(vertices at y = r, so cell-centre y is the area-weighted radius of the cell).
"""
import json, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ucgen import lumen_profile, happel_profile, foam  # noqa: E402


def internal(txt):
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", txt)
    n = int(m.group(1))
    return np.array(txt[m.end():].split(")")[0].split(), dtype=float)[:n]


def patch_values(txt, patch):
    i = txt.index("boundaryField")
    m = re.search(r"\n\s+" + re.escape(patch) + r"\s*\n\s*\{", txt[i:])
    blk = txt[i + m.end():]
    blk = blk[: blk.index("}")]
    mm = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", blk)
    if mm:
        n = int(mm.group(1))
        return np.array(blk[mm.end():].split(")")[0].split(), dtype=float)[:n]
    mm = re.search(r"value\s+uniform\s+([^;]+);", blk)
    return np.array([float(mm.group(1))])


def slist(a):
    return "nonuniform List<scalar> {}\n(\n{}\n)".format(len(a), "\n".join("{:.12e}".format(v) for v in a))


def vlist(a):
    return "nonuniform List<vector> {}\n(\n{}\n)".format(len(a), "\n".join("({:.12e} 0 0)".format(v) for v in a))


def main(case):
    sp = json.load(open(os.path.join(case, "spec.json")))
    g, fl, mode = sp["geom"], sp["flow"], sp["mode"]
    ri, ro = g["r_i"], g["r_o"]
    ty = open(os.path.join(case, "0", "Ccy")).read()
    y = internal(ty)
    eps = 1e-9 * ri
    lum = y < ri - eps
    mem = (y > ri + eps) & (y < ro - eps)
    sh = y > ro + eps
    assert lum.sum() + mem.sum() + sh.sum() == len(y), "cell centre on an interface"
    fl_l = lumen_profile(fl["U_lumen"], ri)
    u = np.zeros(len(y))
    u[lum] = [fl_l(v) for v in y[lum]]
    bc = {"lumen_x0": ("fixedValue", vlist([fl_l(v) for v in patch_values(ty, "lumen_x0")])),
          "lumen_x1": ("zeroGradient", None), "axis": ("slip", None)}
    if mode == "full":
        fl_s = happel_profile(fl["U_shell"], ro, g["r_H"])
        u[sh] = [-fl_s(v) for v in y[sh]]
        bc["shell_x1"] = ("fixedValue", vlist([-fl_s(v) for v in patch_values(ty, "shell_x1")]))
        bc["shell_x0"] = ("zeroGradient", None)
        bc["outer"] = ("slip", None)
        bc["membrane_x0"] = ("noSlip", None)
        bc["membrane_x1"] = ("noSlip", None)
    elif mode == "robin":
        bc["membrane_x0"] = ("noSlip", None)
        bc["membrane_x1"] = ("noSlip", None)
        bc["outer"] = ("noSlip", None)
    else:
        bc["outer"] = ("noSlip", None)
    b = "dimensions [0 1 -1 0 0 0 0];\ninternalField {};\nboundaryField\n{{\n".format(vlist(u))
    for p, (t, v) in bc.items():
        b += "    {}\n    {{\n        type {};\n".format(p, t)
        if v is not None:
            b += "        value {};\n".format(v)
        b += "    }\n"
    b += '    "(front|back)"\n    {\n        type wedge;\n    }\n}\n'
    with open(os.path.join(case, "0", "U"), "w") as fh:
        fh.write(foam("volVectorField", "0", "U", b))

    tail = 'boundaryField\n{\n    ".*"\n    {\n        type zeroGradient;\n    }\n    "(front|back)"\n    {\n        type wedge;\n    }\n}\n'
    for s in sp["species"]:
        K = np.where(lum, s["K_lumen"], np.where(mem, 1.0, s["K_shell"]))
        D = np.where(lum, s["D_lumen"], np.where(mem, s["D_mem"], s["D_shell"]))
        for nm, arr, dims in (("K_", K, "[0 0 0 0 0 0 0]"), ("D_", D, "[0 2 -1 0 0 0 0]")):
            body = "dimensions {};\ninternalField {};\n".format(dims, slist(arr)) + tail
            with open(os.path.join(case, "0", nm + s["name"]), "w") as fh:
                fh.write(foam("volScalarField", "0", nm + s["name"], body))
    for fn in ("C", "Ccx", "Ccy", "Ccz"):
        pth = os.path.join(case, "0", fn)
        if os.path.exists(pth):
            os.remove(pth)
    print("setfields: cells lumen %d membrane %d shell %d; u range %.4g .. %.4g"
          % (lum.sum(), mem.sum(), sh.sum(), u.min(), u.max()))


if __name__ == "__main__":
    main(sys.argv[1])

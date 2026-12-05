#!/usr/bin/env python3
"""
setflow.py <case> <region>

Writes 0/<region>/U as the exact fully developed velocity field evaluated at the
cell centres (lumen: Poiseuille; shell: Happel free-surface annulus), with the
inlet patch carrying the same values at its face centres (= the adjacent cell
centres in this extruded mesh). With PIMPLE { flow no; } the momentum/pressure
equations are not solved and phi = flux(U) is exactly divergence free (x-faces
of one radial layer carry identical flux; radial and wedge faces carry none).
Requires writeCellCentres to have been run on time 0 for the region.
"""
import json, math, os, re, sys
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


def main(case, region):
    sp = json.load(open(os.path.join(case, "spec.json")))
    g, fl = sp["geom"], sp["flow"]
    d0 = os.path.join(case, "0", region)
    ty = open(os.path.join(d0, "Ccy")).read()
    tz = open(os.path.join(d0, "Ccz")).read()
    if region == "lumen":
        f = lumen_profile(fl["U_lumen"], g["r_i"]); sign = 1.0
        inlet, outlet = "lumen_x0", "lumen_x1"
        wall = "lumen_to_membrane" if sp["mode"] != "graetz" else "outer"
        slip = ["axis"]
    else:
        f = happel_profile(fl["U_shell"], g["r_o"], g["r_H"]); sign = -1.0
        inlet, outlet = "shell_x1", "shell_x0"
        wall = "shell_to_membrane"
        slip = ["outer"]
    r = internal(ty)          # radial coordinate = y (vertices at y = r, z = +-r tan(theta))
    u = sign * np.array([f(v) for v in r])
    rb = patch_values(ty, inlet)
    ub = sign * np.array([f(v) for v in rb])

    def vlist(a):
        return "nonuniform List<vector> {}\n(\n{}\n)".format(len(a), "\n".join("({:.12e} 0 0)".format(v) for v in a))

    b = "dimensions [0 1 -1 0 0 0 0];\ninternalField {};\nboundaryField\n{{\n".format(vlist(u))
    b += "    {}\n    {{\n        type fixedValue;\n        value {};\n    }}\n".format(inlet, vlist(ub))
    b += "    {}\n    {{\n        type zeroGradient;\n    }}\n".format(outlet)
    b += "    {}\n    {{\n        type noSlip;\n    }}\n".format(wall)
    for s in slip:
        b += "    {}\n    {{\n        type slip;\n    }}\n".format(s)
    b += '    "(front|back)"\n    {\n        type wedge;\n    }\n}\n'
    with open(os.path.join(d0, "U"), "w") as fh:
        fh.write(foam("volVectorField", "0/" + region, "U", b))
    for fn in ("C", "Ccx", "Ccy", "Ccz"):
        p = os.path.join(d0, fn)
        if os.path.exists(p):
            os.remove(p)
    Q = None
    print("setflow", region, "cells", len(u), "u range", u.min(), u.max(), "inlet faces", len(ub))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

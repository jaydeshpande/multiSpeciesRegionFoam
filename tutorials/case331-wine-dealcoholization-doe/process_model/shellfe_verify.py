"""shellfe_verify.py : verification of the resolved-shell solver (shellfe.py) against the Happel
free-surface cell eigen solution (the same reference as case330 V4).

Prints the fully developed decay rate and the outlet mixing-cup concentration at four lengths,
for mesh densities from the bundle's (16 segments, h = ro/3) to fine, and for 200 / 400 axial
steps. Writes results/shellfe_verify.json."""
import os as _os, sys, math, json
_HERE = _os.path.dirname(_os.path.abspath(__file__))
RES = _os.path.join(_HERE, '..', 'results', '')
sys.path.insert(0, _os.path.join(_HERE, "..", "..", "case330-hollow-fibre-od-verification", "tools"))
import numpy as np
from scipy.sparse.linalg import eigsh
import ref_graetz as RG
import shellfe as F

ro, phi, D, Um = 150e-6, 0.45, 1e-9, 1e-3
rH = ro / math.sqrt(phi)
Q = Um * math.pi * (rH ** 2 - ro ** 2)
xs = np.array([0.0005, 0.001, 0.002, 0.004])
ref, lam_ref, _ = RG.happel_ref(xs, ro, rH, Um, D)
out = {"x": xs.tolist(), "ref": ref.tolist(), "lambda_ref": float(lam_ref), "cases": []}
for nseg, hdiv in ((16, 3), (24, 5), (96, 16)):
    m = F.assemble(F.mesh(F.happel(ro, phi), nseg=nseg, hmax=ro / hdiv)); F.flow(m)
    w = m["w_shape"] * Q / m["q_shape"]
    lam = eigsh((D * m["K"] + 1e3 * m["B"]).tocsc(), k=1, M=F.weighted_mass(m, w) + 1e-30 * m["M"], sigma=0, which="LM")[0][0]
    for nz in (200, 400):
        c = np.array([F.march(m, Q, D, 1e3, x, nz=nz) for x in xs])
        rec = {"nseg": nseg, "h": "ro/%d" % hdiv, "nodes": int(m["n"]), "nz": nz, "lambda_ratio": float(lam / lam_ref),
               "cup_rel_err": (c / ref - 1).tolist()}
        out["cases"].append(rec)
        print("nseg %3d h ro/%-2d nodes %5d nz %d: decay rate x%.4f, outlet rel. err %s" % (
            nseg, hdiv, m["n"], nz, lam / lam_ref, np.round(c / ref - 1, 4)))
json.dump(out, open(RES + "shellfe_verify.json", "w"), indent=1)

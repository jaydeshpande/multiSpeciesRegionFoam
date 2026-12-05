#!/usr/bin/env python3
"""make_specs.py <outdir> [levels, default "cm"] : verification specs for the monolithic
conjugate solver speciesPartitionFluid (V1 Graetz, V2 Robin-Graetz, V3 three-region
conservation, V4 Happel shell-side Graetz) and the partitioned multi-region solver (V1/V2/V3)."""
import json, os, sys
out = sys.argv[1]; levels = sys.argv[2] if len(sys.argv) > 2 else "cm"
os.makedirs(out, exist_ok=True)
GEO = {"r_i": 110e-6, "r_o": 150e-6, "L": 0.10, "r_H": 223.6e-6}
LV = {"c": (200, 25, 6, 20), "m": (400, 50, 12, 40), "f": (800, 100, 24, 80)}
def sp(n, Dl, Dm=5e-7, Ds=1e-9, Kl=1.0, Ks=1.0, cl=1.0, cs=0.0):
    return {"name": n, "D_lumen": Dl, "D_mem": Dm, "D_shell": Ds, "K_lumen": Kl, "K_shell": Ks, "Cin_lumen": cl, "Cin_shell": cs}
def spec(name, mode, lvl, species, flow, solver, end):
    nx, nl, nm, ns = LV[lvl]
    return {"case": name, "mode": mode, "solver": solver, "geom": GEO,
            "mesh": {"nx": nx, "nl": nl, "nm": nm, "ns": ns, "gl": 0.1, "gs": 8.0}, "flow": flow,
            "species": species, "T": 294.15,
            "time": {"steady": True, "dt": 1, "end": end, "write": end, "nOuter": 1, "foEvery": 1}}
fL = {"U_lumen": 0.01, "nu_lumen": 1e-6, "nu_shell": 1e-6}
fF = {"U_lumen": 0.01, "U_shell": 0.004, "nu_lumen": 1.5e-6, "nu_shell": 1e-6}
v1 = [sp("C_a", 1e-9), sp("C_b", 3e-10), sp("C_c", 3e-9)]
v2 = [sp("C_a", 1e-9, Kl=1e-4), sp("C_b", 1e-9, Kl=1e-3), sp("C_c", 1e-9, Kl=1e-2)]
v3 = [sp("C_a", 9.5e-10, Dm=5.6e-7, Ds=1.2e-9, Kl=1.3e-4, Ks=1.6e-4),
      sp("C_b", 4.7e-10, Dm=3.1e-7, Ds=6.5e-10, Kl=9.1e-3, Ks=1.55e-2),
      sp("C_c", 5.0e-10, Dm=3.0e-7, Ds=6.5e-10, Kl=1e-2, Ks=1e-2, cl=0.0, cs=1.0)]
v4 = [dict(sp(n, 1e-9, Dm=1e-3, Ds=D, Kl=1e-6, Ks=1.0, cl=0.0, cs=1.0)) for n, D in (("C_a", 1e-9), ("C_b", 3e-10), ("C_c", 3e-9))]
S = []
for l in levels:
    S += [spec("V1p_graetz_" + l, "graetz", l, v1, fL, "partition", 40),
          spec("V2p_robin_" + l, "robin", l, v2, fL, "partition", 40),
          spec("P3_" + l, "full", l, v3, fF, "partition", 40),
          spec("V4p_happel_" + l, "full", l, v4, dict(fF, nu_lumen=1e-6), "partition", 40),
          spec("V1_graetz_" + l, "graetz", l, v1, fL, "regions", 300),
          spec("V2_robin_" + l, "robin", l, v2, fL, "regions", 300)]
S.append(spec("V3c_regions", "full", "c", v3, fF, "regions", 3000))
for s in S:
    json.dump(s, open(os.path.join(out, s["case"] + ".json"), "w"), indent=1)
print(len(S), "specs")

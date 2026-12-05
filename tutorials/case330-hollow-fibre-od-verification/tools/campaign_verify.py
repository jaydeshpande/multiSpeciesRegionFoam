#!/usr/bin/env python3
"""Verification specs: V1 Graetz (Dirichlet wall), V2 Graetz with membrane
(Robin wall through a partitioning membrane), V3 three-region conservation."""
import json, os, sys

out = sys.argv[1] if len(sys.argv) > 1 else "specs_verify"
os.makedirs(out, exist_ok=True)
GEO = {"r_i": 110e-6, "r_o": 150e-6, "L": 0.10, "r_H": 223.6e-6}
LEVELS = {"c": (200, 25, 6, 20), "m": (400, 50, 12, 40), "f": (800, 100, 24, 80)}


def spec(name, mode, lvl, species, flow, end=300):
    nx, nl, nm, ns = LEVELS[lvl]
    return {"case": name, "mode": mode, "geom": GEO,
            "mesh": {"nx": nx, "nl": nl, "nm": nm, "ns": ns, "gl": 0.1, "gs": 8.0},
            "flow": flow, "species": species, "T": 294.15,
            "time": {"steady": True, "dt": 1, "end": end, "write": end, "nOuter": 1, "foEvery": 1}}


def sp(n, Dl, Dm=5e-7, Ds=1e-9, Kl=1.0, Ks=1.0, cl=1.0, cs=0.0):
    return {"name": n, "D_lumen": Dl, "D_mem": Dm, "D_shell": Ds, "K_lumen": Kl, "K_shell": Ks,
            "Cin_lumen": cl, "Cin_shell": cs}


flowL = {"U_lumen": 0.01, "nu_lumen": 1.0e-6, "nu_shell": 1.0e-6}
specs = []
for lvl in "cmf":
    specs.append(spec("V1_graetz_" + lvl, "graetz", lvl,
                      [sp("C_a", 1e-9), sp("C_b", 3e-10), sp("C_c", 3e-9)], flowL))
    specs.append(spec("V2_robin_" + lvl, "robin", lvl,
                      [sp("C_a", 1e-9, Kl=1e-4), sp("C_b", 1e-9, Kl=1e-3), sp("C_c", 1e-9, Kl=1e-2)], flowL))
flowF = {"U_lumen": 0.01, "U_shell": 0.004, "nu_lumen": 1.5e-6, "nu_shell": 1.0e-6}
specs.append(spec("V3_full_m", "full", "m",
                  [sp("C_a", 9.5e-10, Dm=5.6e-7, Ds=1.2e-9, Kl=1.3e-4, Ks=1.6e-4),
                   sp("C_b", 4.7e-10, Dm=3.1e-7, Ds=6.5e-10, Kl=9.1e-3, Ks=1.55e-2),
                   sp("C_c", 5.0e-10, Dm=3.0e-7, Ds=6.5e-10, Kl=1e-2, Ks=1e-2, cl=0.0, cs=1.0)], flowF, end=600))
for s in specs:
    json.dump(s, open(os.path.join(out, s["case"] + ".json"), "w"), indent=1)
print(len(specs), "specs")

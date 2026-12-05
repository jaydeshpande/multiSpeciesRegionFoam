"""doe.py - face-centred central composite design (4 continuous factors, 3 levels)
for each wine side. Factors:
  tau  wine residence time in the fibre module L/U_w      [5, 15, 45] s  (log levels)
  R    strip-to-wine volumetric flow ratio Q_s/Q_w          [0.5, 1, 2]   (log levels)
  T    temperature                                          [10, 20, 30] C
  phi  fibre packing fraction (Happel cell)                 [0.35, 0.45, 0.55]
Per-pass transfer depends on L and U only through L/U (fully developed laminar flow,
negligible axial diffusion), so the CFD is run at L = 0.25 m and any fibre length is
recovered by scaling U with L at constant tau (checked by case S1/S2)."""
import itertools, json, math, sys
import odcfd

LEV = {"tau": [5.0, 15.0, 45.0], "R": [0.5, 1.0, 2.0], "T": [283.15, 293.15, 303.15], "phi": [0.35, 0.45, 0.55]}
FACT = list(LEV)
L_CFD = 0.25
RI, RO = 110e-6, 150e-6


def points():
    pts = [dict(zip(FACT, c)) for c in itertools.product([-1, 1], repeat=4)]
    for f in FACT:
        for s in (-1, 1):
            p = {g: 0 for g in FACT}; p[f] = s; pts.append(p)
    pts.append({g: 0 for g in FACT})
    return pts


def design_of(side, code, n_fib=1000):
    v = {f: LEV[f][code[f] + 1] for f in FACT}
    rH = RO / math.sqrt(v["phi"])
    Uw = L_CFD / v["tau"]
    a_l, a_s = math.pi * RI ** 2, math.pi * (rH ** 2 - RO ** 2)
    qw = Uw * (a_l if side == "lumen" else a_s)       # per fibre
    qs = v["R"] * qw
    d = dict(n_fib=n_fib, r_i=RI, r_o=RO, L=L_CFD, phi=v["phi"], wine_side=side,
             Q_w=qw * n_fib, Q_s=qs * n_fib, T=v["T"], abv0=13.5, abv_target=8.5,
             abv_levels=[13.5, 8.5], strip_abv_levels=(0.0, 5.0), aroma=True, aroma_strip_abv=0.0,
             aroma_abv=11.0, mesh="c")
    return d, v


if __name__ == "__main__":
    outdir = sys.argv[1]
    rows = []
    for side in ("lumen", "shell"):
        for i, code in enumerate(points()):
            d, v = design_of(side, code)
            name = "D%s%02d" % (side[0].upper(), i)
            sp = odcfd.build_spec(name, d)
            json.dump(sp, open("%s/%s.json" % (outdir, name), "w"))
            rows.append((name, side, code, v))
    # length-scaling check: same tau, different L (lumen, centre point)
    for nm, L in (("S1", 0.125), ("S2", 0.5)):
        d, v = design_of("lumen", {g: 0 for g in FACT})
        d.update(L=L, Q_w=d["Q_w"] * L / L_CFD, Q_s=d["Q_s"] * L / L_CFD)
        sp = odcfd.build_spec(nm, d)
        json.dump(sp, open("%s/%s.json" % (outdir, nm), "w"))
        rows.append((nm, "lumen", {g: 0 for g in FACT}, dict(v, L=L)))
    json.dump(rows, open("%s/doe_table.json" % outdir, "w"), indent=0)
    print(len(rows), "cases;", len(sp["species"]), "species each")

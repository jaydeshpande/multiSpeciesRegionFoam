"""c3_run.py <config> <outdir> : study C3, resolved shell of the MiniModule 1x5.5 (2,300 fibres).

For one packing configuration, march the shell side of the whole bundle for each wine flow,
compound and membrane-resistance factor, and record the per-pass outlet ratio a (uniform strip)
and the equivalent shell-film efficiency eta of the reduced model. Configurations:
  random0, random1, random2 : random sequential addition, packing 0.45, 2 um minimum gap
  hex                       : ordered hexagonal packing, packing 0.45
  happel                    : the ideal unit cell (reference)
  random0_fine              : random0 on a finer mesh (16 -> 24 segments, h ro/3 -> ro/5), ethanol only
"""
import sys, json, math, time
import shellfe as F
import es21 as E

N, RO, PHI = 2300, 150e-6, 0.45
QF_ETH = (21, 40, 65, 74)
QF_ARO = (74,)
AROMA = ("isoamyl alcohol", "isobutanol", "1-hexanol", "2-phenylethanol", "benzyl alcohol")
MMS = (1.0, 3.0, 9.0)


def build(cfg):
    R = RO * math.sqrt(N / PHI)
    if cfg == "happel":
        m = F.mesh(F.happel(RO, PHI), nseg=96, hmax=RO / 16); scale = 1.0 / N
    else:
        kind, seed = ("hex", 0) if cfg == "hex" else ("random", int(cfg.split("_")[0][-1]))
        g = F.bundle(N, RO, R, kind, seed=seed, gap=2e-6)
        fine = cfg.endswith("_fine")
        m = F.mesh(g, nseg=24 if fine else 16, hmax=RO / (5 if fine else 3)); scale = 1.0
    F.assemble(m); F.flow(m)
    return m, scale


def main(cfg, outdir):
    t0 = time.time()
    m, scale = build(cfg)
    out = {"config": cfg, "nodes": int(m["n"]), "void_m2": m["void"] / scale, "runs": []}
    jobs = [(q, "ethanol", mm) for q in QF_ETH for mm in MMS]
    if not cfg.endswith("_fine"):
        jobs += [(q, c, mm) for q in QF_ARO for c in AROMA for mm in MMS]
    else:
        jobs = [(q, "ethanol", 1.0) for q in QF_ETH]
    for Qf, comp, mm in jobs:
        d = E.design(Qf, 187.5)
        rb = F.robin(d, comp, 14.5, 0.0, mm=mm)
        a = F.march(m, d["Q_w"] * scale, rb["D"], rb["h"], d["L"], nz=200)
        out["runs"].append({"Qf": Qf, "comp": comp, "mm": mm, "a": a, "eta": F.eta_equiv(d, a, rb),
                            "a_rom_ideal": F.a_rom_uniform(d, rb), "Re": E.shell_Re(d)})
        print(cfg, Qf, comp, mm, "a %.5f eta %.4f  (%.0f s)" % (a, out["runs"][-1]["eta"], time.time() - t0), flush=True)
    out["cpu_s"] = time.time() - t0
    json.dump(out, open("%s/c3_%s.json" % (outdir.rstrip("/"), cfg), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else ".")

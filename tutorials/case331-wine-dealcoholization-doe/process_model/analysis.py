"""analysis.py <doe_extract.json> <doe_eval.json> <out.json>
Post-analysis of the dealcoholization DoE:
  1. main effects (coded low -> high) from the quadratic surfaces
  2. lumen vs shell paired comparison (same coded point)
  3. strategy A vs B
  4. Pareto front (cost vs ester retention), module contact, strategy B
  5. strategy-B loss decomposition and regenerator-selectivity sensitivity
  6. response-surface optimum per side (min cost s.t. ester retention >= target)
"""
import json, sys, itertools
import numpy as np
from scipy.optimize import minimize
import odcfd, rom, doe_eval as de

FACT = de.FACT


def surf(fit, x):
    c = fit["coef"]
    v = c["1"] + sum(c[f] * x[i] for i, f in enumerate(FACT)) + sum(c[f + "^2"] * x[i] ** 2 for i, f in enumerate(FACT))
    v += sum(c["%s*%s" % (FACT[i], FACT[j])] * x[i] * x[j] for i in range(4) for j in range(i + 1, 4))
    return float(np.exp(v)) if fit["log"] else float(v)


def tables(v):
    d = dict(odcfd.DEFAULT); d.update(v["design"])
    Tc = odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]})
    anchor = de.anchors(d, Tc)
    lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
    Tm = rom.transfer_table(d, lev, [0.0, 5.0], eta_s=de.eta_module(d), anchor=anchor)
    return d, Tc, Tm


def strat_B(design, T, leak=0.05, preload_abv=None, regen_abv=0.5, Vs_frac=0.2):
    d = dict(odcfd.DEFAULT); d.update(design)
    Vw = 1.0e-3 * d["n_fib"] / 1000.0
    d["V_w"], d["V_s"] = Vw, Vs_frac * Vw
    aw_w = de.om.water_activity(de.om.gL_from_abv(d["abv0"]))
    r = odcfd.batch(d, T, dt=20.0, t_max=200 * 3600, aroma_preload=1.0, strip_aw=aw_w,
                    regen_abv=regen_abv, regen_leak=leak, preload_abv=preload_abv)
    ret = r["retained"]
    return {"esters": float(np.mean([ret[e] for e in de.ESTERS])), "linalool": ret["linalool"],
            "isoamyl_alcohol": ret["isoamyl alcohol"], "acetaldehyde": ret["acetaldehyde"],
            "phenylethanol": ret["2-phenylethanol"], "time_h": r["time_min"] / 60}


def main(ex_path, ev_path, out_path):
    ex = json.load(open(ex_path)); ev = json.load(open(ev_path))
    C = ev["cases"]; F = ev["fits"]; out = {}
    # 1. main effects
    me = {}
    for side in ("lumen", "shell"):
        for scen in ("ideal_A", "ideal_B", "module_A", "module_B"):
            for resp in ("esters", "linalool", "acetaldehyde", "m2h_per_hL", "usd_per_hL", "water_in_pct"):
                f = F["%s/%s/%s" % (side, scen, resp)]
                eff = {}
                for i, fa in enumerate(FACT):
                    lo = [0.0] * 4; hi = [0.0] * 4; lo[i] = -1; hi[i] = 1
                    a, b = surf(f, lo), surf(f, hi)
                    eff[fa] = (b / a) if f["log"] else (b - a)
                me["%s/%s/%s" % (side, scen, resp)] = {"centre": surf(f, [0] * 4), "effect": eff, "R2": f["R2"], "ratio": f["log"]}
    out["main_effects"] = me
    # 2. lumen vs shell, paired
    pair = {}
    for scen in ("ideal_A", "ideal_B", "module_A", "module_B"):
        rr, de_ = [], []
        for i in range(25):
            l, s = C["DL%02d" % i][scen], C["DS%02d" % i][scen]
            rr.append(l["usd_per_hL"] / s["usd_per_hL"]); de_.append(l["esters"] - s["esters"])
        pair[scen] = {"cost_ratio_lumen_over_shell": [min(rr), float(np.median(rr)), max(rr)],
                      "ester_diff_lumen_minus_shell": [min(de_), float(np.median(de_)), max(de_)]}
    out["lumen_vs_shell"] = pair
    # 3. A vs B
    ab = {}
    for scen in ("ideal", "module"):
        for side in ("L", "S"):
            g = [C["D%s%02d" % (side, i)]["%s_B" % scen]["esters"] - C["D%s%02d" % (side, i)]["%s_A" % scen]["esters"] for i in range(25)]
            t = [C["D%s%02d" % (side, i)]["%s_B" % scen]["time_h"] / C["D%s%02d" % (side, i)]["%s_A" % scen]["time_h"] for i in range(25)]
            ab["%s/%s" % (scen, side)] = {"ester_gain": [min(g), float(np.median(g)), max(g)], "time_ratio": [min(t), float(np.median(t)), max(t)]}
    out["A_vs_B"] = ab
    # 4. Pareto (module_B)
    pts = [(k, c["module_B"]["usd_per_hL"], c["module_B"]["esters"]) for k, c in C.items() if k.startswith("D")]
    par = [p for p in pts if not any(q[1] <= p[1] and q[2] >= p[2] and q != p for q in pts)]
    out["pareto_module_B"] = sorted(par, key=lambda p: p[1])
    pts = [(k, c["module_A"]["usd_per_hL"], c["module_A"]["esters"]) for k, c in C.items() if k.startswith("D")]
    out["pareto_module_A"] = sorted([p for p in pts if not any(q[1] <= p[1] and q[2] >= p[2] and q != p for q in pts)], key=lambda p: p[1])
    # 5. strategy-B decomposition at the two centre points
    dec = {}
    for k in ("DL24", "DS24", "DL07", "DS06"):
        d, Tc, Tm = tables(ex[k])
        row = {}
        for leak in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
            row["leak=%g" % leak] = strat_B(ex[k]["design"], Tm, leak=leak)
        row["leak=0.05,preload@target"] = strat_B(ex[k]["design"], Tm, leak=0.05, preload_abv=d["abv_target"])
        row["leak=0,preload@target"] = strat_B(ex[k]["design"], Tm, leak=0.0, preload_abv=d["abv_target"])
        for sp in (2.0, 5.0):
            row["leak=0.05,setpoint=%g" % sp] = strat_B(ex[k]["design"], Tm, leak=0.05, regen_abv=sp)
        row["module_A"] = C[k]["module_A"]
        dec[k] = row
    out["B_decomposition"] = dec
    # 6. RSM optimum: min log cost s.t. esters >= target, module_B
    opt = {}
    for side in ("lumen", "shell"):
        fc, fe = F["%s/module_B/usd_per_hL" % side], F["%s/module_B/esters" % side]
        res = {}
        for tgt in (0.84, 0.85, 0.86, 0.87):
            best = None
            for x0 in itertools.product([-0.8, 0.0, 0.8], repeat=4):
                r = minimize(lambda x: np.log(surf(fc, x)), x0, method="SLSQP", bounds=[(-1, 1)] * 4,
                             constraints=[{"type": "ineq", "fun": lambda x: surf(fe, x) - tgt}])
                if r.success and surf(fe, r.x) >= tgt - 1e-6 and (best is None or r.fun < best.fun):
                    best = r
            if best is not None:
                x = best.x
                vals = {f: (float(np.exp(np.interp(x[i], [-1, 0, 1], np.log(de_lev(f))))) if f in ("tau", "R")
                            else float(np.interp(x[i], [-1, 0, 1], de_lev(f)))) for i, f in enumerate(FACT)}
                res["%.2f" % tgt] = {"coded": x.tolist(), "values": vals, "usd_per_hL": surf(fc, x), "esters": surf(fe, x),
                                     "time_h_per_1000fib": None}
        opt[side] = res
    out["rsm_optimum_module_B"] = opt
    json.dump(out, open(out_path, "w"), indent=1, default=float)


def de_lev(f):
    import doe
    return doe.LEV[f]


if __name__ == "__main__":
    main(*sys.argv[1:4])

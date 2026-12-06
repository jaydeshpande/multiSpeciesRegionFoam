"""c3_analysis.py <results dir> : turn the resolved-bundle runs (c3_*.json) into predictions.

For each packing, the shell is no longer a fitted film: its efficiency eta(Qf, compound) comes
from the resolved cross-section (shellfe.py). The only free parameter left is the membrane
resistance factor mm (dusty gas x mm), fitted to the Vf/Vs = 2 ethanol series of Esteras-Saz
2021. Then predicted blind: the Vf/Vs = 5 and 1 runs, and the five alcohol losses (Fig. 5).
Writes c3_analysis.json."""
import sys, json, math, glob, os
import numpy as np
from scipy.optimize import minimize_scalar
import es21 as E
import es21_run as R

OUT = (sys.argv[1] if len(sys.argv) > 1 else ".").rstrip("/")


def load(cfg):
    J = json.load(open("%s/c3_%s.json" % (OUT, cfg)))
    tab = {}
    for r in J["runs"]:
        tab.setdefault((r["Qf"], r["comp"]), []).append((r["mm"], r["eta"]))
    return J, tab


def eta_at(tab, Qf, comp, mm):
    # eta is ill-conditioned where the membrane takes nearly all of the resistance (resolved and
    # ideal transfer then differ by less than the solver error): cap at the ideal value, 1
    pts = sorted((m_, min(1.0, e)) for m_, e in tab[(Qf, comp)])
    lm = np.log([p[0] for p in pts]); le = np.log([p[1] for p in pts])
    if len(pts) == 1:
        return float(np.exp(le[0]))
    deg = min(2, len(pts) - 1)
    c = np.polyfit(lm, le, deg)
    return float(np.exp(np.polyval(c, math.log(mm))))


def resid(tab, mm, sets):
    r = []
    for Qf, Vs, side, pts in sets:
        d = E.design(Qf, Vs)
        tt, W, S, _ = E.batch(d, max(p[0] for p in pts) + 1, {"ethanol": eta_at(tab, Qf, "ethanol", mm)}, mm, dt=10.0)
        y = W if side == "feed" else S
        r += [E.at(tt, y, t) - v for t, v in pts]
    return np.array(r)


def losses(tab, mm, Qf=74, Vs=187.5):
    d = E.design(Qf, Vs)
    eta = {c: eta_at(tab, Qf, c, mm) for c in ["ethanol"] + list(E.ALCOHOLS)}
    tt, W, S, A = E.batch(d, 150, eta, mm, comps=tuple(E.ALCOHOLS), dt=5.0)
    out = {}
    for lev, lab in ((13.5, "-1"), (11.5, "-3")):
        tl = E.time_to(tt, W, lev)
        out[lab] = {"t": tl, **{c: 100 * (1 - np.interp(tl, tt, [a[c] for a in A])) for c in E.ALCOHOLS}}
    return out


def main():
    res = {}
    cfgs = [os.path.basename(f)[3:-5] for f in sorted(glob.glob(OUT + "/c3_*.json"))
            if not any(s in f for s in ("analysis", "times"))]
    for cfg in cfgs:
        J, tab = load(cfg)
        if not any(k[1] != "ethanol" for k in tab):          # mesh-check configuration: ethanol only
            res[cfg] = {"eta_ethanol_mm1": {q: eta_at(tab, q, "ethanol", 1.0) for q in (21, 40, 65, 74)}}
            continue
        f = lambda lm: float(np.sum(resid(tab, math.exp(lm), R.TR) ** 2))
        s = minimize_scalar(f, bounds=(math.log(0.3), math.log(30)), method="bounded", options={"xatol": 1e-3})
        mm = math.exp(s.x)
        rt, rh = resid(tab, mm, R.TR), resid(tab, mm, R.HO)
        L = losses(tab, mm)
        mae = float(np.mean([abs(L[lab][c] - E.FIG5[c]["exp"][i]) for c in E.ALCOHOLS for i, lab in enumerate(("-1", "-3"))]))
        # one-parameter profile: how well can any mm do on ethanol?
        prof = {m_: R.rmse(resid(tab, m_, R.TR)) for m_ in (1.0, 2.0, 3.0, 5.0, 9.0) if m_ <= 9.0}
        res[cfg] = {"mm_fit": mm, "eth_train": R.rmse(rt), "eth_holdout": R.rmse(rh),
                    "holdout_by_run": {"Vs%g_%s" % (st[1], st[2]): R.rmse(resid(tab, mm, [st])) for st in R.HO},
                    "losses": {c: (L["-1"][c], L["-3"][c]) for c in E.ALCOHOLS}, "t_minus3": L["-3"]["t"],
                    "aroma_mae": mae, "eth_rmse_vs_mm": prof,
                    "eta_at_fit": {"%d %s" % k: eta_at(tab, k[0], k[1], mm) for k in tab},
                    "eta_ethanol_mm1": {q: eta_at(tab, q, "ethanol", 1.0) for q in (21, 40, 65, 74)}}
        print("%-8s mm %.2f  ethanol %.3f / %.3f  aroma MAE %.1f  isoamyl %.1f/%.1f  2-PE %.1f/%.1f" % (
            cfg, mm, res[cfg]["eth_train"], res[cfg]["eth_holdout"], mae,
            *res[cfg]["losses"]["isoamyl alcohol"], *res[cfg]["losses"]["2-phenylethanol"]))
    json.dump(res, open(OUT + "/c3_analysis.json", "w"), indent=1)
    return res


if __name__ == "__main__":
    main()

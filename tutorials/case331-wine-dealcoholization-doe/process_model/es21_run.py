"""es21_run.py - studies 1-3 against Esteras-Saz et al. 2021 (MiniModule 1x5.5), end to end.

  study 3: fit module parameters to the Vf/Vs = 2 ethanol series, predict Vf/Vs = 5 and 1 blind
  study 2: Vf/Vs = 5 end state - is there an equilibrium stall / wine-matrix activity effect?
  study 1: alcohol losses at -1 / -3 % v/v (Fig. 5) for each calibration structure

Writes es21_studies.json (to the folder given as argv[1], default '.') and prints a summary."""
import sys, json, math
import numpy as np
from scipy.optimize import least_squares, brentq
import od_model as om
import rom
import lit_val as lv
import es21 as E

AL = E.ALCOHOLS
ALI = ("isoamyl alcohol", "isobutanol", "1-hexanol")
_KAW0 = om.kaw_matrix


def rmse(x):
    return float(np.sqrt(np.mean(np.asarray(x) ** 2)))


# ------------------------------------------------------------------ data sets
def train_sets():
    """Vf/Vs = 2: Fig. 4 wine series (four flows) + Fig. 3B strip series."""
    out = [(Qf, 187.5, "feed", [(t, y) for t, y in rows if t > 0]) for Qf, rows in E.FIG4.items()]
    out.append((65, 187.5, "strip", [(t, s) for t, f, s in E.FIG3[2][1] if t > 0]))
    return out


def holdout_sets():
    out = []
    for r in (5, 1):
        Vs, rows = E.FIG3[r]
        out.append((65, Vs, "feed", [(t, f) for t, f, s in rows if t > 0]))
        out.append((65, Vs, "strip", [(t, s) for t, f, s in rows if t > 0]))
    return out


TR, HO = train_sets(), holdout_sets()


# ------------------------------------------------------------------ model wrappers
def scale_K(kappa, names=ALI):
    """multiply the liquid/gas partition coefficient of the named compounds by kappa (1 restores)."""
    if kappa == 1.0:
        om.kaw_matrix = _KAW0
        return

    def kaw(sp, T, g, factor_scale=1.0):
        k = _KAW0(sp, T, g, factor_scale)
        return k * kappa if sp.name in names else k
    om.kaw_matrix = kaw


def resid(cal, sets, L=0.113, phi_w=1.0):
    r, cache = [], {}
    for Qf, Vs, side, pts in sets:
        if (Qf, Vs) not in cache:
            d = E.design(Qf, Vs, L=L)
            eta, mm, beta = E.calib(cal, d)
            cache[(Qf, Vs)] = E.batch(d, max(p[0] for p in pts) + 1, eta, mm, phi_w=phi_w, dt=10.0, beta=beta)
        tt, W, S, _ = cache[(Qf, Vs)]
        y = W if side == "feed" else S
        r += [E.at(tt, y, t) - v for t, v in pts]
    return np.array(r)


def losses(cal, Qf=74, Vs=187.5, L=0.113, t=150):
    d = E.design(Qf, Vs, L=L)
    eta, mm, beta = E.calib(cal, d)
    tt, W, S, A = E.batch(d, t, eta, mm, comps=tuple(AL), dt=5.0, beta=beta)
    out = {}
    for lev, lab in ((13.5, "-1"), (11.5, "-3")):
        tl = E.time_to(tt, W, lev)
        out[lab] = {"t": tl, **{c: 100 * (1 - np.interp(tl, tt, [a[c] for a in A])) for c in AL}}
    return out


def mae(res):
    return float(np.mean([abs(res[lab][c] - E.FIG5[c]["exp"][i]) for c in AL for i, lab in enumerate(("-1", "-3"))]))


def fit(make, x0, lo, hi, sets, **kw):
    s = least_squares(lambda p: resid(make(p), sets, **kw), x0, diff_step=1e-3, bounds=(lo, hi))
    J = s.jac
    s2 = np.sum(s.fun ** 2) / max(1, len(s.fun) - len(x0))
    se = np.sqrt(np.diag(np.linalg.inv(J.T @ J) * s2))
    return make(s.x), se, s


def main(outdir="."):
    lv.use_properties("model")
    out = {"calibrations": {}, "study3": {}, "study2": {}, "study1": {}}
    L0 = math.log
    # ---- study 3: fits on Vf/Vs = 2
    mk_re = lambda p: {"kind": "re", "c": math.exp(p[0]), "n": p[1], "mm": math.exp(p[2])}
    C2, se2, _ = fit(mk_re, [L0(0.008), 0.8, 0.0], [L0(1e-4), 0, L0(0.05)], [L0(5), 2.5, L0(50)], TR)
    mk_by = lambda p: {"kind": "bypass", "c": math.exp(p[0]), "n": p[1], "mm": math.exp(p[2])}
    best = None
    for c0, m0 in ((0.4, 2.4), (0.2, 1.0), (0.05, 0.5)):
        r = fit(mk_by, [L0(c0), 0.6, L0(m0)], [L0(1e-4), 0, L0(0.05)], [L0(5), 2.5, L0(50)], TR)
        if best is None or r[2].cost < best[2].cost:
            best = r
    C3, se3, _ = best
    out["study3"]["film_fit_se"] = {"log_c": se2[0], "n": se2[1], "log_mm": se2[2]}
    out["study3"]["bypass_fit_se"] = {"log_c": se3[0], "n": se3[1], "log_mm": se3[2]}
    # geometry: fibre length 0.14 m (Table 1) instead of 0.113 m
    C2L, _, _ = fit(mk_re, [L0(0.006), 0.8, 0.2], [L0(1e-4), 0, L0(0.05)], [L0(5), 2.5, L0(50)], TR, L=0.14)
    out["study3"]["L0.14_film_fit"] = {**{k: v for k, v in C2L.items() if k != "kind"},
                                       "train": rmse(resid(C2L, TR, L=0.14)), "holdout": rmse(resid(C2L, HO, L=0.14))}
    # profile of the membrane factor in the maldistribution structure
    prof = []
    for mm in (0.5, 1.0, 2.4, 4.0):
        mk = lambda p, mm=mm: {"kind": "bypass", "c": math.exp(p[0]), "n": p[1], "mm": mm}
        cal, _, s = fit(mk, [L0(0.4 * (mm / 2.4) ** 0.7), 0.6], [L0(1e-4), 0], [L0(5), 2.5], TR)
        row = {"mm": mm, "c": cal["c"], "n": cal["n"], "beta_Qf74": E.calib(cal, E.design(74, 187.5))[2],
               "train": rmse(s.fun), "holdout": rmse(resid(cal, HO))}
        for kap in (1.0, 2.0, 4.0):
            scale_K(kap); r = losses(cal); scale_K(1.0)
            row["kappa%g" % kap] = {"isoamyl": (r["-1"]["isoamyl alcohol"], r["-3"]["isoamyl alcohol"]), "mae": mae(r)}
        prof.append(row)
    out["study3"]["profile_mm"] = prof

    # ---- study 1: joint fit with an aliphatic volatility factor
    def jres(p):
        cal = {"kind": "bypass", "c": math.exp(p[0]), "n": p[1], "mm": math.exp(p[2])}
        scale_K(math.exp(p[3]))
        try:
            r = losses(cal)
            ar = [(r[lab][c] - E.FIG5[c]["exp"][i]) / 3.0 for c in ALI for i, lab in enumerate(("-1", "-3"))]
            return np.concatenate([resid(cal, TR) / 0.15, ar])
        finally:
            scale_K(1.0)
    s = least_squares(jres, [L0(0.4), 0.6, L0(2.4), 0.5], diff_step=1e-3,
                      bounds=([L0(1e-4), 0, L0(0.05), L0(0.25)], [L0(5), 2.5, L0(50), L0(10)]))
    C4 = {"kind": "bypass", "c": math.exp(s.x[0]), "n": s.x[1], "mm": math.exp(s.x[2])}
    kap = math.exp(s.x[3])

    cases = {"C0 film-only DoE (0.0073 Re^0.8)": ({"kind": "filmonly", "mm": 1.0}, 1.0),
             "C1 Diban 2008 factors": ({"kind": "const", "eta": 0.621, "mm": 2.17}, 1.0),
             "C2 film-limited refit": (C2, 1.0),
             "C3 maldistribution + membrane": (C3, 1.0),
             "C4 C3 + aliphatic volatility (joint)": (C4, kap)}
    for name, (cal, k) in cases.items():
        scale_K(k)
        r = losses(cal)
        rec = {"params": {kk: float(v) for kk, v in cal.items() if kk != "kind"}, "kappa": k,
               "eth_train": rmse(resid(cal, TR)), "eth_holdout": rmse(resid(cal, HO)),
               "holdout_by_run": {"Vs%g_%s" % (st[1], st[2]): rmse(resid(cal, [st])) for st in HO},
               "t_minus1": r["-1"]["t"], "t_minus3": r["-3"]["t"],
               "losses": {c: (r["-1"][c], r["-3"][c]) for c in AL}, "aroma_mae": mae(r)}
        scale_K(1.0)
        out["calibrations"][name] = rec
    # volatility sensitivity under the film-limited structure
    sens = {}
    for kk in (1.0, 2.0, 4.0):
        scale_K(kk); r = losses(C2); scale_K(1.0)
        sens["kappa%g" % kk] = (r["-1"]["isoamyl alcohol"], r["-3"]["isoamyl alcohol"])
    out["study1"]["film_limited_volatility_sensitivity_isoamyl"] = sens
    # resistance shares at the start, Qf 74
    d = E.design(74, 187.5)
    shares = {}
    for name, cal in (("C2", C2), ("C3 active fibres", C3)):
        eta, mm, _ = E.calib(cal, d)
        shares[name] = {c: rom.films(d, c, 14.5, 0.0, eta_s=eta, eta_l=1.0, mm=mm)[3]
                        for c in ("ethanol", "isoamyl alcohol", "2-phenylethanol")}
    out["study1"]["resistance_shares_wine_mem_strip"] = shares
    out["study1"]["paper_model_mae"] = {k: float(np.mean([abs(E.FIG5[c][k][i] - E.FIG5[c]["exp"][i])
                                                          for c in AL for i in (0, 1)])) for k in ("mod", "dgm")}
    lv.use_properties("paper", lv.H_D08)
    out["study1"]["D08_partition_2PE"] = {n: (lambda r: (r["-1"]["2-phenylethanol"], r["-3"]["2-phenylethanol"]))(losses(c))
                                          for n, c in (("C2", C2), ("C3", C3))}
    lv.use_properties("model")

    # ---- study 2: Vf/Vs = 5 end state
    eth = om.SPECIES[om.IDX["ethanol"]]
    K = lambda a: om.kaw_matrix(eth, E.T21, om.gL_from_abv(a))
    tot = 375 * 14.5
    cw_eq = brentq(lambda cw: K(cw) * cw - K((tot - 375 * cw) / 75) * (tot - 375 * cw) / 75, 8, 14.49)
    d5 = E.design(65, 75.0)
    eta, mm, beta = E.calib(C3, d5)
    tt, W, S, _ = E.batch(d5, 47, eta, mm, beta=beta, dt=5.0)
    g = np.gradient(om.gL_from_abv(1) * W, tt * 60)
    rows5 = E.FIG3[5][1]
    out["study2"] = {
        "model_equilibrium_feed_strip": (cw_eq, (tot - 375 * cw_eq) / 75),
        "model_45min_feed_strip": (E.at(tt, W, 45), E.at(tt, S, 45)), "data_45min": rows5[-1][1:],
        "phi_making_45min_data_equilibrium": float(K(9.55) * 9.55 / (K(12.55) * 12.55)),
        "model_flux_45": float(-E.VF * 1e3 * np.interp(45, tt, g) / E.AREA), "paper_GC_flux_45": 0.001,
        "data_series_flux_30_42": (rows5[-3][1] - rows5[-2][1]) * 7.89 * 0.375 / ((rows5[-2][0] - rows5[-3][0]) * 60) / 0.18,
        "data_series_flux_42_45": (rows5[-2][1] - rows5[-1][1]) * 7.89 * 0.375 / ((rows5[-1][0] - rows5[-2][0]) * 60) / 0.18}
    for phi in (1.0, 0.95, 0.9, 0.806):
        out["study2"]["rmse_all_phi%g" % phi] = rmse(resid(C2, TR + HO, phi_w=phi))
    s = least_squares(lambda p: resid({"kind": "re", "c": math.exp(p[0]), "n": 0.8, "mm": math.exp(p[1])}, TR + HO, phi_w=p[2]),
                      [L0(0.008), 0.0, 0.95], diff_step=1e-3, bounds=([L0(1e-4), L0(0.2), 0.5], [L0(5), L0(20), 1.2]))
    J = s.jac; s2 = np.sum(s.fun ** 2) / (len(s.fun) - 3)
    out["study2"]["phi_joint"] = float(s.x[2])
    out["study2"]["phi_joint_se"] = float(np.sqrt(np.diag(np.linalg.inv(J.T @ J) * s2))[2])
    out["study2"]["rmse_phi_joint"] = rmse(s.fun)
    # data ethanol balance
    out["data_balance"] = {r: (375 * rows[-1][1] + Vs * rows[-1][2]) / (375 * 14.5) for r, (Vs, rows) in E.FIG3.items()}
    out["n_train_points"] = len(resid(C2, TR))
    json.dump(out, open(outdir.rstrip("/") + "/es21_studies.json", "w"), indent=1, default=float)
    return out


if __name__ == "__main__":
    o = main(sys.argv[1] if len(sys.argv) > 1 else ".")
    for n, v in o["calibrations"].items():
        print("%-40s eth %.3f/%.3f  aroma MAE %.1f  %s" % (n, v["eth_train"], v["eth_holdout"], v["aroma_mae"],
              {k: round(x, 4) for k, x in v["params"].items()}))

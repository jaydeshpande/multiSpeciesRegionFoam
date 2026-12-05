"""
odcfd.py - CFD-coupled process model for hollow-fibre osmotic distillation (OD)
of wine.

Workflow
  1. build_spec(design)   -> speciesPartitionFluid unit-cell case (one fibre with its
                             Happel free-surface shell cell), every compound in both
                             directions (wine->strip "f", strip->wine "r"), at several
                             wine/strip ethanol contents.
  2. CFD (OpenFOAM, speciesPartitionFluid, frozen fully developed flow).
  3. transfer(result, spec) -> per-pass transfer matrices
         [c_wine_out ]   [a  b] [c_wine_in ]
         [c_strip_out] = [c  d] [c_strip_in ]
     for each compound and ethanol level (exact for the linear, dilute problem).
  4. batch(design, T)      -> recirculating batch: well-mixed wine and strip tanks,
                             module = N identical unit cells, water vapour transport
                             through the membrane, volume change, ABV target.

Thermodynamic and transport properties come from od_model.py (Sander Henry constants
with van 't Hoff, van Laar ethanol activity, Wilke-Chang liquid diffusivity, Fuller gas
diffusivity, dusty-gas membrane diffusivity).
"""
import json
import math
import numpy as np
import od_model as om

R = om.R
# compound key -> (name in od_model, short code used as OpenFOAM field prefix)
COMPOUNDS = {
    "ethanol": "et",
    "ethyl butanoate": "eb",
    "isoamyl acetate": "ia",
    "ethyl octanoate": "eo",
    "acetaldehyde": "ac",
    "linalool": "li",
    "isoamyl alcohol": "il",
    "2-phenylethanol": "pe",
}
AROMA = [k for k in COMPOUNDS if k != "ethanol"]


def sp_of(name):
    return om.SPECIES[om.IDX[name]]


def membrane_Deff(sp, T, d_pore, eps, tau, gas="air", P_atm=1.0):
    """Dusty-gas (Knudsen + molecular in series) effective diffusivity of the
    gas-filled pore space, referred to the gas-phase concentration."""
    Dm = om.D_gas(sp, gas, T, P_atm)
    Dkn = (d_pore / 3.0) * math.sqrt(8 * R * T / (math.pi * sp.M))
    return (eps / tau) / (1.0 / Dkn + 1.0 / Dm)


def happel_mean_shape(ro, rH):
    def F(r):
        return ro ** 2 * r ** 2 / 2 - r ** 4 / 4 + 2 * rH ** 2 * (r ** 2 / 2 * math.log(r / ro) - r ** 2 / 4)
    return (F(rH) - F(ro)) * 2 / (rH ** 2 - ro ** 2)


DEFAULT = dict(
    n_fib=2300, r_i=110e-6, r_o=150e-6, L=0.113, phi=0.45, eps=0.40, tau=2.5, d_pore=0.03e-6,
    wine_side="shell", Q_w=74e-6 / 60, Q_s=39e-6 / 60, T=294.15, pore_gas="air",
    abv0=14.5, abv_target=11.5, abv_levels=None, strip_abv_levels=(0.0, 4.0), aroma_strip_abv=0.0,
    V_w=0.375e-3, V_s=0.1875e-3, mesh="m", iters=16,
)

MESH = {"c": (200, 25, 6, 20), "m": (400, 50, 12, 40), "f": (800, 100, 24, 80)}


def geometry(d):
    rH = d["r_o"] / math.sqrt(d["phi"])
    A_l = d["n_fib"] * math.pi * d["r_i"] ** 2
    A_s = d["n_fib"] * math.pi * (rH ** 2 - d["r_o"] ** 2)
    if d["wine_side"] == "lumen":
        Ul, Us = d["Q_w"] / A_l, d["Q_s"] / A_s
    else:
        Ul, Us = d["Q_s"] / A_l, d["Q_w"] / A_s
    return rH, Ul, Us


def abv_levels(d):
    if d.get("abv_levels"):
        return list(d["abv_levels"])
    a0, a1 = d["abv0"], d["abv_target"]
    return [a0, 0.5 * (a0 + a1), a1]


def species_list(d):
    """List of (field name, compound, wine abv, strip abv, direction, props)."""
    T = d["T"]
    out = []
    lev = abv_levels(d)

    def props(comp, aw, as_):
        sp = sp_of(comp)
        gw, gs = om.gL_from_abv(aw), om.gL_from_abv(as_)
        return dict(
            K_w=om.kaw_matrix(sp, T, gw), K_s=om.kaw_matrix(sp, T, gs),
            D_w=om.D_liquid(sp, T, om.mu_wine(T, gw)), D_s=om.D_liquid(sp, T, om.mu_wine(T, gs)),
            D_m=membrane_Deff(sp, T, d["d_pore"], d["eps"], d["tau"], d["pore_gas"]))
    for i, aw in enumerate(lev):
        for j, as_ in enumerate(d["strip_abv_levels"]):
            p = props("ethanol", aw, as_)
            for dr in "fr":
                out.append(("et_w%d_s%d_%s" % (i, j, dr), "ethanol", aw, as_, dr, p))
    aro_lev = [d["aroma_abv"]] if d.get("aroma_abv") is not None else [lev[0], lev[-1]]
    for comp in (AROMA if d.get("aroma", True) else []):
        for i, aw in enumerate(aro_lev):
            p = props(comp, aw, d["aroma_strip_abv"])
            for dr in "fr":
                out.append(("%s_w%d_%s" % (COMPOUNDS[comp], i, dr), comp, aw, d["aroma_strip_abv"], dr, p))
    return out


def build_spec(case, design):
    d = dict(DEFAULT); d.update(design)
    rH, Ul, Us = geometry(d)
    nx, nl, nm, ns = MESH[d["mesh"]]
    sps = []
    for name, comp, aw, as_, dr, p in species_list(d):
        cw, cs = (1.0, 0.0) if dr == "f" else (0.0, 1.0)
        if d["wine_side"] == "lumen":
            e = dict(D_lumen=p["D_w"], K_lumen=p["K_w"], Cin_lumen=cw, D_shell=p["D_s"], K_shell=p["K_s"], Cin_shell=cs)
        else:
            e = dict(D_lumen=p["D_s"], K_lumen=p["K_s"], Cin_lumen=cs, D_shell=p["D_w"], K_shell=p["K_w"], Cin_shell=cw)
        e.update(name=name, D_mem=p["D_m"])
        sps.append(e)
    spec = {"case": case, "mode": "full", "solver": "partition",
            "geom": {"r_i": d["r_i"], "r_o": d["r_o"], "L": d["L"], "r_H": rH},
            "mesh": {"nx": nx, "nl": nl, "nm": nm, "ns": ns, "gl": 0.1, "gs": 8.0},
            "flow": {"U_lumen": Ul, "U_shell": Us, "nu_lumen": 1e-6, "nu_shell": 1e-6},
            "species": sps, "T": d["T"],
            "time": {"steady": True, "dt": 1, "end": d["iters"], "write": d["iters"], "nOuter": 1, "foEvery": 1},
            "design": d}
    return spec


def transfer(result, spec):
    """Per-pass transfer coefficients from a finished CFD result."""
    d = spec["design"]
    fo = result["fo"]
    wout = "lumen_x1" if d["wine_side"] == "lumen" else "shell_x0"
    sout = "shell_x0" if d["wine_side"] == "lumen" else "lumen_x1"

    def outlet(p, n):
        f = [v for k, v in fo[p]["flux"].items() if "(" + n + ")" in k][0]
        return f / list(fo[p]["Q"].values())[-1]
    T = {}
    for name, comp, aw, as_, dr, p in species_list(d):
        base = name[:-2]
        T.setdefault(base, {"compound": comp, "abv_w": aw, "abv_s": as_})
        if dr == "f":
            T[base]["a"] = outlet(wout, name); T[base]["c"] = outlet(sout, name)
        else:
            T[base]["b"] = outlet(wout, name); T[base]["d"] = outlet(sout, name)
    # mass-balance check (exact for the CFD up to axial diffusion through the end faces)
    Qw = abs(list(fo[wout]["Q"].values())[-1]); Qs = abs(list(fo[sout]["Q"].values())[-1])
    for k, t in T.items():
        t["mb_f"] = (Qw * (1 - t["a"]) - Qs * t["c"]) / max(Qw * (1 - t["a"]), 1e-300)
        t["mb_r"] = (Qs * (1 - t["d"]) - Qw * t["b"]) / max(Qs * (1 - t["d"]), 1e-300)
    return T


def _ethanol_T(T, abv_w, abv_s):
    """Bilinear interpolation of the ethanol transfer matrix in wine and strip ABV."""
    ent = [t for t in T.values() if t["compound"] == "ethanol"]
    ws = sorted({t["abv_w"] for t in ent}); ss = sorted({t["abv_s"] for t in ent})

    def get(aw, as_):
        return [t for t in ent if t["abv_w"] == aw and t["abv_s"] == as_][0]

    def bracket(v, grid):
        if v <= grid[0]:
            return grid[0], grid[0], 0.0
        if v >= grid[-1]:
            return grid[-1], grid[-1], 0.0
        for lo, hi in zip(grid[:-1], grid[1:]):
            if lo <= v <= hi:
                return lo, hi, (v - lo) / (hi - lo)
    # extrapolate linearly in wine ABV beyond the grid ends (small ranges only)
    if abv_w < ws[0] or abv_w > ws[-1]:
        lo, hi = (ws[0], ws[1]) if abv_w < ws[0] else (ws[-2], ws[-1])
        fw = (abv_w - lo) / (hi - lo)
    else:
        lo, hi, fw = bracket(abv_w, ws)
    s0, s1, fs = bracket(abv_s, ss)
    out = {}
    for k in "abcd":
        v00, v10 = get(lo, s0)[k], get(hi, s0)[k]
        v01, v11 = get(lo, s1)[k], get(hi, s1)[k]
        out[k] = (1 - fs) * ((1 - fw) * v00 + fw * v10) + fs * ((1 - fw) * v01 + fw * v11)
    return out


def _aroma_T(T, comp, abv_w):
    ent = sorted([t for t in T.values() if t["compound"] == comp], key=lambda t: t["abv_w"])
    lo, hi = ent[0], ent[-1]
    f = (abv_w - lo["abv_w"]) / (hi["abv_w"] - lo["abv_w"]) if hi["abv_w"] != lo["abv_w"] else 0.0
    return {k: (1 - f) * lo[k] + f * hi[k] for k in "abcd"}


def pressure_drop(d):
    """Laminar pressure drops [Pa]: Hagen-Poiseuille lumen, exact Happel cell shell."""
    rH, Ul, Us = geometry(d)
    T = d["T"]
    gw = om.gL_from_abv(d["abv0"])
    mu_w, mu_s = om.mu_wine(T, gw), om.mu_wine(T, 0.0)
    mu_l, mu_sh = (mu_w, mu_s) if d["wine_side"] == "lumen" else (mu_s, mu_w)
    dp_l = 8 * mu_l * Ul * d["L"] / d["r_i"] ** 2
    dp_s = 4 * mu_sh * Us * d["L"] / happel_mean_shape(d["r_o"], rH)
    return dp_l, dp_s


def batch(design, T, dt=10.0, t_max=72 * 3600, strip_mode="tank", strip_aw=1.0,
          aroma_preload=0.0, regen_rate=0.0, regen_leak=1.0, regen_abv=None, preload_abv=None, record=False):
    """Recirculating batch. strip_mode: 'tank' (recirculated strip tank of volume V_s)
    or 'once' (fresh strip each pass). aroma_preload: fraction of wine-equilibrium
    aroma activity loaded into the strip at t = 0 (aroma-locked loop). regen_rate
    [1/s]: continuous ethanol removal from the strip tank, aroma lost at regen_leak
    times the ethanol fractional rate."""
    d = dict(DEFAULT); d.update(design)
    Tk = d["T"]
    comps = list(COMPOUNDS)
    ie = 0
    Cw = np.array([sp_of(c).c0 / (sp_of(c).M * 1e3) for c in comps])
    Cw[ie] = om.gL_from_abv(d["abv0"]) / 46.07 * 1e3
    Vw, Vs = d["V_w"], d["V_s"]
    n0 = Cw * Vw
    Cs = np.zeros(len(comps))
    if aroma_preload > 0:
        g0 = om.gL_from_abv(d["abv0"] if preload_abv is None else preload_abv)
        for i, c in enumerate(comps):
            if c == "ethanol":
                continue
            sp = sp_of(c)
            Cs[i] = aroma_preload * Cw[i] * om.kaw_matrix(sp, Tk, g0) / om.kaw_matrix(sp, Tk, 0.0)
    Qw, Qs = d["Q_w"], d["Q_s"]
    area_i = d["n_fib"] * 2 * math.pi * d["r_i"] * d["L"]
    Dw_eff = (d["eps"] / d["tau"]) / (1 / ((d["d_pore"] / 3) * math.sqrt(8 * R * Tk / (math.pi * 0.018015)))
                                     + 1 / om.D_gas_water(d["pore_gas"], Tk, 1.0))
    km_w = Dw_eff / (d["r_i"] * math.log(d["r_o"] / d["r_i"]))   # per inner area, gas-phase basis
    t = 0.0
    water_in = 0.0
    etoh_removed = 0.0
    hist = []
    while t < t_max:
        abv_w = om.abv_from_gL(Cw[ie] * 46.07 / 1e3)
        abv_s = om.abv_from_gL(Cs[ie] * 46.07 / 1e3)
        if abv_w <= d["abv_target"]:
            break
        Cw_out = np.zeros_like(Cw); Cs_out = np.zeros_like(Cs)
        for i, c in enumerate(comps):
            if c != "ethanol" and not any(t["compound"] == c for t in T.values()):
                Cw_out[i], Cs_out[i] = Cw[i], Cs[i]
                continue
            m = _ethanol_T(T, abv_w, abv_s) if c == "ethanol" else _aroma_T(T, c, abv_w)
            Cw_out[i] = m["a"] * Cw[i] + m["b"] * Cs[i]
            Cs_out[i] = m["c"] * Cw[i] + m["d"] * Cs[i]
        rate = Qw * (Cw - Cw_out)                      # mol/s leaving the wine
        n = Cw * Vw - dt * rate
        aw_w = om.water_activity(om.gL_from_abv(abv_w))
        aw_s = min(strip_aw, om.water_activity(om.gL_from_abv(abv_s)) + 0.012)
        Jw = km_w * om.psat_water(Tk) * (aw_s - aw_w) / (R * Tk)   # mol/m2/s, + into wine
        dV = Jw * area_i * dt * 18.015e-6 - rate[ie] * dt * 58.4e-6
        water_in += Jw * area_i * dt * 18.015e-6
        etoh_removed += rate[ie] * dt
        Vw = Vw + dV
        Cw = n / Vw
        if strip_mode == "tank":
            ns_ = Cs * Vs + dt * Qs * (Cs_out - Cs)
            Vs = Vs - Jw * area_i * dt * 18.015e-6 + rate[ie] * dt * 58.4e-6
            Cs = ns_ / Vs
            if regen_rate > 0:
                Cs[ie] -= regen_rate * dt * Cs[ie]
                for i in range(1, len(comps)):
                    Cs[i] -= min(regen_rate * regen_leak * dt, 1.0) * Cs[i]
            if regen_abv is not None:
                # set-point regenerator: holds the loop at regen_abv; removes the
                # aroma fraction regen_leak x (fraction of loop ethanol it removes)
                cset = om.gL_from_abv(regen_abv) / 46.07 * 1e3
                if Cs[ie] > cset:
                    frac = (Cs[ie] - cset) / Cs[ie]
                    Cs[ie] = cset
                    for i in range(1, len(comps)):
                        Cs[i] *= max(0.0, 1.0 - regen_leak * frac)
        if record and int(round(t / dt)) % max(1, int(60 / dt)) == 0:
            hist.append([t / 60, abv_w, abv_s, Jw, *(Cw * Vw / n0)])
        t += dt
    flux0 = None
    res = {
        "time_min": t / 60, "abv_final": om.abv_from_gL(Cw[ie] * 46.07 / 1e3),
        "retained": {c: float(Cw[i] * Vw / n0[i]) for i, c in enumerate(comps)},
        "conc_ratio": {c: float(Cw[i] / (n0[i] / d["V_w"])) for i, c in enumerate(comps)},
        "water_in_pct": water_in / d["V_w"] * 100, "volume_change_pct": (Vw - d["V_w"]) / d["V_w"] * 100,
        "etoh_removed_g": etoh_removed * 46.07, "area_i": area_i,
        "mean_etoh_flux_g_m2_s": etoh_removed * 46.07 / area_i / max(t, 1),
    }
    if record:
        res["hist"] = hist
    return res

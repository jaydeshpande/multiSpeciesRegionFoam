"""lit_val.py - check the process model against published osmotic-distillation data.

Datasets (all PP or PVDF hollow-fibre contactors, water strip):
  D08  Diban et al., J. Membr. Sci. 311 (2008) 136-146: Liqui-Cel Extra-Flow 2.5x8 (X50, 1.4 m2),
       wine shell / water lumen, once-through, 25 C; ethanol and 8 aroma losses per pass, Exp. 3-5.
  D13  Diban et al., IFSET 20 (2013) 259-268: Liqui-Cel 4x28 Extra-Flow (X50, 19.3 m2, 32,500 fibres,
       L 0.63 m), wine shell, recirculated 75 L wine / 35-50 L water, 15 C; real wines.
  L13  Liguori et al., Food Bioprocess Technol. 6 (2013) 2514: Liqui-Cel 0.5x1 micromodule
       (100 cm2, 700 fibres), wine shell, single pass, 15-35 C; 18 ethanol fluxes.
  V09  Varavuth et al., Sep. Purif. Technol. 66 (2009) 313: PVDF (0.2 um), 36 fibres 0.65/1.0 mm,
       L 0.18 m, WINE IN LUMEN, 30-40 C; ethanol fluxes vs velocity and temperature.
  C19  Corona et al., Eur. Food Res. Technol. 245 (2019) 2601: Liqui-Cel 1.7x5.5, wine shell 1.5 L/min
       (1 L), water lumen 0.5 L/min (0.5 L), 10 C, 40 min cycles; ethanol and aroma per cycle.

Property sets:
  'model' - the partition coefficients used in the DoE (od_model.py)
  'paper' - the partition coefficients measured by phase-ratio variation in D08 (25 C) / D13 (15 C)
"""
import math, json, sys, copy
import numpy as np
import od_model as om
import odcfd, rom

R = 8.314
# --- add compounds the papers report but the DoE did not carry (Sander 2015 compilation values)
_NEW = [
    om.Sp("ethyl acetate", 5.9e-2, 3600, 0.08811, om.lebas(4, 8, 2), om.fuller_volume(4, 8, 2), 0.65, 50.0, "ester"),
    om.Sp("ethyl decanoate", 1.0e-2, 7200, 0.20032, om.lebas(12, 24, 2), om.fuller_volume(12, 24, 2), 0.40, 0.2, "ester"),
    om.Sp("2-phenylethyl acetate", 1.1, 7000, 0.16420, om.lebas(10, 12, 2, ring=1), om.fuller_volume(10, 12, 2, ring=1), 0.80, 0.3, "ester"),
]
for s in _NEW:
    if s.name not in om.IDX:
        om.SPECIES.append(s); om.IDX[s.name] = len(om.SPECIES) - 1

# --- measured liquid/air partition coefficients H [Pa m3/mol]: (water, wine), wine at ~13 % v/v
H_D08 = {"T": 298.15, "abv": 13.0, "H": {
    "ethyl acetate": (14.60, 9.25), "isoamyl acetate": (32.55, 20.35), "isoamyl alcohol": (0.90, 0.41),
    "ethyl hexanoate": (30.24, 21.94), "ethyl octanoate": (51.36, 26.28), "linalool": (1.61, 0.37),
    "2-phenylethyl acetate": (1.24, 1.09), "2-phenylethanol": (0.52, 0.24)}}
H_D13 = {"T": 288.15, "abv": 13.0, "H": {   # water at pH 3 (stripping pH of Exp. 2-3)
    "isoamyl alcohol": (19.6, 9.6), "isoamyl acetate": (54.3, 19.3), "ethyl hexanoate": (102.4, 38.7),
    "ethyl octanoate": (169.2, 80.4), "ethyl decanoate": (286.7, 147.9)}}
H_D13_pH7 = {"isoamyl alcohol": 8.6, "isoamyl acetate": 43.9, "ethyl hexanoate": 73.5,
             "ethyl octanoate": 157.1, "ethyl decanoate": 42.1}

_ORIG_KAW = om.kaw_matrix


def use_properties(mode, table=None, water_override=None):
    """Patch od_model.kaw_matrix. mode 'model' restores the DoE property set."""
    if mode == "model":
        om.kaw_matrix = _ORIG_KAW
        return
    Tr, abv_r, H = table["T"], table["abv"], dict(table["H"])
    if water_override:
        H = {k: (water_override.get(k, v[0]), v[1]) for k, v in H.items()}
    gr = om.gL_from_abv(abv_r)

    def kaw(sp, T, etoh_gL, factor_scale=1.0):
        if sp.name not in H:
            return _ORIG_KAW(sp, T, etoh_gL, factor_scale)
        hw, hwine = H[sp.name]
        x = min(etoh_gL / gr, 1.5)
        h = hw * (hwine / hw) ** x                      # log-linear in ethanol between water and wine
        h *= math.exp(-sp.dlnH * (1.0 / T - 1.0 / Tr))  # van 't Hoff, slope from the model
        return h / (R * T)
    om.kaw_matrix = kaw


# --------------------------------------------------------------------------------------------
def module(n_fib, ri, ro, L, phi, eps, tau, d_pore, wine_side, Qw, Qs, T):
    return dict(odcfd.DEFAULT, n_fib=n_fib, r_i=ri, r_o=ro, L=L, phi=phi, eps=eps, tau=tau, d_pore=d_pore,
                wine_side=wine_side, Q_w=Qw, Q_s=Qs, T=T, pore_gas="air")


def shell_Re(d, abv):
    rH, Ul, Us = odcfd.geometry(d)
    dh = 2 * (rH ** 2 - d["r_o"] ** 2) / d["r_o"]
    g = om.gL_from_abv(abv) if d["wine_side"] == "shell" else 0.0
    return 990 * Us * dh / om.mu_wine(d["T"], g)


def one_pass(d, comp, abv_w, abv_s, eta):
    return rom.per_pass(d, comp, abv_w, abv_s, eta_s=eta)


def single_pass_losses(d, abv_in, comps, eta):
    """Once-through, fresh strip: fraction of each compound removed from the wine."""
    out = {}
    p = one_pass(d, "ethanol", abv_in, 0.0, eta)
    out["ethanol_drop_abv"] = abv_in * (1 - p["a"])
    for c in comps:
        out[c] = 1 - one_pass(d, c, abv_in, 0.0, eta)["a"]
    return out


def batch(d, Vw, Vs, abv0, t_end, comps, eta, dt=10.0, renew_every=None):
    """Recirculated wine and strip tanks (well mixed), counter-current module, no volume change.
    Returns ethanol (%v/v) and fractional aroma losses at t_end."""
    Cw = {"ethanol": abv0}; Cs = {"ethanol": 0.0}
    for c in comps:
        Cw[c], Cs[c] = 1.0, 0.0
    Qw, Qs = d["Q_w"], d["Q_s"]
    t, cache = 0.0, {}
    hist = []
    while t < t_end - 1e-9:
        if renew_every and t > 0 and abs(t / renew_every - round(t / renew_every)) < 1e-9:
            Cs = {k: 0.0 for k in Cs}
        key = (round(Cw["ethanol"], 2), round(Cs["ethanol"], 2))
        if key not in cache:
            cache[key] = {c: one_pass(d, c, key[0], key[1], eta) for c in ["ethanol"] + comps}
        P = cache[key]
        nw, ns = dict(Cw), dict(Cs)
        for c, m in P.items():
            wo = m["a"] * Cw[c] + m["b"] * Cs[c]
            so = m["c"] * Cw[c] + m["d"] * Cs[c]
            nw[c] = Cw[c] + dt * Qw / Vw * (wo - Cw[c])
            ns[c] = Cs[c] + dt * Qs / Vs * (so - Cs[c])
        Cw, Cs = nw, ns
        t += dt
        hist.append((t, Cw["ethanol"], Cs["ethanol"]))
    return {"abv": Cw["ethanol"], "abv_strip": Cs["ethanol"], "loss": {c: 1 - Cw[c] for c in comps}, "hist": hist}


def fit_eta(f, target, lo=1e-3, hi=1.0):
    from scipy.optimize import brentq
    g = lambda le: f(math.exp(le)) - target
    try:
        return math.exp(brentq(g, math.log(lo), math.log(hi), xtol=1e-6))
    except ValueError:
        return float("nan")


def set_T_slope(s, Tref=293.15):
    """Empirical: scale the temperature sensitivity of every liquid/gas partition coefficient
    by s (s = 1: thermodynamic van 't Hoff; s < 1: weaker apparent temperature effect, as the
    OD data show, e.g. through temperature polarisation). Values at Tref are unchanged."""
    base = om.kaw_matrix if not hasattr(om, "_kaw_unscaled") else om._kaw_unscaled
    om._kaw_unscaled = base
    if s == 1.0:
        om.kaw_matrix = base
        return
    def kaw(sp, T, g, factor_scale=1.0):
        Teff = 1.0 / (1.0 / Tref + s * (1.0 / T - 1.0 / Tref))
        return base(sp, Teff, g, factor_scale) * Teff / T   # keep the R*T conversion at the true T
    om.kaw_matrix = kaw

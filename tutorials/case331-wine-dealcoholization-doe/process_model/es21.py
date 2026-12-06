"""es21.py - validation against Esteras-Saz et al., Sep. Purif. Technol. 270 (2021) 118793.

Module: 3M Liqui-Cel MiniModule 1x5.5 X50 (PP, 0.18 m2, 2300 fibres 220/300 um, pore 0.03 um,
eps 0.4, tau 2.5, parallel flow, no baffle). Tempranillo 14.5 % v/v in the shell (Qf), water in the
lumen (Qs = 39 mL/min), both tanks recirculated, Vf = 375 mL, 21 C.

Digitised from the paper's figures (this work, read off 110-dpi renders, +-0.1 % v/v typical):
  FIG3[ratio]  : feed and strip ethanol (% v/v) vs time, Qf 65 mL/min, Vs = 75 / 187.5 / 375 mL
  FIG4[Qf]     : feed ethanol vs time at Vf/Vs = 2 (Vs 187.5 mL), Qf 21 / 40 / 65 / 74 mL/min
  FIG5[alcohol]: % lost from the wine at -1 and -3 % v/v ethanol (Vf/Vs 2, best conditions, Qf 74)
                 experimental, the paper's modified-Rm model and its plain dusty-gas model
"""
import math
import numpy as np
import od_model as om
import odcfd, rom
import lit_val  # noqa: F401  (adds ethyl acetate etc. to the species list)

# --------------------------------------------------------------------------------- data
FIG3 = {  # Vf/Vs: (Vs mL, [(t, feed, strip)])
    5: (75.0, [(0, 14.5, 0.0), (5, 13.95, 2.3), (10, 13.6, 4.4), (20, 13.05, 7.65), (25, 12.85, 8.75),
               (30, 12.75, 9.25), (42, 12.6, 9.6), (45, 12.55, 9.55)]),
    2: (187.5, [(0, 14.5, 0.0), (5, 14.1, 1.2), (10, 13.75, 2.1), (15, 13.4, 2.9), (20, 12.95, 3.55),
                (25, 12.6, 4.2), (35, 12.0, 5.35), (40, 11.75, 5.85), (45, 11.5, 6.3)]),
    1: (375.0, [(0, 14.5, 0.0), (5, 13.85, 0.75), (10, 13.35, 1.35), (15, 12.95, 1.9), (30, 11.75, 3.1),
                (35, 11.45, 3.45), (45, 10.9, 3.85)]),
}
FIG4 = {  # Qf mL/min: [(t, feed)] at Vs = 187.5 mL
    21: [(0, 14.5), (5, 14.1), (10, 13.95), (15, 13.8), (20, 13.6), (25, 13.4), (28, 13.3), (30, 13.2),
         (45, 12.65), (57, 12.3), (70, 11.95), (97, 11.45)],
    40: [(0, 14.5), (5, 14.0), (10, 13.8), (15, 13.5), (20, 13.25), (25, 13.0), (30, 12.75), (45, 12.2),
         (66, 11.5)],
    65: [(0, 14.5), (5, 14.05), (10, 13.7), (20, 12.9), (25, 12.6), (35, 12.0), (40, 11.75), (45, 11.55)],
    74: [(0, 14.5), (5, 14.05), (15, 13.25), (20, 12.9), (25, 12.5), (30, 12.2), (35, 11.85), (50, 11.05)],
}
FIG5 = {  # compound: {"exp": (-1, -3), "mod": (...), "dgm": (...)}  % lost
    "isoamyl alcohol": {"exp": (16.0, 35.5), "mod": (20.0, 31.0), "dgm": (29.5, 32.5)},
    "isobutanol":      {"exp": (17.5, 40.5), "mod": (22.0, 31.0), "dgm": (29.5, 32.5)},
    "1-hexanol":       {"exp": (13.0, 32.0), "mod": (15.5, 28.5), "dgm": (29.0, 32.5)},
    "2-phenylethanol": {"exp": (1.8, 2.3), "mod": (0.0, 1.0), "dgm": (11.5, 27.0)},
    "benzyl alcohol":  {"exp": (0.6, 6.5), "mod": (0.0, 2.6), "dgm": (13.5, 28.5)},
}
TABLE3 = {  # paper's own model, condition: (Qf, Vs, Kf, KG [g m-2 s-1 Pa-1], error %)
    1: (65, 75, 2.91e-6, 31.8e-6, 1.8), 2: (65, 375, 2.91e-6, 31.8e-6, 3.8), 3: (65, 187.5, 2.91e-6, 31.8e-6, 4.5),
    4: (21, 187.5, 1.24e-6, 27.9e-6, 11.0), 5: (40, 187.5, 2.02e-6, 30.4e-6, 8.3), 6: (74, 187.5, 3.20e-6, 32.1e-6, 3.4)}

# ------------------------------------------------------------------- extra compounds (Fig. 5)
# Henry solubilities Hscp [mol m-3 Pa-1] at 298 K and d lnH/d(1/T) [K], Sander compilation
# (henrys-law.org): isobutanol Burkholder 2019; 1-hexanol Plyasunov & Shock 2000; benzyl alcohol
# Chao 2017 (no temperature slope given: 7200 K taken from 2-phenylethanol, Brockbank 2013).
# etoh_f (volatility left at 13 % v/v ethanol) is an assumption by analogy with isoamyl alcohol.
_NEW = [
    om.Sp("isobutanol", 0.83, 7200, 0.07412, om.lebas(4, 10, 1), om.fuller_volume(4, 10, 1), 0.85, 50.0, "higher alcohol"),
    om.Sp("1-hexanol", 0.66, 8200, 0.10217, om.lebas(6, 14, 1), om.fuller_volume(6, 14, 1), 0.80, 2.0, "higher alcohol"),
    om.Sp("benzyl alcohol", 17.0, 7200, 0.10814, om.lebas(7, 8, 1, ring=1), om.fuller_volume(7, 8, 1, ring=1), 0.90, 0.5, "higher alcohol"),
]
for _s in _NEW:
    if _s.name not in om.IDX:
        om.SPECIES.append(_s); om.IDX[_s.name] = len(om.SPECIES) - 1
ALCOHOLS = list(FIG5)

T21 = 294.15
VF = 375e-6
AREA = 0.18


def design(Qf, Vs, L=0.113, Qs=39.0):
    d = dict(odcfd.DEFAULT)
    d.update(n_fib=2300, r_i=110e-6, r_o=150e-6, L=L, phi=0.45, eps=0.40, tau=2.5, d_pore=0.03e-6,
             wine_side="shell", Q_w=Qf * 1e-6 / 60, Q_s=Qs * 1e-6 / 60, T=T21, pore_gas="air",
             V_w=VF, V_s=Vs * 1e-6, abv0=14.5)
    return d


def shell_Re(d, abv=14.5):
    rH, Ul, Us = odcfd.geometry(d)
    dh = 2 * (rH ** 2 - d["r_o"] ** 2) / d["r_o"]
    return 990 * Us * dh / om.mu_wine(d["T"], om.gL_from_abv(abv))


def calib(cal, d):
    """(eta_s, mm, beta) for a calibration dict:
    kind 'filmonly' : DoE calibration eta = 0.0073 Re^0.8, ideal membrane
    kind 'const'    : eta, mm given
    kind 're'       : eta = c Re^n (n default 0.8), mm given
    kind 'bypass'   : ideal shell film (eta = 1), mm given, active fraction beta = c Re^n"""
    k = cal["kind"]
    if k == "filmonly":
        return eta_filmonly(d), 1.0, 1.0
    if k == "const":
        return cal["eta"], cal["mm"], 1.0
    if k == "re":
        return min(1.0, cal["c"] * shell_Re(d) ** cal.get("n", 0.8)), cal["mm"], 1.0
    if k == "bypass":
        return cal.get("eta", 1.0), cal["mm"], min(1.0, cal["c"] * shell_Re(d) ** cal.get("n", 0.8))
    raise ValueError(k)


def eta_filmonly(d):
    """Original DoE calibration: shell-film efficiency 0.0073 Re^0.80 (membrane ideal)."""
    return min(1.0, 0.0073 * shell_Re(d) ** 0.80)


# ------------------------------------------------------------------------- transfer model
def per_pass(d, comp, abv_w, abv_s, eta_s, mm, phi_w=1.0, beta=1.0):
    """rom.per_pass with an optional wine-matrix activity factor phi_w on the wine-side
    partition coefficient of ethanol (phi_w < 1: the wine holds ethanol more strongly than an
    ethanol-water mixture of the same strength), and an optional active-fibre fraction beta
    (shell-side maldistribution: a fraction beta of the fibres, with their share of both flows,
    exchanges as designed; the rest of both streams bypasses and mixes at the outlets)."""
    if beta < 1.0:
        a_, b_, c_, d_ = per_pass(d, comp, abv_w, abv_s, eta_s, mm, phi_w, 1.0)
        return 1 - beta + beta * a_, beta * b_, beta * c_, 1 - beta + beta * d_
    Kw, Ks, Rt, sh = rom.films(d, comp, abv_w, abv_s, eta_s=eta_s, eta_l=1.0, mm=mm)
    if comp == "ethanol" and phi_w != 1.0:
        Rt = Rt + (phi_w - 1.0) * sh[0] * Rt
        Kw = Kw * phi_w
    rH, Ul, Us = odcfd.geometry(d)
    ri = d["r_i"]
    a_l, a_s = math.pi * ri ** 2, math.pi * (rH ** 2 - d["r_o"] ** 2)
    qw, qs = (Us * a_s, Ul * a_l)            # wine in the shell
    A = 2 * math.pi * ri * d["L"]
    al, be = Kw / Rt, Ks / Rt
    M = np.array([[-al / qw, be / qw], [-al / qs, be / qs]])
    E = rom._expm(M * A)

    def solve(cw_in, cs_in):
        s0 = (cs_in - E[1, 0] * cw_in) / E[1, 1]
        return E[0, 0] * cw_in + E[0, 1] * s0, s0
    a_, c_ = solve(1.0, 0.0)
    b_, d_ = solve(0.0, 1.0)
    return a_, b_, c_, d_


def batch(d, t_end_min, eta_s, mm, phi_w=1.0, comps=(), abv0=14.5, dt=5.0, res=0.02, beta=1.0):
    """Two well-mixed recirculated tanks, counter-current module, constant volumes.
    eta_s may be a dict {compound: shell-film efficiency} (e.g. from the resolved-bundle study, shellfe.py).
    Returns arrays t (min), feed and strip ethanol (% v/v), and aroma fractions left in the wine."""
    Vw, Vs, Qw, Qs = d["V_w"], d["V_s"], d["Q_w"], d["Q_s"]
    cw, cs = abv0, 0.0
    aw = {c: 1.0 for c in comps}; as_ = {c: 0.0 for c in comps}
    cache = {}
    T, W, S, A = [0.0], [cw], [cs], [dict(aw)]
    n = int(round(t_end_min * 60 / dt))
    for i in range(n):
        key = (round(cw / res) * res, round(cs / res) * res)
        if key not in cache:
            cache[key] = {c: per_pass(d, c, key[0], key[1], eta_s[c] if isinstance(eta_s, dict) else eta_s, mm, phi_w, beta)
                          for c in ("ethanol",) + tuple(comps)}
        P = cache[key]
        a, b, c_, d_ = P["ethanol"]
        wo, so = a * cw + b * cs, c_ * cw + d_ * cs
        cw, cs = cw + dt * Qw / Vw * (wo - cw), cs + dt * Qs / Vs * (so - cs)
        for c in comps:
            a, b, c_, d_ = P[c]
            wo, so = a * aw[c] + b * as_[c], c_ * aw[c] + d_ * as_[c]
            aw[c], as_[c] = aw[c] + dt * Qw / Vw * (wo - aw[c]), as_[c] + dt * Qs / Vs * (so - as_[c])
        T.append((i + 1) * dt / 60); W.append(cw); S.append(cs); A.append(dict(aw))
    return np.array(T), np.array(W), np.array(S), A


def at(tt, yy, t):
    return float(np.interp(t, tt, yy))


def time_to(tt, yy, level):
    """first time the feed ethanol falls to level (linear interpolation), nan if never."""
    idx = np.where(yy <= level)[0]
    if len(idx) == 0:
        return float("nan")
    i = idx[0]
    if i == 0:
        return 0.0
    return float(tt[i - 1] + (tt[i] - tt[i - 1]) * (yy[i - 1] - level) / (yy[i - 1] - yy[i]))

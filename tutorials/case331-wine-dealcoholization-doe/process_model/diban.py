"""diban.py - Diban et al. data (2008 JMS 311:136; 2013 IFSET 20:259) and a re-implementation of
the Diban 2013 resistance-in-series model, for model-to-model and model-to-experiment checks.

Digitised series (read from the published figures at 220 dpi; reading error about +-1.5 % of axis span):
  D13 Fig. 3  ethanol in wine and strip tanks, Exp. 1-3
  D13 Fig. 4  isoamyl acetate (Exp 1, 2), isoamyl alcohol (Exp 3), ethyl hexanoate (Exp 1-3), both tanks
  D13 Fig. 7  model-only industrial scenario (1000 L wine / 500 L water, 1000 / 300 L/h, 300 min)
  D08 Fig. 6  steady outlet concentrations, Exp. 4 (wine and water)
"""
import math
import numpy as np
from scipy.linalg import expm

R = 8.314

# ------------------------------------------------------------------ Diban 2008 (once-through, 25 C)
D08 = {
    "module": dict(area=1.4, n=9950, di=220e-6, do=300e-6, L=0.149, eps=0.40, tau=2.5, dpore=0.04e-6, delta=40e-6),
    # Qf, Qs [m3/s], feed ethanol, overall ethanol kG [m/s] (Fig. 4)
    "runs": {1: dict(Qf=5.5e-6, Qs=8.7e-6, abv=13.02, kG=8.38e-7),
             2: dict(Qf=5.4e-6, Qs=8.8e-6, abv=10.78, kG=7.33e-7),
             3: dict(Qf=5.6e-6, Qs=9.6e-6, abv=13.32, kG=8.35e-7),
             4: dict(Qf=5.4e-6, Qs=7.6e-6, abv=12.88, kG=10.1e-7),
             5: dict(Qf=1.7e-6, Qs=5.0e-6, abv=13.39, kG=6.42e-7),
             "wine": dict(Qf=5.8e-6, Qs=8.1e-6, abv=13.35, kG=None)},
    # % losses per pass and overall K_G^i [1e-5 g Pa-1 m-2 s-1] (Table 4)
    "loss": {3: {"ethyl acetate": 38.5, "isoamyl acetate": 31.3, "isoamyl alcohol": 24.2, "ethyl hexanoate": 29.3,
                 "ethyl octanoate": 57.5, "linalool": 24.6, "2-phenylethyl acetate": 9.7, "2-phenylethanol": 0.0},
             4: {"ethyl acetate": 48.2, "isoamyl acetate": 38.6, "isoamyl alcohol": 23.9, "ethyl hexanoate": 45.8,
                 "ethyl octanoate": 68.4, "linalool": 30.3, "2-phenylethyl acetate": 20.3, "2-phenylethanol": 0.9},
             5: {"ethyl acetate": 65.2, "isoamyl acetate": 51.8, "isoamyl alcohol": 50.9, "ethyl hexanoate": 65.5,
                 "ethyl octanoate": 98.1, "linalool": 41.8, "2-phenylethyl acetate": 20.1, "2-phenylethanol": 5.6},
             "wine": {"ethyl acetate": 37.4, "isoamyl acetate": 34.9, "isoamyl alcohol": 13.7, "ethyl hexanoate": 33.0,
                      "ethyl octanoate": 67.8, "linalool": 14.5, "2-phenylethyl acetate": 13.6, "2-phenylethanol": 0.0}},
    "KG": {3: {"ethyl acetate": 2.53, "isoamyl acetate": 1.30, "isoamyl alcohol": 26.8, "ethyl hexanoate": 3.23,
               "ethyl octanoate": 3.27, "linalool": 85.6, "2-phenylethyl acetate": 3.95},
           4: {"ethyl acetate": 4.01, "isoamyl acetate": 1.85, "isoamyl alcohol": 35.8, "ethyl hexanoate": 2.17,
               "ethyl octanoate": 3.65, "linalool": 218, "2-phenylethyl acetate": 6.05, "2-phenylethanol": 2.55},
           5: {"ethyl acetate": 2.09, "isoamyl acetate": 0.88, "isoamyl alcohol": 32.0, "ethyl hexanoate": 1.12,
               "ethyl octanoate": 1.03, "linalool": 75.5, "2-phenylethyl acetate": 3.68, "2-phenylethanol": 2.70},
           "wine": {"ethyl acetate": 2.48, "isoamyl acetate": 1.57, "isoamyl alcohol": 17.2, "ethyl hexanoate": 1.45,
                    "ethyl octanoate": 17.4, "linalool": 38.5, "2-phenylethyl acetate": 8.66}},
    # Fig. 6, Exp. 4 steady outlet (mg/kg): feed in, wine out, water out
    "fig6": {"ethyl acetate": (53.8, 27.0, 28.0), "isoamyl alcohol": (390.8, 297.0, 80.0), "linalool": (1.15, 0.80, 0.24),
             "isoamyl acetate": (4.3, 2.65, 2.3), "ethyl hexanoate": (0.68, 0.37, 0.28), "ethyl octanoate": (0.35, 0.11, 0.10),
             "2-phenylethyl acetate": (0.96, 1.08, 0.20), "2-phenylethanol": (23.3, 23.5, 0.3)},
    "H": {"ethyl acetate": (14.60, 9.25), "isoamyl acetate": (32.55, 20.35), "isoamyl alcohol": (0.90, 0.41),
          "ethyl hexanoate": (30.24, 21.94), "ethyl octanoate": (51.36, 26.28), "linalool": (1.61, 0.37),
          "2-phenylethyl acetate": (1.24, 1.09), "2-phenylethanol": (0.52, 0.24)},
}


def d08_drop(run):
    """Per-pass ethanol drop implied by the published overall kG (inverting Eq. 11, H_f = H_s)."""
    r = D08["runs"][run]
    Qf, Qs, A = r["Qf"], r["Qs"], D08["module"]["area"]
    q = Qf / Qs
    beta = q / (1 - q)
    # kG = -(Qf/A) /(1-q) ln[(1+beta) x / (beta x + 1)], x = Cf(L)/Cf(0)
    E = math.exp(-r["kG"] * A * (1 - q) / Qf)
    x = E / ((1 + beta) - beta * E)
    return r["abv"] * (1 - x)


# ------------------------------------------------------------------ Diban 2013 (recirculated, 15 C)
D13 = {
    "module": dict(area=19.3, n=32500, di=220e-6, do=300e-6, L=0.63, eps=0.40, tau=2.5, dpore=0.04e-6, delta=40e-6),
    "runs": {1: dict(abv=11.5, Q=600.0, Vw=75.0, Vs=50.0, t=20, pH=7,
                     init={"isoamyl acetate": 7.35, "ethyl hexanoate": 0.95, "ethyl octanoate": 0.86, "ethyl decanoate": 0.54},
                     final_exp={"ethanol": 10.1, "isoamyl acetate": 5.39, "ethyl hexanoate": 0.60, "ethyl octanoate": 0.62, "ethyl decanoate": 0.41},
                     final_sim={"ethanol": 10.0, "isoamyl acetate": 5.17, "ethyl hexanoate": 0.62, "ethyl octanoate": 0.58, "ethyl decanoate": 0.37}),
             2: dict(abv=13.9, Q=300.0, Vw=75.0, Vs=35.0, t=60, pH=3,
                     init={"isoamyl acetate": 0.25, "ethyl hexanoate": 0.137},
                     final_exp={"ethanol": 9.3, "isoamyl acetate": 0.19, "ethyl hexanoate": 0.09},
                     final_sim={"ethanol": 10.1, "isoamyl acetate": 0.19, "ethyl hexanoate": 0.10}),
             3: dict(abv=13.3, Q=350.0, Vw=75.0, Vs=35.0, t=60, pH=3,
                     init={"isoamyl alcohol": 103.95, "ethyl hexanoate": 0.25},
                     final_exp={"ethanol": 9.0, "isoamyl alcohol": 82.4, "ethyl hexanoate": 0.20},
                     final_sim={"ethanol": 9.6, "isoamyl alcohol": 84.7, "ethyl hexanoate": 0.20})},
    # Fig. 3 digitised: t [min] -> (wine %v/v, strip %v/v)
    "fig3": {1: {0: (11.5, 0.0), 5: (11.05, 0.45), 10: (10.8, 1.15), 15: (10.5, 1.85), 20: (10.1, 2.1)},
             2: {0: (13.9, 0.0), 5: (13.2, 1.55), 10: (12.9, 2.8), 15: (12.15, 3.75), 20: (11.3, 4.55), 25: (10.8, 5.25),
                 30: (10.35, 5.85), 35: (10.0, 6.3), 40: (9.6, 6.75), 45: (9.5, 7.15), 50: (9.4, 7.4), 55: (9.25, 7.7), 60: (9.25, 7.85)},
             3: {0: (13.3, 0.0), 5: (12.55, 1.3), 10: (11.7, 2.45), 15: (11.05, 3.4), 20: (10.5, 4.25), 25: (10.05, 5.15),
                 30: (9.75, 5.7), 35: (9.55, 6.1), 40: (9.3, 6.6), 45: (9.3, 6.95), 50: (9.15, 7.0), 55: (9.15, 7.6), 60: (9.1, 7.75)}},
    "fig3_sim_end": {1: (10.35, 1.8), 2: (10.1, 8.0), 3: (9.6, 7.8)},
    # Fig. 4 simulated plateaus (wine, strip) mg/L, read at the end of each run
    "fig4_sim_end": {(1, "isoamyl acetate"): (5.2, 3.2), (1, "ethyl hexanoate"): (0.62, 0.48),
                     (2, "isoamyl acetate"): (0.193, 0.118), (2, "ethyl hexanoate"): (0.098, 0.075),
                     (3, "isoamyl alcohol"): (85.0, 40.5), (3, "ethyl hexanoate"): (0.200, 0.103)},
    "fig4_exp_end": {(1, "isoamyl acetate"): (5.39, 5.3), (1, "ethyl hexanoate"): (0.60, 0.38),
                     (2, "isoamyl acetate"): (0.185, 0.124), (2, "ethyl hexanoate"): (0.090, 0.073),
                     (3, "isoamyl alcohol"): (82.0, 65.5), (3, "ethyl hexanoate"): (0.200, 0.150)},
    # Fig. 7 (model only): 1000 L wine 1000 L/h shell, 500 L water 300 L/h lumen, pH 3, Garnacha
    "fig7": dict(abv0=14.4, abv_300=12.25, IA=(0.25, 0.203), EH=(0.14, 0.115), text_losses={"isoamyl acetate": 18, "ethyl hexanoate": 19}),
    # Table 5 (15 C): D_feed, D_strip, D_air [m2/s]; H water pH3, pH7, wine [Pa m3/mol]
    "props": {"ethanol": (1.5e-9, 1.4e-9, 1.2e-5, 0.53, 0.53, 0.53),
              "isoamyl alcohol": (9.9e-10, 9.9e-10, 7.9e-6, 19.6, 8.6, 9.6),
              "isoamyl acetate": (8.1e-10, 8.1e-10, 6.3e-6, 54.3, 43.9, 19.3),
              "ethyl hexanoate": (7.6e-10, 7.6e-10, 5.9e-6, 102.4, 73.5, 38.7),
              "ethyl octanoate": (6.8e-10, 6.9e-10, 5.3e-6, 169.2, 157.1, 80.4),
              "ethyl decanoate": (6.2e-10, 6.3e-10, 4.8e-6, 286.7, 42.1, 147.9)},
    "DKn_EtOH": 7.7e-7, "Re_f_per_Lh": 3.1 / 300.0, "Re_s_per_Lh": 15.3 / 300.0,
}


def diban_K(comp, Qf_Lh, Qs_Lh, pH=3, T=288.15, Hset="table5", dh=0.64e-3, nu_f=1.8e-6, nu_s=1.14e-6,
            wine_side="shell", Hpair=None):
    """Diban 2013 overall coefficient per external area, K [mol Pa-1 m-2 s-1], and (Hf, Hs).
    Feed film: Baudot Sh = 0.56 Re^0.62 Sc^0.33 on the shell (Re taken from the paper's stated range);
    strip film: Leveque Sh = 1.62 (d Re Sc / L)^(1/3) in the lumen; membrane: dusty gas for ethanol,
    molecular only (D eps / e tau) for aroma, as in the paper."""
    m = D13["module"]
    Df, Ds, Da, Hw3, Hw7, Hwine = D13["props"][comp]
    if Hpair is not None:
        Hf, Hs = Hpair
    else:
        Hf, Hs = Hwine, (Hw3 if pH == 3 else Hw7)
    if comp == "ethanol":
        Km = (1.0 / (1.0 / D13["DKn_EtOH"] + 1.0 / Da)) / (R * T * m["delta"])     # mol Pa-1 m-2 s-1
    else:
        Km = Da * m["eps"] / (m["delta"] * m["tau"]) / (R * T)
    Ain = m["n"] * math.pi * m["di"] * m["L"]; Aex = m["area"]; Alm = (Aex - Ain) / math.log(Aex / Ain)
    Q_l = Qs_Lh if wine_side == "shell" else Qf_Lh
    Q_sh = Qf_Lh if wine_side == "shell" else Qs_Lh
    Ul = Q_l / 3.6e6 / (m["n"] * math.pi * m["di"] ** 2 / 4)
    D_l = Ds if wine_side == "shell" else Df
    D_sh = Df if wine_side == "shell" else Ds
    nu_l = nu_s if wine_side == "shell" else nu_f
    nu_sh = nu_f if wine_side == "shell" else nu_s
    Re_l = Ul * m["di"] / nu_l
    k_l = 1.62 * (m["di"] / m["L"] * Re_l * nu_l / D_l) ** (1 / 3) * D_l / m["di"]
    Re_sh = D13["Re_f_per_Lh"] * Q_sh * (1.8e-6 / nu_sh)
    k_sh = 0.56 * Re_sh ** 0.62 * (nu_sh / D_sh) ** 0.33 * D_sh / dh
    if wine_side == "shell":
        kf, Af, ks, As = k_sh, Aex, k_l, Ain
    else:
        kf, Af, ks, As = k_l, Ain, k_sh, Aex
    inv = Hf * Aex / (Af * kf) + Aex / (Alm * Km) + Hs * Aex / (As * ks)
    shares = (Hf * Aex / (Af * kf) / inv, Aex / (Alm * Km) / inv, Hs * Aex / (As * ks) / inv)
    return 1.0 / inv, Hf, Hs, shares


def counterflow(K, Hf, Hs, A, Qf, Qs):
    """Transfer matrix of a counter-current exchanger with J = K (Hf cf - Hs cs) [mol/m2/s], Q in m3/s."""
    M = np.array([[-K * Hf / Qf, K * Hs / Qf], [-K * Hf / Qs, K * Hs / Qs]])
    E = expm(M * A)
    def solve(cf, cs):
        s0 = (cs - E[1, 0] * cf) / E[1, 1]
        return E[0, 0] * cf + E[0, 1] * s0, s0
    a, c = solve(1.0, 0.0); b, d = solve(0.0, 1.0)
    return a, b, c, d


def diban_batch(comps, abv0, init, Qf_Lh, Qs_Lh, Vw_L, Vs_L, t_min, pH=3, dt=5.0, record=(), **kw):
    """Diban 2013 recirculation model (Eqs. 12-19): ideal tanks, counter-current module, constant H."""
    A = D13["module"]["area"]; Qf, Qs = Qf_Lh / 3.6e6, Qs_Lh / 3.6e6
    mats = {}
    for c in ["ethanol"] + comps:
        K, Hf, Hs, sh = diban_K(c, Qf_Lh, Qs_Lh, pH=pH, **kw)
        mats[c] = counterflow(K, Hf, Hs, A, Qf, Qs)
    Cw = {"ethanol": abv0, **{c: init[c] for c in comps}}; Cs = {c: 0.0 for c in Cw}
    t, hist = 0.0, {0.0: (dict(Cw), dict(Cs))}
    while t < t_min * 60 - 1e-9:
        for c, (a, b, cc, d) in mats.items():
            wo, so = a * Cw[c] + b * Cs[c], cc * Cw[c] + d * Cs[c]
            Cw[c] += dt * Qf / (Vw_L / 1e3) * (wo - Cw[c])
            Cs[c] += dt * Qs / (Vs_L / 1e3) * (so - Cs[c])
        t += dt
        if any(abs(t - 60 * r) < 1e-6 for r in record):
            hist[t / 60] = (dict(Cw), dict(Cs))
    return Cw, Cs, hist

"""
Reduced-order screening model for partial wine dealcoholization in a
hollow-fiber membrane contactor (osmotic distillation / evaporative
perstraction, with VMD and sweep-gas limits).

Purpose: rank hypotheses before committing CFD time. Every species is
treated as dilute and transported by resistances in series:

    wine film  ->  gas-filled pore (dusty-gas)  ->  strip film

    J_i = (Kaw_f,i C_f,i - Kaw_s,i C_s,i) / (Kaw_f,i/k_f,i + 1/k_m,i + Kaw_s,i/k_s,i)

with Kaw the dimensionless gas/liquid partition coefficient (Henry),
k_f, k_s liquid film coefficients from Leveque / Prasad-Sirkar, and k_m the
membrane gas-phase coefficient (Knudsen + molecular in series).

Module: counter-current, N axial cells, solved as a linear two-point BVP per
species each time step. Wine and strip tanks are well mixed and recirculated.

Property sources (Henry constants): R. Sander, henrys-law.org (v5.0.0, 2023).
Everything else is a stated assumption: see the comments on SPECIES, Module and Op.
"""
from __future__ import annotations

import dataclasses as dc
import math
import numpy as np

R = 8.314462618

# ---------------------------------------------------------------------------
# Species data
#   Hscp   : Henry solubility at 298.15 K in water [mol m^-3 Pa^-1] (Sander)
#   dlnH   : d ln Hscp / d(1/T) [K] (van't Hoff); 6000 assumed where missing
#   M      : molar mass [kg/mol]
#   Vb     : Le Bas molar volume at normal boiling point [cm3/mol]
#   Fv     : Fuller diffusion volume [-]
#   etoh_f : multiplier on Kaw in 12-14 % v/v hydro-alcoholic matrix
#            (ethanol lowers volatility of hydrophobic aromas); assumed,
#            swept in sensitivity runs
#   c0     : typical concentration in a dry table wine [mg/L] (illustrative;
#            results are reported as fractions retained, which are
#            independent of c0 for dilute species)
# ---------------------------------------------------------------------------
@dc.dataclass
class Sp:
    name: str
    Hscp: float
    dlnH: float
    M: float
    Vb: float
    Fv: float
    etoh_f: float
    c0: float
    group: str


def fuller_volume(C=0, H=0, O=0, S=0, ring=0):
    return 15.9 * C + 2.31 * H + 6.11 * O + 22.9 * S - 18.3 * ring


def lebas(C=0, H=0, O=0, S=0, ring=0):
    # Le Bas increments; O taken as 7.4 (generic), 9.1/11.0 for esters approximated by 10
    return 14.8 * C + 3.7 * H + 9.0 * O + 25.6 * S - 15.0 * ring


SPECIES = [
    # name, Hscp, dlnH, M, Vb, Fv, etoh_f, c0[mg/L], group
    Sp("ethanol",          1.9,     6400, 0.04607, lebas(2, 6, 1),  fuller_volume(2, 6, 1),  1.00, 105000.0, "target"),
    Sp("ethyl butanoate",  2.9e-2,  6300, 0.11616, lebas(6, 12, 2), fuller_volume(6, 12, 2), 0.60, 0.3,  "ester"),
    Sp("isoamyl acetate",  2.0e-2,  6500, 0.13018, lebas(7, 14, 2), fuller_volume(7, 14, 2), 0.60, 2.0,  "ester"),
    Sp("ethyl hexanoate",  1.9e-2,  7200, 0.14421, lebas(8, 16, 2), fuller_volume(8, 16, 2), 0.50, 0.5,  "ester"),
    Sp("ethyl octanoate",  1.7e-2,  7200, 0.17226, lebas(10, 20, 2), fuller_volume(10, 20, 2), 0.40, 0.5, "ester"),
    Sp("acetaldehyde",     1.3e-1,  5900, 0.04405, lebas(2, 4, 1),  fuller_volume(2, 4, 1),  1.00, 30.0, "carbonyl"),
    Sp("linalool",         2.0e-1,  4400, 0.15425, lebas(10, 18, 1), fuller_volume(10, 18, 1), 0.70, 0.03, "terpene"),
    Sp("isoamyl alcohol",  8.2e-1,  8000, 0.08815, lebas(5, 12, 1), fuller_volume(5, 12, 1), 0.85, 200.0, "higher alcohol"),
    Sp("2-phenylethanol",  1.7e1,   7200, 0.12216, lebas(8, 10, 1, ring=1), fuller_volume(8, 10, 1, ring=1), 0.90, 50.0, "higher alcohol"),
    # free SO2 pool (30 mg/L); only the molecular fraction (~2.5 % at pH 3.4) is volatile,
    # so the pool's effective Kaw is alpha * Kaw(SO2)
    Sp("free SO2",         1.3e-2 / 0.025, 2900, 0.06406, 44.8, fuller_volume(O=2, S=1), 1.00, 30.0, "preservative"),
    Sp("CO2",              3.4e-4,  2300, 0.04401, 34.0, 26.9, 1.00, 600.0, "gas"),
    Sp("O2",               1.3e-5,  1500, 0.03200, 25.6, 16.3, 1.00, 0.0, "gas"),
]
IDX = {s.name: i for i, s in enumerate(SPECIES)}

PORE_GAS = {  # Fuller volume, molar mass
    "air": (19.7, 0.02897),
    "N2": (18.5, 0.02801),
    "Ar": (16.2, 0.03995),
    "He": (2.67, 0.00400),
    "CO2": (26.9, 0.04401),
}


# ---------------------------------------------------------------------------
# Thermodynamics
# ---------------------------------------------------------------------------
def kaw_water(sp: Sp, T: float) -> float:
    """Dimensionless Kaw = C_gas/C_liq in pure water at T."""
    H = sp.Hscp * math.exp(sp.dlnH * (1.0 / T - 1.0 / 298.15))
    return 1.0 / (H * R * T)


def ethanol_gamma_ratio(x_e: float) -> float:
    """gamma(x)/gamma_inf for ethanol(1)-water(2), van Laar A12=1.6798, A21=0.9227."""
    A12, A21 = 1.6798, 0.9227
    x2 = 1.0 - x_e
    lng = A12 * (A21 * x2 / (A12 * x_e + A21 * x2)) ** 2
    return math.exp(lng - A12)


def x_ethanol_from_gL(c_gL: float) -> float:
    n_e = c_gL / 46.07
    rho_mix = 1000.0 - 0.18 * c_gL  # g/L, crude
    n_w = max(rho_mix - c_gL, 1.0) / 18.015
    return n_e / (n_e + n_w)


def abv_from_gL(c_gL: float) -> float:
    return c_gL / 7.89  # % v/v (ethanol density 789 g/L)


def gL_from_abv(abv: float) -> float:
    return abv * 7.89


def kaw_matrix(sp: Sp, T: float, etoh_gL: float, factor_scale: float = 1.0) -> float:
    k = kaw_water(sp, T)
    if sp.name == "ethanol":
        return k * ethanol_gamma_ratio(x_ethanol_from_gL(etoh_gL))
    # aroma volatility in hydroalcoholic matrix scales with ethanol content
    f = 1.0 - (1.0 - sp.etoh_f) * factor_scale * min(etoh_gL / 105.0, 1.5)
    return k * max(f, 0.05)


def water_activity(etoh_gL: float) -> float:
    A12, A21 = 1.6798, 0.9227
    x1 = x_ethanol_from_gL(etoh_gL)
    x2 = 1 - x1
    lng2 = A21 * (A12 * x1 / (A12 * x1 + A21 * x2)) ** 2
    return x2 * math.exp(lng2) - 0.012  # -0.012: sugars, glycerol, acids (assumed)


def psat_water(T):  # Pa, Antoine (Buck)
    Tc = T - 273.15
    return 611.21 * math.exp((18.678 - Tc / 234.5) * (Tc / (257.14 + Tc)))


# ---------------------------------------------------------------------------
# Transport properties
# ---------------------------------------------------------------------------
def mu_wine(T, etoh_gL):
    """Viscosity [Pa s]; water viscosity x ethanol enhancement (~+45 % at 12 %)."""
    mu_w = 2.414e-5 * 10 ** (247.8 / (T - 140.0))
    return mu_w * (1.0 + 0.0042 * etoh_gL)


def D_liquid(sp: Sp, T, mu):
    """Wilke-Chang in water (phi=2.6) [m2/s]."""
    return 7.4e-8 * T * math.sqrt(2.6 * 18.015) / (mu * 1e3 * sp.Vb ** 0.6) * 1e-4


def D_gas(sp: Sp, gas: str, T, P_atm):
    Fv_g, M_g = PORE_GAS[gas]
    MA, MB = sp.M * 1e3, M_g * 1e3
    d = 1e-3 * T ** 1.75 * math.sqrt(1 / MA + 1 / MB) / (P_atm * (sp.Fv ** (1 / 3) + Fv_g ** (1 / 3)) ** 2)
    return d * 1e-4


def D_gas_water(gas, T, P_atm):
    w = Sp("water", 0, 0, 0.018015, 18.9, 13.1, 1, 0, "")
    return D_gas(w, gas, T, P_atm)


# ---------------------------------------------------------------------------
# Module and operating conditions
# ---------------------------------------------------------------------------
@dc.dataclass
class Module:
    n_fib: int = 2000
    d_i: float = 200e-6
    d_o: float = 300e-6
    L: float = 0.143
    D_shell: float = 0.020
    eps: float = 0.40
    tau: float = 2.5
    d_pore: float = 0.04e-6

    @property
    def area_i(self):
        return self.n_fib * math.pi * self.d_i * self.L

    @property
    def wall(self):
        return 0.5 * (self.d_o - self.d_i)

    @property
    def d_lm(self):
        return (self.d_o - self.d_i) / math.log(self.d_o / self.d_i)

    @property
    def phi_pack(self):
        return self.n_fib * self.d_o ** 2 / self.D_shell ** 2

    @property
    def d_h_shell(self):
        return (self.D_shell ** 2 - self.n_fib * self.d_o ** 2) / (self.n_fib * self.d_o)

    @property
    def A_shell_flow(self):
        return math.pi / 4 * (self.D_shell ** 2 - self.n_fib * self.d_o ** 2)


@dc.dataclass
class Op:
    T: float = 294.15
    wine_side: str = "lumen"      # "lumen" or "shell"
    Q_w: float = 74e-6 / 60       # m3/s
    Q_s: float = 39e-6 / 60
    V_w: float = 0.375e-3         # m3
    V_s: float = 0.1875e-3
    pore_gas: str = "air"
    P_pore_atm: float = 1.0
    abv0: float = 14.5
    k_f_mult: float = 1.0          # multiplier on wine-side film coefficient (mixing)
    k_s_mult: float = 1.0
    strip: str = "liquid"          # "liquid" | "vacuum" (VMD / sweep-gas limit)
    strip_aroma_preload: float = 0.0   # fraction of wine-equilibrium aroma in initial strip
    strip_aw: float = 1.0          # water activity of strip (1 = pure water)
    strip_O2_mgL: float = 8.8      # air-saturated at ~21 C
    strip_CO2_mgL: float = 0.0
    # closed-loop strip regenerator (continuous, on the strip tank):
    #   removes ethanol at rate r_e * V_s * C_s, aroma at rate leak * r_e * V_s * C_s
    regen_rate: float = 0.0        # 1/s
    regen_aroma_leak: float = 1.0
    etoh_factor_scale: float = 1.0


def film_coeffs(sp: Sp, m: Module, op: Op, etoh_gL: float):
    mu_f = mu_wine(op.T, etoh_gL)
    mu_s = mu_wine(op.T, 0.0)
    rho = 990.0
    Df = D_liquid(sp, op.T, mu_f)
    Ds = D_liquid(sp, op.T, mu_s)

    def lumen_k(D, Q, mu):
        u = Q / (m.n_fib * math.pi / 4 * m.d_i ** 2)
        Re = rho * u * m.d_i / mu
        Sc = mu / (rho * D)
        Gz = Re * Sc * m.d_i / m.L
        Sh = (3.66 ** 3 + 1.62 ** 3 * Gz) ** (1 / 3)
        return Sh * D / m.d_i, Re

    def shell_k(D, Q, mu):
        u = Q / m.A_shell_flow
        dh = m.d_h_shell
        Re = rho * u * dh / mu
        Sc = mu / (rho * D)
        Sh = 5.85 * (1 - m.phi_pack) * (dh / m.L) * Re ** 0.6 * Sc ** 0.33  # Prasad & Sirkar
        return Sh * D / dh, Re

    if op.wine_side == "lumen":
        kf, Ref = lumen_k(Df, op.Q_w, mu_f)
        ks, Res = shell_k(Ds, op.Q_s, mu_s)
        # refer both to inner area
        ks *= m.d_o / m.d_i
    else:
        kf, Ref = shell_k(Df, op.Q_w, mu_f)
        ks, Res = lumen_k(Ds, op.Q_s, mu_s)
        kf *= m.d_o / m.d_i
    return kf * op.k_f_mult, ks * op.k_s_mult, Ref, Res


def membrane_k(sp_M: float, sp_Dgas: float, m: Module, op: Op):
    D_kn = (m.d_pore / 3.0) * math.sqrt(8 * R * op.T / (math.pi * sp_M))
    D_eff = (m.eps / m.tau) / (1.0 / D_kn + 1.0 / sp_Dgas)
    return D_eff / m.wall * (m.d_lm / m.d_i)  # referred to inner area


def overall_terms(m: Module, op: Op, etoh_gL_f: float, etoh_gL_s: float):
    """Return per-species (Kaw_f, Kaw_s, R_total) on inner-area basis."""
    out = []
    for sp in SPECIES:
        kf, ks, _, _ = film_coeffs(sp, m, op, etoh_gL_f)
        Dg = D_gas(sp, op.pore_gas, op.T, op.P_pore_atm)
        km = membrane_k(sp.M, Dg, m, op)
        Kf = kaw_matrix(sp, op.T, etoh_gL_f, op.etoh_factor_scale)
        Ks = kaw_matrix(sp, op.T, etoh_gL_s, op.etoh_factor_scale)
        if op.strip == "vacuum":
            Rt = Kf / kf + 1.0 / km
            Ks = 0.0
        else:
            Rt = Kf / kf + 1.0 / km + Ks / ks
        out.append((Kf, Ks, Rt, kf, km, ks))
    return out


def solve_module(Cf_in, Cs_in, terms, m: Module, op: Op, N=60):
    """Counter-current module, linear per species. Returns outlet concentrations
    and the module removal rates [mol/s]. Wine flows +z, strip flows -z."""
    A = m.area_i
    dA = A / N
    Cf_out = np.zeros_like(Cf_in)
    Cs_out = np.zeros_like(Cs_in)
    rate = np.zeros_like(Cf_in)
    for i, (Kf, Ks, Rt, *_rest) in enumerate(terms):
        a = Kf / Rt  # J = a*Cf - b*Cs
        b = Ks / Rt
        # unknowns: Cf[0..N], Cs[0..N] at nodes; Cf[0]=Cf_in, Cs[N]=Cs_in
        n = N + 1
        M_ = np.zeros((2 * n, 2 * n))
        rhs = np.zeros(2 * n)
        M_[0, 0] = 1.0
        rhs[0] = Cf_in[i]
        M_[1, 2 * n - 1] = 1.0
        rhs[1] = Cs_in[i] if op.strip == "liquid" else 0.0
        r = 2
        for k in range(N):
            # wine: Q_w (Cf[k+1]-Cf[k]) = -dA * J_mid
            # strip (flows -z): Q_s (Cs[k]-Cs[k+1]) = +dA * J_mid
            # J_mid = a*(Cf[k]+Cf[k+1])/2 - b*(Cs[k]+Cs[k+1])/2
            M_[r, k + 1] += op.Q_w + dA * a / 2
            M_[r, k] += -op.Q_w + dA * a / 2
            M_[r, n + k] += -dA * b / 2
            M_[r, n + k + 1] += -dA * b / 2
            r += 1
            if op.strip == "liquid":
                M_[r, n + k] = op.Q_s + dA * b / 2
                M_[r, n + k + 1] = -op.Q_s + dA * b / 2
                M_[r, k] = -dA * a / 2
                M_[r, k + 1] = -dA * a / 2
            else:
                M_[r, n + k] = 1.0
            r += 1
        sol = np.linalg.solve(M_, rhs)
        Cf_out[i] = sol[n - 1]
        Cs_out[i] = sol[n] if op.strip == "liquid" else 0.0
        rate[i] = op.Q_w * (Cf_in[i] - Cf_out[i])
    return Cf_out, Cs_out, rate


def mgL_to_molm3(sp, mgL):
    return mgL / 1e3 / sp.M * 1e-3 * 1e3  # mg/L = g/m3 ; /M[g/mol]


def run_batch(m: Module, op: Op, abv_target: float, dt: float = 20.0, t_max: float = 72 * 3600,
              record=False):
    """Recirculating batch until wine reaches abv_target.
    Tracks moles and wine volume (ethanol leaving, water entering or leaving)."""
    nS = len(SPECIES)
    ie = IDX["ethanol"]
    Vw = op.V_w
    Cw = np.array([sp.c0 / (sp.M * 1e3) for sp in SPECIES])  # mol/m3
    Cw[ie] = gL_from_abv(op.abv0) / 46.07 * 1e3
    n0 = Cw * Vw
    Cs = np.zeros(nS)
    Cs[IDX["O2"]] = op.strip_O2_mgL / 32.0
    Cs[IDX["CO2"]] = op.strip_CO2_mgL / 44.01
    if op.strip_aroma_preload > 0:
        for i, sp in enumerate(SPECIES):
            if sp.name in ("ethanol", "O2", "CO2"):
                continue
            Kf = kaw_matrix(sp, op.T, gL_from_abv(op.abv0), op.etoh_factor_scale)
            Ks = kaw_matrix(sp, op.T, 0.0, op.etoh_factor_scale)
            Cs[i] = op.strip_aroma_preload * Cw[i] * Kf / Ks
    Vs = op.V_s
    t = 0.0
    water_net_in = 0.0
    hist = []
    while t < t_max:
        etoh_gL_f = Cw[ie] * 46.07 / 1e3
        etoh_gL_s = Cs[ie] * 46.07 / 1e3
        if abv_from_gL(etoh_gL_f) <= abv_target:
            break
        terms = overall_terms(m, op, etoh_gL_f, etoh_gL_s)
        Cf_out, Cs_out, rate = solve_module(Cw, Cs, terms, m, op)
        n = Cw * Vw - dt * rate
        # water vapour: membrane-controlled (solvent, no liquid film)
        Dg = D_gas_water(op.pore_gas, op.T, op.P_pore_atm)
        km_w = membrane_k(0.018015, Dg, m, op)
        aw = water_activity(etoh_gL_f)
        if op.strip == "liquid":
            dp = psat_water(op.T) * (op.strip_aw - aw)          # >0: into wine
        else:
            dp = -psat_water(op.T) * aw                          # vacuum: out of wine
        Jw = km_w * dp / (R * op.T)                              # mol/m2/s
        dVw_water = Jw * m.area_i * dt * 18.015e-6
        dVw_etoh = -rate[ie] * dt * 58.4e-6
        water_net_in += dVw_water
        Vw = Vw + dVw_water + dVw_etoh
        Cw = n / Vw
        if op.strip == "liquid":
            Cs = Cs + dt * (op.Q_s * (Cs_out - Cs)) / Vs
            if op.regen_rate > 0:
                rm = op.regen_rate * dt
                Cs[ie] -= rm * Cs[ie]
                for i, sp in enumerate(SPECIES):
                    if sp.group in ("ester", "carbonyl", "terpene", "higher alcohol", "preservative"):
                        Cs[i] -= min(rm * op.regen_aroma_leak, 1.0) * Cs[i]
        if record and int(t / dt) % 15 == 0:
            hist.append((t, abv_from_gL(Cw[ie] * 46.07 / 1e3), *(n / np.where(n0 > 0, n0, 1))))
        t += dt
    Cw0 = n0 / op.V_w
    retained_mass = np.where(n0 > 0, Cw * Vw / np.where(n0 > 0, n0, 1), np.nan)
    retained_conc = np.where(Cw0 > 0, Cw / np.where(Cw0 > 0, Cw0, 1), np.nan)
    return {
        "time_h": t / 3600,
        "abv_final": abv_from_gL(Cw[ie] * 46.07 / 1e3),
        "retained": {sp.name: retained_mass[i] for i, sp in enumerate(SPECIES)},
        "conc_ratio": {sp.name: retained_conc[i] for i, sp in enumerate(SPECIES)},
        "O2_pickup_mgL": Cw[IDX["O2"]] * 32.0,
        "water_net_in_pct": water_net_in / op.V_w * 100,
        "volume_change_pct": (Vw - op.V_w) / op.V_w * 100,
        "hist": np.array(hist) if record else None,
        "terms0": overall_terms(m, op, gL_from_abv(op.abv0), 0.0),
    }


def selectivity_report(m: Module, op: Op):
    """Per-species resistance split and selectivity vs ethanol at t=0."""
    terms = overall_terms(m, op, gL_from_abv(op.abv0), 0.0)
    rows = []
    Ke = terms[IDX["ethanol"]][0] / terms[IDX["ethanol"]][2]
    for sp, (Kf, Ks, Rt, kf, km, ks) in zip(SPECIES, terms):
        K = Kf / Rt
        frac_film = (Kf / kf) / Rt
        frac_mem = (1 / km) / Rt
        rows.append((sp.name, Kf, K, frac_film, frac_mem, K / Ke))
    return rows

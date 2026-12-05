"""rom.py - reduced-order (resistance-in-series, counter-current, 1-D) model of one
hollow fibre + its shell cell, anchored to the CFD.

Per unit inner area, species i:  J = (K_w C_w - K_s C_s) / (K_w/k_w + 1/k_m + K_s/k_s)
  lumen film  : Graetz/Leveque mean  Sh = (3.657^3 + 1.615^3 Gz)^(1/3),  Gz = U d^2/(D L)
  membrane    : k_m = D_eff / (r_i ln(r_o/r_i))     (exact for radial diffusion)
  shell film  : Happel cell, Sh = (Sh_inf^3 + (1.615 Gz_h^(1/3))^3)^(1/3) on d_h, x eta_s
                (eta_s = 1 is the ideal uniform cell; Sh_inf from the eigen solution)
Shell coefficients are referred to the inner area (x r_o/r_i).
The counter-current exchanger is solved exactly for constant coefficients
(effectiveness of a balanced/unbalanced counter-flow exchanger)."""
import math
import numpy as np
import od_model as om
import odcfd
import sys
import os
for _p in (os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "case330-hollow-fibre-od-verification", "tools"),):
    sys.path.insert(0, _p)
from ref_graetz import happel_sh_inf

_SH = {}


def sh_inf(ro, rH):
    k = (round(ro * 1e9), round(rH * 1e9))
    if k not in _SH:
        _SH[k] = happel_sh_inf(ro, rH)
    return _SH[k]


def films(d, comp, abv_w, abv_s, eta_s=1.0, eta_l=1.0, mm=1.0):
    """Liquid-basis conductances of the three resistances for compound comp."""
    T = d["T"]
    sp = odcfd.sp_of(comp)
    gw, gs = om.gL_from_abv(abv_w), om.gL_from_abv(abv_s)
    Kw, Ks = om.kaw_matrix(sp, T, gw), om.kaw_matrix(sp, T, gs)
    Dw, Ds = om.D_liquid(sp, T, om.mu_wine(T, gw)), om.D_liquid(sp, T, om.mu_wine(T, gs))
    rH, Ul, Us = odcfd.geometry(d)
    ri, ro, L = d["r_i"], d["r_o"], d["L"]
    Dm = odcfd.membrane_Deff(sp, T, d["d_pore"], d["eps"], d["tau"], d["pore_gas"])
    km = Dm / (ri * math.log(ro / ri)) / mm
    dh = 2 * (rH ** 2 - ro ** 2) / ro
    if d["wine_side"] == "lumen":
        Dl, Dsh, Kl, Ksh = Dw, Ds, Kw, Ks
    else:
        Dl, Dsh, Kl, Ksh = Ds, Dw, Ks, Kw
    Gz_l = Ul * (2 * ri) ** 2 / (Dl * L)
    kl = eta_l * (3.657 ** 3 + 1.615 ** 3 * Gz_l) ** (1 / 3) * Dl / (2 * ri)
    Gz_s = Us * dh ** 2 / (Dsh * L)
    ksh = eta_s * (sh_inf(ro, rH) ** 3 + (1.615 * Gz_s ** (1 / 3)) ** 3) ** (1 / 3) * Dsh / dh * ro / ri
    if d["wine_side"] == "lumen":
        kw, ks = kl, ksh
    else:
        kw, ks = ksh, kl
    Rt = Kw / kw + 1.0 / km + Ks / ks
    return Kw, Ks, Rt, (Kw / kw / Rt, 1 / km / Rt, Ks / ks / Rt)


def per_pass(d, comp, abv_w, abv_s, **kw):
    """Per-fibre transfer matrix (a, b, c, d) for counter-current flow."""
    Kw, Ks, Rt, shares = films(d, comp, abv_w, abv_s, **kw)
    rH, Ul, Us = odcfd.geometry(d)
    ri = d["r_i"]
    a_l, a_s = math.pi * ri ** 2, math.pi * (rH ** 2 - d["r_o"] ** 2)
    qw, qs = (Ul * a_l, Us * a_s) if d["wine_side"] == "lumen" else (Us * a_s, Ul * a_l)
    A = 2 * math.pi * ri * d["L"]
    # J = alpha*Cw - beta*Cs ; dCw/dA = -J/qw ; strip flows opposite: dCs/dA = -J/qs (x measured along wine flow)
    al, be = Kw / Rt, Ks / Rt
    M = np.array([[-al / qw, be / qw], [-al / qs, be / qs]])
    # Solve linear ODE y' = M y on [0, A] with Cw(0)=cw_in, Cs(A)=cs_in  -> transfer matrix
    E = _expm(M * A)

    def solve(cw_in, cs_in):
        # y(A) = E y(0), unknown Cs(0)=s0: Cs(A) = E[1,0] cw_in + E[1,1] s0 = cs_in
        s0 = (cs_in - E[1, 0] * cw_in) / E[1, 1]
        cw_out = E[0, 0] * cw_in + E[0, 1] * s0
        return cw_out, s0
    a_, c_ = solve(1.0, 0.0)
    b_, d_ = solve(0.0, 1.0)
    return {"a": a_, "b": b_, "c": c_, "d": d_, "shares": shares}


def _expm(M):
    from scipy.linalg import expm
    return expm(M)


def anchor_factor(d, comp, abv_w, abv_s, target_w):
    """Film multiplier f (applied to both liquid films) that makes the ROM reproduce a
    CFD per-pass wine-side transfer target_w = 1 - a."""
    from scipy.optimize import brentq
    g = lambda f: (1 - per_pass(d, comp, abv_w, abv_s, eta_s=f, eta_l=f)["a"]) - target_w
    try:
        return brentq(g, 0.2, 5.0, xtol=1e-8)
    except ValueError:
        return 1.0


def anchor_sensitivity(d, comp, abv_w, abv_s, f):
    """Relative change of the per-pass transfer per e-fold change of the film multiplier."""
    lo = 1 - per_pass(d, comp, abv_w, abv_s, eta_s=f / 1.1, eta_l=f / 1.1)["a"]
    hi = 1 - per_pass(d, comp, abv_w, abv_s, eta_s=f * 1.1, eta_l=f * 1.1)["a"]
    return (hi - lo) / (2 * math.log(1.1)) / max(0.5 * (hi + lo), 1e-30)


def anchor_map(d, comp, levels, f_prior, sig_rel=1e-3, s_prior=math.log(1.5)):
    """Maximum-a-posteriori film multiplier from several CFD targets.
    levels: list of (abv_w, abv_s, target_w). The CFD target carries a relative
    uncertainty sig_rel (mesh check: <= 0.1 %); ln f has a Gaussian prior centred on
    ln f_prior with width s_prior. Where the per-pass transfer is saturated
    (equilibrium-limited) the data cannot identify f and the estimate falls back
    to the prior instead of drifting to the search bounds."""
    from scipy.optimize import minimize_scalar
    def J(lf):
        f = math.exp(lf)
        r = sum(((1 - per_pass(d, comp, aw, as_, eta_s=f, eta_l=f)["a"]) / tw - 1) ** 2 for aw, as_, tw in levels)
        return r / sig_rel ** 2 + (lf - math.log(f_prior)) ** 2 / s_prior ** 2
    res = minimize_scalar(J, bounds=(math.log(0.2), math.log(5.0)), method="bounded", options={"xatol": 1e-6})
    return math.exp(res.x)


def transfer_table(d, abv_levels, strip_levels, aroma_abv=None, anchor=None, eta_s=1.0, **kw):
    """Build a T dict in the same format as odcfd.transfer for odcfd.batch.
    anchor: {compound: f} CFD-anchoring film multipliers; eta_s: module shell efficiency."""
    T = {}
    anchor = anchor or {}

    def kwc(comp):
        f = anchor.get(comp, 1.0)
        return dict(kw, eta_l=f, eta_s=f * eta_s)
    for i, aw in enumerate(abv_levels):
        for j, as_ in enumerate(strip_levels):
            p = per_pass(d, "ethanol", aw, as_, **kwc("ethanol"))
            T["et_w%d_s%d" % (i, j)] = dict(p, compound="ethanol", abv_w=aw, abv_s=as_)
    for comp in odcfd.AROMA:
        for i, aw in enumerate([abv_levels[0], abv_levels[-1]]):
            p = per_pass(d, comp, aw, d.get("aroma_strip_abv", 0.0), **kwc(comp))
            T["%s_w%d" % (odcfd.COMPOUNDS[comp], i)] = dict(p, compound=comp, abv_w=aw, abv_s=d.get("aroma_strip_abv", 0.0))
    return T

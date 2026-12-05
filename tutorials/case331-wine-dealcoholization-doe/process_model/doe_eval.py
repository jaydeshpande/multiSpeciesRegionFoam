"""doe_eval.py <doe_extract.json> <doe_table.json> <out.json>

1. CFD vs reduced-order model (ROM) per-pass transfer, every species and design point.
2. Batch responses (13.5 -> 8.5 % v/v) for two contact scenarios x two strip strategies
     contact  ideal      : CFD per-pass transfer (uniform Happel shell cells)
              module     : ROM with the shell-side efficiency calibrated on the Unizar
                           module, eta_s = 0.0073 Re_s^0.80 (capped at 1)
     strategy A          : water strip, recirculated tank V_s = V_w
              B          : aroma-locked loop V_s = 0.2 V_w, strip pre-loaded with the
                           wine's aroma at equilibrium, water activity matched,
                           set-point regenerator holds the loop at 0.5 % v/v ethanol and
                           loses 5 % of the aroma per unit fraction of loop ethanol removed
3. Quadratic response surfaces in the coded factors (tau, R, T, phi) per side.
"""
import json, math, sys
import numpy as np
import odcfd, rom
import od_model as om

ETA_C, ETA_N = 0.0073, 0.80
COST = dict(membrane_usd_m2=300.0, life_h=3 * 6000.0, kwh_usd=0.15, pump_eff=0.6, L_ref=0.25)
ESTERS = ["ethyl butanoate", "isoamyl acetate", "ethyl octanoate"]
FACT = ["tau", "R", "T", "phi"]


def shell_Re(d):
    rH, Ul, Us = odcfd.geometry(d)
    dh = 2 * (rH ** 2 - d["r_o"] ** 2) / d["r_o"]
    g = om.gL_from_abv(d["abv0"]) if d["wine_side"] == "shell" else 0.0
    return 990 * Us * dh / om.mu_wine(d["T"], g)


def eta_module(d):
    return min(1.0, ETA_C * shell_Re(d) ** ETA_N)


def responses(d0, T, strategy):
    d = dict(odcfd.DEFAULT); d.update(d0)
    Vw = 1.0e-3 * d["n_fib"] / 1000.0
    d["V_w"] = Vw
    if strategy == "A":
        d["V_s"] = Vw
        r = odcfd.batch(d, T, dt=20.0, t_max=200 * 3600)
    else:
        d["V_s"] = 0.2 * Vw
        aw_w = om.water_activity(om.gL_from_abv(d["abv0"]))
        r = odcfd.batch(d, T, dt=20.0, t_max=200 * 3600, aroma_preload=1.0, strip_aw=aw_w,
                        regen_abv=0.5, regen_leak=0.05)
    A = r["area_i"]; t_h = r["time_min"] / 60; hL = Vw * 10.0
    dpl, dps = odcfd.pressure_drop(d)
    P = (dpl * d["Q_w"] + dps * d["Q_s"]) if d["wine_side"] == "lumen" else (dps * d["Q_w"] + dpl * d["Q_s"])
    E = P / COST["pump_eff"] * t_h * 3600 / 3.6e6 / hL
    m2h = A * t_h / hL
    ret = r["retained"]
    return {"reached": r["abv_final"] <= d["abv_target"] + 1e-6, "time_h": t_h,
            "m2h_per_hL": m2h, "esters": float(np.mean([ret[e] for e in ESTERS])),
            "ethyl_butanoate": ret["ethyl butanoate"], "isoamyl_acetate": ret["isoamyl acetate"],
            "ethyl_octanoate": ret["ethyl octanoate"], "linalool": ret["linalool"],
            "isoamyl_alcohol": ret["isoamyl alcohol"], "phenylethanol": ret["2-phenylethanol"],
            "acetaldehyde": ret["acetaldehyde"], "water_in_pct": r["water_in_pct"],
            "dP_wine_kPa": (dpl if d["wine_side"] == "lumen" else dps) / 1e3,
            "dP_strip_kPa": (dps if d["wine_side"] == "lumen" else dpl) / 1e3,
            "kWh_per_hL": E, "usd_per_hL": m2h * COST["membrane_usd_m2"] / COST["life_h"] + E * COST["kwh_usd"],
            "etoh_flux_g_m2_h": r["mean_etoh_flux_g_m2_s"] * 3600}


PRIOR_PATH = __import__("os").path.join(__import__("os").path.dirname(__file__), "anchor_prior.json")


def anchor_prior(ex, rel_sens=0.5):
    """Pooled per-compound film multiplier: median of the exact per-level anchors over the
    DoE cases and levels where the CFD can identify it, i.e. where the relative sensitivity
    of the per-pass transfer to an e-fold film change is at least rel_sens x the median
    sensitivity for that compound (saturated, equilibrium-limited points are excluded)."""
    pool = {c: [] for c in odcfd.COMPOUNDS}
    for v in ex.values():
        d = dict(odcfd.DEFAULT); d.update(v["design"])
        for t in odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]}).values():
            f = rom.anchor_factor(d, t["compound"], t["abv_w"], t["abv_s"], 1 - t["a"])
            pool[t["compound"]].append((rom.anchor_sensitivity(d, t["compound"], t["abv_w"], t["abv_s"], f), f))
    out = {}
    for c, v in pool.items():
        s = np.array([x[0] for x in v]); fs = np.array([x[1] for x in v])
        keep = s >= rel_sens * np.median(s[s > 0])
        out[c] = {"f": float(np.median(fs[keep])), "n": int(keep.sum()), "n_all": len(v),
                  "p10": float(np.percentile(fs[keep], 10)), "p90": float(np.percentile(fs[keep], 90))}
    return out


def load_prior():
    return json.load(open(PRIOR_PATH))


def anchors(d, Tc, prior=None):
    prior = prior or load_prior()
    out = {}
    for comp in odcfd.COMPOUNDS:
        lv = [(t["abv_w"], t["abv_s"], 1 - t["a"]) for t in Tc.values() if t["compound"] == comp]
        out[comp] = rom.anchor_map(d, comp, lv, prior[comp]["f"]) if lv else prior[comp]["f"]
    return out


def quad_fit(X, y):
    names = ["1"] + FACT + [f + "^2" for f in FACT] + \
            ["%s*%s" % (FACT[i], FACT[j]) for i in range(4) for j in range(i + 1, 4)]
    cols = [np.ones(len(X))] + [X[:, i] for i in range(4)] + [X[:, i] ** 2 for i in range(4)] + \
           [X[:, i] * X[:, j] for i in range(4) for j in range(i + 1, 4)]
    M = np.array(cols).T
    b, *_ = np.linalg.lstsq(M, y, rcond=None)
    yh = M @ b
    ss = np.sum((y - y.mean()) ** 2)
    return dict(zip(names, b.tolist())), (1 - np.sum((y - yh) ** 2) / ss) if ss > 0 else 1.0


def main(ex_path, table_path, out_path):
    ex = json.load(open(ex_path))
    table = {row[0]: row for row in json.load(open(table_path))}
    prior = anchor_prior(ex)
    json.dump(prior, open(PRIOR_PATH, "w"), indent=1)
    out = {"cases": {}, "rom_vs_cfd": [], "fits": {}, "eta": {"c": ETA_C, "n": ETA_N}, "anchor_prior": prior}
    for k, v in sorted(ex.items()):
        d = dict(odcfd.DEFAULT); d.update(v["design"])
        Tc = odcfd.transfer({"fo": v["fo"]}, {"design": v["design"]})
        # ROM vs CFD, same species / levels
        for key, t in Tc.items():
            p = rom.per_pass(d, t["compound"], t["abv_w"], t["abv_s"])
            out["rom_vs_cfd"].append({"case": k, "side": d["wine_side"], "species": key, "compound": t["compound"],
                                      "cfd_w": 1 - t["a"], "rom_w": 1 - p["a"], "cfd_s": 1 - t["d"], "rom_s": 1 - p["d"],
                                      "mb": max(abs(t["mb_f"]), abs(t["mb_r"]))})
        eta = eta_module(d)
        lev = [d["abv0"], 0.5 * (d["abv0"] + d["abv_target"]), d["abv_target"]]
        # CFD anchoring: one film multiplier per compound (MAP estimate, see rom.anchor_map)
        anchor = anchors(d, Tc, prior)
        Tm = rom.transfer_table(d, lev, [0.0, 5.0], eta_s=eta, anchor=anchor)
        Ta = rom.transfer_table(d, lev, [0.0, 5.0], eta_s=1.0, anchor=anchor)
        row = table.get(k)
        res = {"side": d["wine_side"], "code": row[2] if row else None, "values": row[3] if row else None,
               "Re_shell": shell_Re(d), "eta_module": eta, "conv": v["conv"], "cpu": v["cpu"]}
        res["anchor"] = anchor
        # anchored ROM vs CFD at the CFD's own species / levels (ideal contact)
        res["anchored_rom_check"] = {
            k: (1 - rom.per_pass(d, t["compound"], t["abv_w"], t["abv_s"], eta_l=anchor[t["compound"]],
                                 eta_s=anchor[t["compound"]])["a"]) / (1 - t["a"]) - 1 for k, t in Tc.items()}
        for scen, T in (("ideal", Tc), ("module", Tm)):
            for strat in ("A", "B"):
                res["%s_%s" % (scen, strat)] = responses(v["design"], T, strat)
        et = rom.per_pass(d, "ethanol", d["abv0"], 0.0)
        res["shares_ethanol_ideal"] = et["shares"]
        res["shares_ethanol_module"] = rom.per_pass(d, "ethanol", d["abv0"], 0.0, eta_s=eta)["shares"]
        res["shares_iaa_ideal"] = rom.per_pass(d, "isoamyl acetate", 11.0, 0.0)["shares"]
        res["shares_iaa_module"] = rom.per_pass(d, "isoamyl acetate", 11.0, 0.0, eta_s=eta)["shares"]
        out["cases"][k] = res
    for side in ("lumen", "shell"):
        ks = [k for k, c in out["cases"].items() if c["side"] == side and k.startswith("D")]
        X = np.array([[out["cases"][k]["code"][f] for f in FACT] for k in ks], dtype=float)
        for scen in ("ideal_A", "ideal_B", "module_A", "module_B"):
            for resp in ("m2h_per_hL", "esters", "linalool", "isoamyl_alcohol", "acetaldehyde", "water_in_pct", "kWh_per_hL", "usd_per_hL"):
                y = np.array([out["cases"][k][scen][resp] for k in ks])
                lg = resp in ("m2h_per_hL", "usd_per_hL", "kWh_per_hL")
                b, r2 = quad_fit(X, np.log(y) if lg else y)
                out["fits"]["%s/%s/%s" % (side, scen, resp)] = {"coef": b, "R2": r2, "log": lg}
    json.dump(out, open(out_path, "w"), indent=1, default=float)
    e = np.array([[r["cfd_w"], r["rom_w"], r["cfd_s"], r["rom_s"]] for r in out["rom_vs_cfd"]])
    ew = e[:, 1] / e[:, 0] - 1; es = e[:, 3] / e[:, 2] - 1
    print("ROM vs CFD per-pass (wine side)  mean %+.2f%%  max|.| %.2f%%" % (100 * ew.mean(), 100 * abs(ew).max()))
    print("ROM vs CFD per-pass (strip side) mean %+.2f%%  max|.| %.2f%%" % (100 * es.mean(), 100 * abs(es).max()))
    print("max CFD mass-balance error %.1e" % max(r["mb"] for r in out["rom_vs_cfd"]))


if __name__ == "__main__":
    main(*sys.argv[1:4])

"""val_unizar.py <extract.json> : CFD-coupled prediction of the Unizar osmotic-distillation
experiments (Tempranillo, 14.5 % v/v, wine shell side, water lumen side, Qs = 39 mL/min,
21 C, 3M Liqui-Cel MM-1x5.5, 2300 X50 fibres) without any fitted parameter."""
import json, sys
import odcfd

MEAS = {  # run: (Qf mL/min, Vs mL, time to -3 % v/v min)
    3: (65, 187.5, 45), 4: (21, 187.5, 96), 5: (40, 187.5, 66), 6: (74, 187.5, 50),
    1: (65, 75.0, 45), 2: (65, 375.0, 45)}


def transfers(ex):
    T = {}
    for k, v in ex.items():
        spec = {"design": v["design"]}
        T[k] = odcfd.transfer({"fo": v["fo"]}, spec)
    return T


def run(ex):
    T = transfers(ex)
    out = {"checks": {}, "runs": [], "sens": [], "flux": None}
    for k, t in T.items():
        out["checks"][k] = {"max_mass_balance": max(max(abs(x["mb_f"]), abs(x["mb_r"])) for x in t.values()),
                            "conv": ex[k]["conv"], "cpu": ex[k]["cpu"]}
    key = {65: "U65", 21: "U21", 40: "U40", 74: "U74"}
    for run_, (qf, vs, tmeas) in sorted(MEAS.items()):
        d = dict(ex[key[qf]]["design"]); d["V_s"] = vs * 1e-6
        r = odcfd.batch(d, T[key[qf]], dt=5.0)
        out["runs"].append({"run": run_, "Qf": qf, "Vs": vs, "t_meas": tmeas, "t_cfd": r["time_min"],
                            "water_in_pct": r["water_in_pct"], "flux": r["mean_etoh_flux_g_m2_s"]})
    for k in ("U74_L140", "U21_L140", "U74_phi35", "U74_phi55", "U21_phi35", "U21_phi55"):
        if k in T:
            d = dict(ex[k]["design"]); d["V_s"] = 187.5e-6
            r = odcfd.batch(d, T[k], dt=5.0)
            out["sens"].append({"case": k, "t_cfd": r["time_min"]})
    # Fig. 9 of the paper: Vf = 250 mL, Vs = 125 mL, Qf 74, Qs 39, average flux over the first 25 min
    d = dict(ex["U74"]["design"]); d.update(V_w=250e-6, V_s=125e-6, abv_target=0.0)
    r = odcfd.batch(d, T["U74"], dt=5.0, t_max=25 * 60)
    out["flux"] = {"cfd_g_m2_s": r["mean_etoh_flux_g_m2_s"], "meas": "0.025 +/- 0.005", "area_i": r["area_i"],
                   "flux_on_0p18m2": r["etoh_removed_g"] / 0.18 / (25 * 60)}
    return out


if __name__ == "__main__":
    ex = json.load(open(sys.argv[1]))
    o = run(ex)
    json.dump(o, open(sys.argv[2] if len(sys.argv) > 2 else "val_out.json", "w"), indent=1)
    for r in o["runs"]:
        print("run %d Qf=%3d Vs=%6.1f  t_meas=%3d  t_cfd=%6.1f  (%+.0f %%) water_in %.2f %%" % (
            r["run"], r["Qf"], r["Vs"], r["t_meas"], r["t_cfd"], 100 * (r["t_cfd"] / r["t_meas"] - 1), r["water_in_pct"]))
    for s in o["sens"]:
        print("sens", s)
    print("flux", o["flux"])
    for k, c in o["checks"].items():
        print("check", k, c)

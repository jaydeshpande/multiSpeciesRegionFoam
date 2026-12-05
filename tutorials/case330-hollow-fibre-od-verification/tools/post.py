#!/usr/bin/env python3
"""
post.py - extract results from a finished unit-cell case into result.json

Per region with flow: cup-mixing (flow-weighted) concentration of every
species versus x, built from the cell fields; inlet/outlet molar flows from
the surfaceFieldValue function objects; interface area averages.
Usage: python3 post.py <case> [<case> ...]
"""
import json, os, re, sys
import numpy as np


def latest_time(case, region):
    ts = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if os.path.isdir(os.path.join(case, d, region)) and t > 0:
            ts.append((t, d))
    return max(ts)[1] if ts else None


def read_internal(path, vector=False):
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        return m.group(1).strip()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n = int(m.group(2))
    body = txt[m.end():]
    if vector:
        vals = re.findall(r"\(([^()]+)\)", body[: body.index("\n)")])
        a = np.array([[float(v) for v in s.split()] for s in vals[:n]])
    else:
        a = np.array(body[: body.index("\n)")].split(), dtype=float)[:n]
    return a


def last_line(path):
    with open(path) as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    return [float(v) for v in lines[-1].split()]


def fo_dir(case, name):
    reg = name.split("_")[1]
    for b in (os.path.join(case, "postProcessing", reg, name), os.path.join(case, "postProcessing", name)):
        if os.path.isdir(b):
            return b
    return None


def fo_value(case, name):
    base = fo_dir(case, name)
    if base is None:
        return None
    t = sorted(os.listdir(base), key=float)[-1]
    f = os.path.join(base, t, "surfaceFieldValue.dat")
    with open(f) as fh:
        hdr = [l for l in fh if l.startswith("#")][-1]
    cols = hdr[1:].split()
    vals = last_line(f)
    return dict(zip(cols, vals))


def fo_history(case, name, col):
    base = fo_dir(case, name)
    t = sorted(os.listdir(base), key=float)[-1]
    f = os.path.join(base, t, "surfaceFieldValue.dat")
    with open(f) as fh:
        lines = fh.readlines()
    hdr = [l for l in lines if l.startswith("#")][-1][1:].split()
    k = hdr.index(col)
    rows = [l.split() for l in lines if l.strip() and not l.startswith("#")]
    return [(float(r[0]), float(r[k])) for r in rows]


def latest_time_single(case):
    ts = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and os.path.isdir(os.path.join(case, d)):
            ts.append((t, d))
    return max(ts)[1]


def process_partition(case, spec):
    names = [s["name"] for s in spec["species"]]
    K = {s["name"]: (s["K_lumen"], s["K_shell"]) for s in spec["species"]}
    ri, ro = spec["geom"]["r_i"], spec["geom"]["r_o"]
    t = latest_time_single(case)
    d = os.path.join(case, t)
    cc = read_internal(os.path.join(d, "C"), vector=True)
    V = read_internal(os.path.join(d, "Vc"))
    U = read_internal(os.path.join(d, "U"), vector=True)[:, 0]
    y = cc[:, 1]
    out = {"case": os.path.basename(case.rstrip("/")), "mode": spec["mode"], "solver": "partition", "regions": {}}
    masks = {"lumen": y < ri}
    if spec["mode"] == "full":
        masks["shell"] = y > ro
    fields = {n: read_internal(os.path.join(d, "C_" + n)) for n in names}
    for r, m in masks.items():
        x = np.round(cc[m, 0], 12)
        xs = np.unique(x)
        idx = np.searchsorted(xs, x)
        w = U[m] * V[m]
        wsum = np.bincount(idx, weights=w)
        res = {"time": float(t), "x": xs.tolist()}
        for n in names:
            res[n] = (np.bincount(idx, weights=w * fields[n][m]) / wsum).tolist()
        out["regions"][r] = res
    fos = {}
    for p in ["lumen_x0", "lumen_x1", "shell_x0", "shell_x1"]:
        v = fo_value(case, "flux_" + p)
        q = fo_value(case, "q_" + p)
        if v is not None:
            kk = 0 if p.startswith("lumen") else 1
            vv = {}
            for col, val in v.items():
                n = [m for m in names if "(" + m + ")" in col]
                vv[col] = val / K[n[0]][kk] if n else val
            fos[p] = {"flux": vv, "Q": q}
    out["fo"] = fos
    conv = {}
    for p in ["lumen_x1", "shell_x0"]:
        if p in fos:
            for n in names:
                col = [k for k in fos[p]["flux"] if "(" + n + ")" in k][0]
                h = fo_history(case, "flux_" + p, col)
                tend = h[-1][0]
                ref = [v for (tt, v) in h if tt <= 0.75 * tend][-1]
                conv[p + ":" + n] = abs(h[-1][1] - ref) / max(abs(h[-1][1]), 1e-300)
    out["conv"] = conv
    json.dump(out, open(os.path.join(case, "result.json"), "w"))
    return out


def process(case):
    spec = json.load(open(os.path.join(case, "spec.json")))
    if spec.get("solver") == "partition":
        return process_partition(case, spec)
    names = [s["name"] for s in spec["species"]]
    regions = ["lumen"] + (["membrane"] if spec["mode"] != "graetz" else []) + (["shell"] if spec["mode"] == "full" else [])
    out = {"case": os.path.basename(case.rstrip("/")), "mode": spec["mode"], "regions": {}}
    for r in regions:
        t = latest_time(case, r)
        d = os.path.join(case, t, r)
        res = {"time": float(t)}
        if r != "membrane":
            cc = read_internal(os.path.join(d, "C"), vector=True)
            V = read_internal(os.path.join(d, "Vc"))
            U = read_internal(os.path.join(d, "U"), vector=True)[:, 0]
            x = np.round(cc[:, 0], 12)
            xs = np.unique(x)
            idx = np.searchsorted(xs, x)
            w = U * V
            wsum = np.bincount(idx, weights=w)
            res["x"] = xs.tolist()
            res["Q_slices"] = None
            for n in names:
                c = read_internal(os.path.join(d, n))
                if isinstance(c, str):
                    c = np.full(len(x), float(c))
                res[n] = (np.bincount(idx, weights=w * c) / wsum).tolist()
        out["regions"][r] = res
    fos = {}
    for p in ["lumen_x0", "lumen_x1", "shell_x0", "shell_x1"]:
        v = fo_value(case, "flux_" + p)
        q = fo_value(case, "q_" + p)
        if v is not None:
            fos[p] = {"flux": v, "Q": q}
    for p in ["lumen_to_membrane", "membrane_to_lumen", "membrane_to_shell", "shell_to_membrane"]:
        v = fo_value(case, "avg_" + p)
        if v is not None:
            fos[p] = v
    out["fo"] = fos
    # convergence: relative change of outlet flux of every species over the last 25% of the run
    conv = {}
    for p in ["lumen_x1", "shell_x0"]:
        if p in fos:
            for n in names:
                col = [k for k in fos[p]["flux"] if n in k][0]
                h = fo_history(case, "flux_" + p, col)
                tend = h[-1][0]
                ref = [v for (t, v) in h if t <= 0.75 * tend][-1]
                conv[p + ":" + n] = abs(h[-1][1] - ref) / max(abs(h[-1][1]), 1e-300)
    out["conv"] = conv
    json.dump(out, open(os.path.join(case, "result.json"), "w"))
    return out


if __name__ == "__main__":
    for c in sys.argv[1:]:
        try:
            o = process(c)
            print(c, "ok", "max conv change", max(o["conv"].values()) if o["conv"] else None)
        except Exception as e:
            print(c, "FAILED", repr(e))

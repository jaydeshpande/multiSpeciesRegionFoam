#!/usr/bin/env python3
"""extract.py <runs dir> [glob] : compact JSON (fo, conv, design, timing) of finished cases."""
import glob, json, os, re, sys
out = {}
for d in sorted(glob.glob(os.path.join(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "*"))):
    p = os.path.join(d, "result.json")
    if not os.path.exists(p):
        continue
    r = json.load(open(p))
    s = json.load(open(os.path.join(d, "spec.json")))
    cpu = None
    lg = os.path.join(d, "log.foamRun")
    if os.path.exists(lg):
        m = re.findall(r"ExecutionTime = ([0-9.]+)", open(lg).read())
        cpu = float(m[-1]) if m else None
    out[os.path.basename(d)] = {"fo": r["fo"], "conv": max(r["conv"].values()) if r["conv"] else None,
                                "design": s.get("design"), "geom": s["geom"], "flow": s["flow"],
                                "mesh": s["mesh"], "cpu": cpu}
print(json.dumps(out, separators=(",", ":")))

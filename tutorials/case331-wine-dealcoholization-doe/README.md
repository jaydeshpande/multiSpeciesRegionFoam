# case331 – Wine dealcoholization by hollow-fibre osmotic distillation: DoE

This case is a design-of-experiments study of partial wine dealcoholization (13.5 → 8.5 % v/v) in a
polypropylene hollow-fibre contactor. It uses the `speciesPartitionFluid` unit cell from
`case330-hollow-fibre-od-verification` and a batch process model calibrated on a published module.

## Contents

| Path | What it is |
|---|---|
| `process_model/od_model.py` | Wine properties: partition coefficients that depend on ethanol content, diffusivities, viscosity, water activity |
| `process_model/odcfd.py` | Builds unit-cell specs, computes transfer matrices from CFD output, and runs the batch model (strip tank or aroma-locked loop) |
| `process_model/rom.py` | Reduced model (series resistances, counter-current) and the anchoring that ties it to the CFD |
| `process_model/doe.py` | Face-centred CCD: 4 factors × 3 levels × 2 wine sides, plus length-scaling checks |
| `process_model/doe_eval.py` | Two contact scenarios × two strip strategies, quadratic response surfaces |
| `process_model/analysis*.py`, `argon.py`, `mesh_conf.py` | Main effects, Pareto front, loop set-point/selectivity map, argon check, mesh and confirmation checks |
| `process_model/calib_rom.py`, `calib_loo.py`, `val_unizar.py` | Calibration of shell maldistribution against the Unizar OD module, with leave-one-out validation |
| `data/` | CFD extracts: 52 DoE cases, 8 medium-mesh repeats, 4 off-grid confirmation runs, validation cases |
| `results/` | Every post-processed result quoted below |

## How to run

- `./Allpost` rebuilds every result from `data/` in a few minutes, with no OpenFOAM needed.
- `./Allrun [nproc]` reruns the whole CFD campaign. It needs OpenFOAM-13 and `speciesPartitionFluid`, and takes about 25 min on 4 cores.

## Validation and numerical quality

| Check | Result |
|---|---|
| Unizar module, 4 runs at different flow rates, each predicted with that run left out of the fit | +17, −4, −1, −15 % on time to target |
| Unizar run never used in the fit (375 mL strip) | −12 % |
| Ethanol flux at the published Fig. 9 condition | 0.020 vs 0.025 ± 0.005 g m⁻² s⁻¹ |
| Shell maldistribution efficiency | η = 0.0073 Re_s^0.80, calibrated for Re_s 0.44–1.6 |
| Coarse vs 2× refined mesh, 8 DoE points | per-pass transfer ≤ 0.10 %; module-scale retention ≤ 0.3 points; cost ≤ 1.3 % |
| 4 off-grid CFD confirmation runs vs response surfaces | retention ≤ 0.3 points; cost ≤ 3.5 % |
| Reduced model anchored to the CFD (MAP estimate, pooled prior) | ≤ 0.05 % on every species, case and level |
| CFD species mass balance | ≤ 1.5 × 10⁻⁴ |
| Length scaling at constant residence time (S1, S2) | ≤ 0.5 % |

## Headline results (module contact)

- **Wine in the lumen** dominates the cost–retention Pareto front: 6 of its 7 points are lumen-side.
- **Strip strategy matters most.** An aroma-locked loop (pre-loaded with the wine's aroma, water activity matched, ethanol held at a set-point) keeps 14–17 points more esters than a water-strip tank.
- **Aroma is lost in the regenerator, not the membrane.** Running the loop at 2–5 % v/v ethanol, with a regenerator whose aroma/ethanol leak is ≤ 0.05–0.1, keeps 90–92 % of esters.
- **Best point (DL07:** lumen, τ 5 s, R 2, 30 °C, φ 0.55, loop at 2 %**):** 90 % esters and 10.5 m²·h/hL. Membrane and pumping cost $0.18/hL; the estimated regeneration heat is about $1.1/hL.
- **Argon in place of air** in the pores changes the membrane D_eff by 0.9 %, which has no effect on transfer.

## Cross-check against published experiments (`./Alllit`)

`process_model/lit_val.py` simulates the published modules with their own geometry, flows and temperatures.

| Dataset | Check | Result |
|---|---|---|
| Diban 2008 (Liqui-Cel 2.5×8) | partition coefficients (PRV, 25 °C) | esters ×0.9–1.7 of measured; ethanol exact; linalool ×3–10 too volatile; 2-phenylethanol ×0.1–0.2 |
| Diban 2008 | shortfall vs. ideal contact, fitted to ethanol alone (shell film ×0.054) | aroma loss under-predicted 2–3× (10–16 % vs. 24–58 %) |
| Diban 2008 | two factors (membrane ×2.6, shell film ×0.69) fitted to Exp. 3–4 | aroma losses MAE 7–9 points; Exp. 5 ethanol 5.4 vs. 5.0 % v/v |
| Diban 2013 (4×28, 19.3 m², real wine) | prediction with the Diban 2008 factors | aroma losses within 0–13 points; ethanol under-predicted at 15 °C |
| Liguori 2013 (0.5×1) | ethanol flux at 20 °C | 0.93–1.13× measured (laminar strip) |
| Liguori 2013, Varavuth 2009 | temperature effect | model over-predicts (×2.1 vs. ×1.1–1.3 for 20→35 °C) |
| Corona 2019 (1.7×5.5) | aroma losses vs. closed-strip equilibrium bound | measured 58–94 % exceed the 19–27 % bound: sorption or tank losses |

With the literature-validated module factors (`lit_run10.py`), the aroma-locked loop at a 3 % set-point with leak 0.05 keeps 89 % of esters (92 % pre-loaded), against 58 % for a water tank. Wine side matters ≤ 1 point.

## Limitations

- η is extrapolated above Re_s 1.6. Halving it raises the cost at DL07 by 29 % but does not change the design ranking.
- The regenerator is modelled as an ideal set-point controller with a single aroma leak number.
- Not modelled: thermal effects, pore wetting, fouling, and wine chemistry at 30 °C.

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

## Headline results

The DoE was evaluated first with a module scenario calibrated on ethanol alone (Unizar). The cross-check below replaces that calibration with membrane ×2.2 and shell film ×0.62, fitted to aroma data. The numbers below use the corrected model.

- **Strip strategy matters most.** A water tank keeps 58 % of esters at 13.5 → 8.5 % v/v. An aroma-locked loop keeps 78 % at a 0.5 % set-point and 90–91 % at 3–5 % (leak 0.05). Pre-loading the loop at end-of-batch equilibrium gives 92 %.
- **Aroma is lost in the regenerator, not the membrane.** Keeping ≥ 90 % of esters needs leak ≤ 0.02 at a 2–3 % set-point, or ≤ 0.1 at 5 %.
- **Cost at DL07 with a 3 % loop:** $0.27/hL for membrane and pumping plus about $0.72/hL estimated regeneration heat. The membrane needs 16–32 m²·h per hL, depending on temperature.
- **Wine side:** ≤ 1 point difference in a well-distributed cross-flow module. Wine in the lumen wins only with a parallel-flow shell like the one used for the Unizar calibration.
- **Temperature:** the model overstates its effect (see the cross-check), so plan on 20–25 °C.
- **Argon in place of air** in the pores changes the membrane D_eff by 0.9 %, which has no effect on transfer.

## Cross-check against published experiments (`./Alllit`)

`process_model/lit_val.py` simulates the published modules with their own geometry, flows and temperatures.

| Dataset | Check | Result |
|---|---|---|
| Diban 2008 (Liqui-Cel 2.5×8) | partition coefficients (PRV, 25 °C) | esters ×0.9–1.7 of measured; ethanol exact; linalool ×3–10 too volatile; 2-phenylethanol ×0.1–0.2 |
| Diban 2008 | shortfall vs. ideal contact, fitted to ethanol alone (shell film ×0.054) | aroma loss under-predicted 2–3× (10–16 % vs. 24–58 %) |
| Diban 2008 | two factors (membrane ×2.2, shell film ×0.62) fitted to Exp. 3–4, using the Fig. 5 ethanol drops | aroma losses MAE 7–9 points; Exp. 5 ethanol 6.0 vs. 5.3 % v/v |
| Diban 2013 (4×28, 19.3 m², real wine) | prediction with the Diban 2008 factors | aroma losses within 0–13 points; ethanol under-predicted at 15 °C |
| Liguori 2013 (0.5×1) | ethanol flux at 20 °C | 1.08–1.32× measured (laminar strip) |
| Liguori 2013, Varavuth 2009 | temperature effect | model over-predicts (×2.1 vs. ×1.1–1.3 for 20→35 °C) |
| Corona 2019 (1.7×5.5) | aroma losses vs. closed-strip equilibrium bound | measured 58–94 % exceed the 19–27 % bound: sorption or tank losses |

With the literature-validated module factors (`lit_run10.py`), the aroma-locked loop at a 3 % set-point with leak 0.05 keeps 90 % of esters (92 % pre-loaded), against 58 % for a water tank. Wine side matters ≤ 1 point.

### Diban et al. in detail (`diban.py`, `diban_m2m*.py`, `diban_m2e.py`)

`diban.py` holds the tabulated data and series digitised from the figures of Diban 2008 (Fig. 5, 6) and Diban 2013 (Fig. 3, 4, 7). It also re-implements the Diban 2013 model from its published equations.

- **Model to model:**
  - The re-implementation reproduces the paper's ethanol resistance (3.7–4.1e5 vs. 3.4–3.7e5 s/m) and its resistance split.
  - The paper's own tank simulations are recovered only with the membrane coefficient ×0.20 (within ±0.3 % v/v over 4 runs). The simulations and the stated parameters therefore differ by about 5×.
  - The simulated aroma plateaus follow the 2008 partition coefficients, not the 2013 Table 5 values.
  - This model and Diban's agree on the industrial scenario (Fig. 7) within 0.6 % v/v ethanol and 4 points aroma loss.
- **Model to experiment (factors fitted on 2008 Exp. 3–4 only):**
  - D13 industrial aroma losses: MAE 5.1 points.
  - D08 real Merlot: MAE 10.6 points.
  - D08 low-flow Exp. 5: over-predicts ester losses by 10–30 points.
  - Ethyl octanoate is under-predicted by 25–38 points in every 2008 run (sorption).
  - D13 ethanol: strip-side RMSE 0.13–0.56 % v/v with ethanol volatility held at 25 °C, as Diban did, against 1.66–1.75 % v/v with thermodynamic temperature dependence.
- **Data checks:** in D13 only 79–86 % of the ethanol removed from the wine reaches the strip tank, and D08 aroma mass balances close only to 0.59–1.27.

## Limitations

- The module factors come from Liqui-Cel X50 data (Diban 2008). Other membranes and module designs need one ethanol-plus-aroma run each to recalibrate.
- The regenerator is modelled as an ideal set-point controller with a single aroma leak number.
- Not modelled: thermal effects, pore wetting, fouling, and wine chemistry at 30 °C.

# case330 – hollow-fibre membrane contactor: verification campaign

Unit cell of one hollow fibre of an osmotic-distillation / membrane-contactor module
(2-D axisymmetric 5° wedge, axis along x): lumen liquid | gas-filled porous membrane |
shell liquid in a Happel free-surface cell. Several dilute volatile species are
transported simultaneously; each partitions between liquid and pore gas with a
dimensionless Henry coefficient K = C_gas / C_liquid.

Two solver routes are exercised:

* **regions** – `foamMultiRun` with `speciesFluid` (lumen, shell) and `speciesSolid`
  (membrane), coupled by `sievertsCoupledMixed` (`partition linear`), now with several
  species per region (`speciesList (...)` in `speciesProperties`).
* **partition** – the new single-region module `speciesPartitionFluid`: every species is
  solved for its gas-equivalent concentration g (C = g/K), continuous across all phase
  boundaries, with cell fields `K_<n>`, `D_<n>`; the face diffusivity D/K is the
  distance-weighted series (harmonic) value, so equilibrium and flux continuity hold
  implicitly. Needs no inter-region iterations: converges in ~15 steady iterations
  where the partitioned coupling needs thousands when liquid-film and membrane
  resistances are comparable (spectral radius → 1 with mesh refinement).

The flow is fully developed and frozen (`PIMPLE { flow no; }`): Poiseuille in the
lumen, the exact Happel profile in the shell, written cell-by-cell by `setfields.py`
/ `setflow.py`. Mesh vertices sit at y = r, z = ±r tan θ so that the planar wedge is
exactly similar to the axisymmetric geometry (the common y = r cos θ placement shrinks
every radius by cos θ and leaves a 0.1 % systematic error in the Graetz decay).

## Cases and references

| Case | Physics | Reference |
|---|---|---|
| V1 | lumen Graetz, wall C = 0, three D | eigen-solution of the Graetz problem (FV radial operator, N and 2N, Richardson) – Sh∞ = 3.6568 reproduced |
| V2 | lumen + membrane (outer C = 0), K = 1e-4, 1e-3, 1e-2 (Bi = 0.16, 1.6, 16) | Graetz with Robin wall h = K D_m / (r_i ln(r_o/r_i)) |
| V3 | lumen + membrane + shell, counter-current, forward and reverse species | species conservation; regions vs partition cross-check |
| V4 | shell-side Graetz in the Happel cell (wall sink through membrane and lumen) | eigen-solution of the Happel-annulus Graetz problem |

Results (cup-mixing concentration at x = 10, 25, 50 mm and outlet; relative error):

* V1/V2: observed order p = 1.9–2.1 on three meshes; extrapolated error 1e-6 – 1.7e-4;
  fine-mesh error ≤ 1.3e-4 except the deepest-depletion outlet (C ≈ 1e-4): 5e-4.
  Regions and partition give identical numbers.
* V3: lumen loss = shell gain to 6e-6 – 1.3e-5 (the remainder is axial diffusion
  through the end faces). Partition (40 iterations, 6 s) and regions (3000 iterations)
  agree to 5e-10.
* V4: p = 2.05–2.09; extrapolated error 9e-6 – 6e-4 (4e-3 at 23 e-folds of depletion).

## Running

```
source <OpenFOAM-13>/etc/bashrc ; ./Allrun cm 4     # coarse + medium
```

`tools/ref_graetz.py` contains the reference solutions; `results/` holds the summary
JSON files of the reference campaign (coarse, medium, fine).

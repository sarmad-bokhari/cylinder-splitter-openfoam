# Splitter Plate vs Vortex Shedding: OpenFOAM study

A cylinder in a steady flow sheds vortices from alternate sides (the von Kármán street), and the resulting side-to-side force shakes chimneys, cables, risers and sensor masts. A thin **splitter plate** fixed behind the cylinder is a simple passive fix. This project uses **OpenFOAM** to measure how much a plate of each length helps, after first checking the plain cylinder against benchmark values.

![Wake behind the plain cylinder and with splitter plates](figures/wake.png)

**Result (Re = 100):** a plate one diameter long cuts the oscillating lift by **62 %** and mean drag by **14 %**. A plate two diameters long almost stops the shedding: the lift oscillation is 0.006 (vs 0.35 for the bare cylinder) and drag is **20 % lower**. With the 2D plate the wake is still very slowly building up an oscillation after 210 flow-through times, so the flow sits close to the length at which shedding switches off.

![Lift histories and the effect of plate length](figures/splitter_effect.png)

| Splitter L/D | Strouhal St | Mean Cd | Lift amplitude Cl' | Note |
|---:|---:|---:|---:|---|
| 0 (bare cylinder) | 0.168 | 1.391 | 0.351 | |
| 0.5 | 0.149 | 1.285 | 0.313 | |
| 1.0 | 0.141 | 1.200 | 0.132 | |
| 2.0 | 0.131 | 1.118 | 0.006 | oscillation still growing slowly (e-folding time ≈ 54 D/U) |

Values are averaged over the last 40 D/U of each run.

## Setup

| | |
|---|---|
| Flow | Incompressible, laminar, Re = UD/ν = 100 (U = 1, D = 1, ν = 0.01) |
| Domain | 10 D upstream, 25 D downstream, ±10 D sideways (blockage D/H = 5 %) |
| Body | Cylinder, plus a 0.04 D thick plate on the wake centreline, length 0 to 2 D |
| Boundaries | Uniform inflow; outlet p = 0 with inletOutlet velocity; slip side walls; no-slip body |
| Mesh | gmsh, unstructured triangles extruded one cell thick (prisms), 23–26k cells; 0.03 D on the body, 0.1 D in the near wake (`tools/make_mesh.py`) |
| Solver | `pimpleFoam` (PISO mode), backward time scheme, linearUpwindV convection, adaptive Δt at Co ≤ 1 |
| Run | 0–80 D/U to develop the wake (with a small cross-flow kick to start shedding), then 80–130 D/U recorded every 0.2 D/U; the L/D = 1 and 2 cases run on to 210 D/U because their shedding builds up slowly |

## Validation: bare cylinder

| Quantity | This case | Commonly reported, unconfined, Re = 100 |
|---|---:|---:|
| Strouhal number | 0.168 | about 0.164–0.166 |
| Mean drag Cd | 1.39 | about 1.33–1.35 |
| Lift amplitude Cl' | 0.35 | about 0.28–0.33 |

Reference ranges: e.g. Ding et al. (2004) report St = 0.164, Cd = 1.325, Cl' = 0.28; other studies give Cd ≈ 1.33–1.35 and Cl' ≈ 0.33 (see the comparison table in [arXiv:1401.6513](https://arxiv.org/abs/1401.6513)).

All three are a few percent above the unconfined values, which is the expected direction for 5 % blockage: the side walls speed up the flow past the cylinder. A wider domain and a mesh-refinement study would tighten this further (see Limitations).

## A note on tools

The Ubuntu 24.04 `openfoam` package (v1912) used to run these cases crashes on every function object (an `IOstream "sha1"` error), so `forceCoeffs` could not run during the solve. Instead, `tools/forces_from_fields.py` computes the force on the body from the saved pressure and velocity fields: pressure force Σ p·S over the body faces plus viscous force from the wall shear ν·U_t/d. On a current OpenFOAM install (for example the openfoam.com `openfoam2406` package), the `forceCoeffs` entry in `system/controlDict` works as normal and `analyse.py` reads its output directly.

## Limitations

* 2D and laminar: valid near Re = 100; three-dimensional wake modes appear above Re ≈ 190
* No mesh-independence study yet; the near-wall size (0.03 D) is typical for this Re but should be confirmed with `--fine 1.4`
* 5 % blockage raises St and Cd slightly, as shown above
* The plate is rigid and fixed; a flexible or free-to-rotate plate behaves differently

## Run it

Needs OpenFOAM (v1912 or newer, ESI/openfoam.com flavour), Python 3 and gmsh. On Windows, use WSL2 with Ubuntu.

```bash
pip install -r requirements.txt
# source your OpenFOAM install first, e.g.  source /usr/lib/openfoam/openfoam2406/etc/bashrc
bash tools/run_case.sh cases/L0 0           # bare cylinder (~30-60 min on one core)
bash tools/run_case.sh cases/L1 1           # splitter plate 1 D long
# Ubuntu 24.04 apt package only:  NO_FUNCTIONS=1 bash tools/run_case.sh ...  then
python tools/forces_from_fields.py cases/L0
python analyse.py cases/L0 cases/L1          # St, Cd, Cl' and figures
python tools/plot_field.py cases/L0 cases/L1 --out figures/wake.png
```

The force histories from these runs are in `results/` so the figures can be checked without re-running.

## Project structure

```
template/                    OpenFOAM case (0/, constant/, system/)
tools/make_mesh.py           gmsh mesh of cylinder + optional splitter plate
tools/run_case.sh            mesh, convert, run (develop, then record)
tools/forces_from_fields.py  Cd, Cl from saved fields (backup for forceCoeffs)
tools/plot_field.py          wake plot
analyse.py                   Strouhal number, mean drag, lift amplitude, figures
results/                     force histories and checkMesh log from the runs above
```

## About

Mechanical engineer working in CFD (OpenFOAM, Python), FEA and numerical simulation. I take on flow and heat transfer projects. Contact: [Fiverr](https://www.fiverr.com/sarmadbokhari).

# Current sharing in two copper vias

How much current shifts to the neighbouring via when a cavity forms in the left one?
This 2D finite element model solves steady DC conduction and computes the Joule heat source.

![Mesh and current density for a 1.3 µm cavity](examples/defect/preview.png)

## Run

Use Python 3.11 or 3.12 with the packages in `requirements.txt`. In a new environment, run
`python -m pip install -r requirements.txt`. Skip this if the dependencies are already installed.

```sh
python main.py
python main.py --radius 1.3
python validation/check.py
```

Lengths are in µm and current is in A. Use `--pitch` for centre spacing, `--size` for
mesh spacing and `--current` for total current. See `python main.py --help`.
Each run creates a unique folder under `results/`. Open `report.md` for the figure,
checks and rerun command, or `copper.vtu` in ParaView. Use `--mesh-only` to skip the solve.

## Reference cases

At 10 mA, with 4 µm wide vias, 14 µm pitch and 4 µm depth, the SciPy results are

| Left cavity radius | Left current | Right current | Resistance | Joule power |
|---|---:|---:|---:|---:|
| 0 µm | 50.00% | 50.00% | 55.24 mΩ | 5.52 µW |
| 1.3 µm | 47.27% | 52.73% | 56.28 mΩ | 5.63 µW |

The cavity passes through the whole model depth. Real cylindrical vias can redistribute
current in three dimensions. These examples do not predict void growth or lifetime.

## Method and checks

Gmsh meshes the copper and dielectric. Linear triangles solve $\nabla\cdot(\sigma\nabla V)=0$
in copper only. The upper left contact is equipotential, the lower right is grounded,
and other surfaces are insulating. Scale the unit-voltage solution to the specified current.
Compute $\mathbf{j}=-\sigma\nabla V$ and $q=|\mathbf{j}|^2/\sigma$.

[Verification notes](validation/README.md) cover the analytic benchmark, mesh sensitivity
and optional FEniCSx comparison. Both backends run in serial.

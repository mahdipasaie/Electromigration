# Electromigration in paired copper vias

Created and maintained by [Mahdi Pashaei](https://github.com/mahdipasaie) · [MIT license](LICENSE) · [Citation](CITATION.cff)

How much extra current does a healthy via carry when its neighbour contains a void? This 2D finite element model compares two parallel copper vias at fixed total current and tracks how current redistribution affects heating, stress and atomic transport.

[Model and switches](MODEL.md) · [Numerical verification](validation/README.md) · [Experimental validation proposal](validation/experimental/README.md)

## Reference result

At 10 mA, a 1.3 µm radius cavity in the left via shifts **0.27 mA** to the right via. Both vias are 4 µm wide, with 14 µm centre spacing and 4 µm out-of-plane depth.

| Simulated case | Left current | Right current | Pair resistance |
|---|---:|---:|---:|
| [Healthy](examples/healthy/report.md) | 50.00% | 50.00% | 55.24 mΩ |
| [Left via with cavity](examples/defect/report.md) | 47.27% | 52.73% | 56.28 mΩ |

![Mesh and current density for the paired vias with a circular cavity in the left via](examples/defect/preview.png)

## Run the model

Use Python 3.11 or 3.12. From the repository root, install the dependencies and run both reference cases. The default SciPy solver computes electrical conduction and Joule heating.

```sh
python -m pip install -r requirements.txt
python main.py
python main.py --radius 1.3
```

To include heat transfer, stress, atomic transport and damage screening, run

```sh
python main.py --radius 1.3 --thermal --feedback --mechanics --expansion \
  --diffusion --electromigration --stress_migration --thermomigration \
  --voids --failure
```

Omit `--feedback` to solve for temperature with constant resistivity. Use `python main.py --help` for all options. Lengths are in µm and current is in A.

## What happens during a run

1. Current crowds around the cavity. Joule heating raises the temperature, which can change copper resistivity.
2. Bonded copper and dielectric expand at different rates, generating stress.
3. Electron wind and gradients in concentration, temperature and hydrostatic stress drive copper atoms.
4. The model estimates local porosity from depletion and recalculates resistance to screen for a threshold crossing.

Each run gets a folder in `results/`. Start with `report.md` for plots and the rerun command, then check `log.txt` for warnings. `summary.json` records inputs and results. When enabled, transport writes `history.csv` and feedback writes `feedback.csv`. Open `.vtu` fields in ParaView.

## What the results can tell us

The [numerical tests](validation/README.md) check the equations and solvers. **Experimental validation is pending.** Local depletion remains mesh-sensitive, and blocking contacts can produce the largest depletion at a terminal. Compare the two via minima separately.

The mesh and driving fields stay fixed during transport. A resistance threshold crossing cannot establish service life. The [validation proposal](validation/experimental/README.md) explains how to test copper drift and via resistance against published measurements.

## Citation and provenance

Please cite Mahdi Pashaei, *Electromigration in paired copper vias*, with the [release](https://github.com/mahdipasaie/Electromigration/releases) or commit used. The example data are simulation outputs from this project. Published measurements and material parameters are credited to their sources in the model reference and validation proposal.

The MIT license covers this project's original code and documentation. Third-party packages and cited works retain their own licenses.

# Electromigration in paired copper vias

How does a manufacturing void in one copper via affect its neighbour? This 2D finite element model follows current redistribution, heating, stress and atomic transport in two parallel vias.

At 10 mA, a **1.3 µm radius void** in the left via raises the right via’s share of current from **50.00% to 52.73%** in the reference geometry.

![Mesh and current density around a circular void in the left copper via](examples/defect/preview.png)

## How the physics connects

1. **Current and heat.** Current crowds around the void and shifts toward the other via. Joule heating raises the temperature. Optional feedback updates copper resistivity as the temperature changes.
2. **Stress.** Copper and the surrounding dielectric expand differently. Their bonded interface constrains expansion and produces thermal stress.
3. **Atomic transport.** Electron wind drives electromigration. Gradients in concentration, temperature and hydrostatic stress also move copper atoms.
4. **Damage.** The model estimates new porosity from atomic depletion and recalculates resistance to check whether it crosses a chosen threshold.

## Quick start

Use Python 3.11 or 3.12. From the repository root, compare the healthy and defective cases with electrical conduction and Joule heating enabled by default.

```sh
python -m pip install -r requirements.txt
python main.py
python main.py --radius 1.3
```

Run the same defect with all physics enabled.

```sh
python main.py --radius 1.3 --thermal --feedback --mechanics --expansion \
  --diffusion --electromigration --stress_migration --thermomigration \
  --voids --failure
```

Omit `--feedback` to keep resistivity constant while solving for temperature. Use `python main.py --help` for all switches. Lengths are in µm and current is in A.

Each run creates a folder under `results/`. Check `log.txt` for warnings and failures. Transport writes `history.csv` per step and temperature feedback writes `feedback.csv` per iteration. Open `report.md` for plots, checks and the exact rerun command, or load the `.vtu` fields in ParaView.

## Interpreting results

Use these results to compare scenarios. The model estimates porosity on a fixed mesh and holds the driving fields fixed during atomic transport. Blocking contacts can cause the strongest depletion at a terminal, so check the two via minima separately. **Threshold times are uncalibrated and cannot establish service life.**

[Equations, parameters and switches](MODEL.md) · [Verification tests](validation/README.md)

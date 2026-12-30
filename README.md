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

## Physics switches

```sh
python main.py --mesh-only
python main.py --no-joule
python main.py                           # DC and Joule source, as before
python main.py --thermal --radius 1.3
python main.py --preset tsv --thermal --sink 293.15
```

Use --[no-]electrical, --[no-]joule and --[no-]thermal. Joule heating requires
DC, and the coupled thermal run requires Joule heating. Mesh-only overrides
all switches. The report records effective switches and a replay command.

The steady equation is −div(k grad T) = q. Only copper generates heat.
The bottom face is fixed at --sink (K). All other exposed faces, including
the cavity, are adiabatic. Copper and dielectric share interface nodes.
Use --k_cu and --k_gap in W/(m K), default 400 and 1.4. The latter is an
illustrative oxide-like dielectric. Thermal FEM uses SciPy for either DC
backend. Temperature feedback and transport are separate options below.
See temperature.png and thermal.vtu in each thermal run.

### Reference geometry

The tsv preset adapts the 10 µm copper diameter, 20 µm substrate height
and 400 W/(m K) copper conductivity from [Design and implementation of
thermal collection networks in 3-D IC structures](https://www.sciencedirect.com/science/article/pii/S240584402200007X).
We use a 10 × 10 µm square section and a homogeneous dielectric in place
of the cylindrical via, liner and silicon stack. Pitch (25 µm), rail length
(55 µm), thickness (2 µm), total current (10 mA) and cooling are assumptions.
This is a sensitivity case without experimental calibration. Explicit flags
override preset values.

Run both checks after changes. Omit --fenicsx if DOLFINx is unavailable.

```sh
python validation/check.py --fenicsx
python validation/test_thermal.py -v
```

## Optional electrothermal feedback

```sh
python main.py --radius 1.3 --thermal --no-feedback
python main.py --radius 1.3 --thermal --feedback
python validation/test_feedback.py --fenicsx -v
```

Feedback is off by default. One-way heating uses constant copper conductivity
even when the sink changes. With feedback, the electrical solver uses
σ = σ₀ / [1 + α(T − 293.15 K)] at each copper triangle's mean temperature.
The default --alpha 0.00393 K⁻¹ is a bulk copper approximation
([NBS Copper Wire Tables](https://nvlpubs.nist.gov/nistpubs/Legacy/circ/nbscircular31e2.pdf#page=40)).
Reassess this linear law for large temperature excursions or different films.

Starting at the sink temperature, each iteration recomputes voltage at fixed
total current, local Joule heating and steady temperature. The maximum absolute
temperature difference **before** damping must be within --tolerance 1e-7 K.
Update the temperature by --relaxation 0.7 times this difference field.
The limit is --iterations 40. An invalid resistivity or exhausted limit stops
the run with failure.json. Check summary.json for the iteration history and
copper.vtu for conductivity. Compare resistance, peak rise and branch currents
at identical inputs with and without feedback before deciding to omit it.

## Plane-strain mechanics

```sh
python main.py --thermal --mechanics --expansion --radius 1.3
python main.py --thermal --feedback --mechanics --expansion --radius 1.3
python main.py --thermal --mechanics --no-expansion
python validation/test_mechanics.py -v
```

Both --mechanics and --expansion default to off. Expansion requires thermal
and mechanical solves. Without expansion there is no applied mechanical load,
so the expected displacement and stress are zero. Mechanics does not feed
back into the geometry, conductivity or heat equation.

SciPy solves linear elastic equilibrium on bonded copper and dielectric
triangles. Out-of-plane strain is zero. The bottom can slide horizontally,
except at the lower left corner. Other faces and the hole are traction free.
Free thermal strain is CTE × (element mean temperature − --stress_free),
with a separate stress-free reference of 293.15 K. Changing --sink alone
therefore imposes a temperature offset relative to this reference.

| Material | Young modulus (Pa) | Poisson ratio | CTE (1/K) |
|---|---:|---:|---:|
| Cu | 121e9 | 0.34 | 17.3e-6 |
| SiO₂-like gap | 70e9 | 0.16 | 0.6e-6 |

Constant reference values adapted from [TSV material properties table](https://doi.org/10.35848/1347-4065/ab85aa).
Override with --young_cu, --nu_cu, --cte_cu and corresponding _gap flags.
The model omits plasticity, fabrication residual stress and damage.

See mechanics.png for displacement magnitude and stress maps. In mechanics.vtu,
the first two coordinates and displacement components are x and z.
Cell stresses include out-of-plane yy. Hydrostatic stress is the mean of all
three normal stresses, positive in tension. Use area averages for mesh studies.
Corner stress peaks are mesh dependent and do not establish failure limits.

## Transient atomic transport

```sh
python main.py --diffusion --no-electrical --no-joule
python main.py --radius 1.3 --thermal --diffusion --electromigration
python validation/test_transport.py -v
```

Both switches default to off. Electromigration needs diffusion and DC.
The normalized density c = C/C₀ starts at 1. Solve ∂c/∂t = −div F with
F = −D grad c + c D Z* e E/(kB T), E = −grad V. A negative --charge
drives atoms against the electric field. See [Cu interconnect transport
model](https://doi.org/10.1149/2.0171501jss). The temperature is the
steady element mean or --sink if heat conduction is disabled. Stress and temperature-gradient forces are optional.

The defaults --diffusivity 1e-16 (m²/s), --charge -5, --duration 10000 (s)
and --steps 20 are numerical examples. Calibrate D and Z* for the relevant
path and temperature before interpreting times. All copper surfaces block
atoms, including electrical contacts, so extrema may occur at the terminals.
The geometry stays fixed. Optional porosity analysis follows below.

SciPy uses lumped linear triangles and backward Euler. Runs reject element
Péclet numbers above 2, negative concentrations and relative mass errors
above 1e-8. Refine space and time separately before interpreting minima.
See transport.png and transport.vtu for final relative density and the
element flux divided by C₀. summary.json records extrema and mass error
at each time step.

## Combined transport and damage screening

```sh
python main.py --radius 1.3 --thermal --feedback --mechanics --expansion \
  --diffusion --electromigration --stress_migration --thermomigration \
  --voids --failure
```

Every additional process defaults to off. Remove any force flag to isolate
its contribution. Removing a prerequisite also requires disabling its dependents.

| Option | Requires | Effect |
|---|---|---|
| --stress_migration | expansion and diffusion | Drives atoms toward tension for positive atomic volume |
| --thermomigration | thermal and diffusion | Positive heat of transport drives atoms toward cooler regions |
| --voids | diffusion | Estimates irreversible new porosity on copper triangles |
| --failure | voids and electrical | Recomputes resistance with damage and reports the first sampled threshold crossing |

Following the [migration flux formulation](https://www.ifte.de/mitarbeiter/rothe/SBCCI_2022_rothe.pdf),
the extra drift velocities are D Ω grad(σh)/(kB T) and −D Q* grad(T)/(kB T²).
Hydrostatic stress is tension positive. Recover nodal stresses by area averaging
copper elements only before differentiation. --atomic_volume is in m³ and
--heat_transport is in eV. Check mesh sensitivity near interfaces.
The default Ω = 1.18e-29 m³ and Q* = 0.1 eV are illustrative inputs.

For fast, unipolar rectangular pulses use --duty 0.5 for 50% duty.
The default 1 means DC. --current is always the mean in amperes.
The on-current is mean/duty. With fixed conductivity, mean Joule power
scales as 1/duty. Voltage, current density and electron drift are cycle
averages. Heat and stress use mean heating. This approximation assumes
negligible temperature ripple and cannot resolve individual pulses.

### Interpreting the damage estimate

This phenomenological screening model has no experimental calibration.
Each step sets a target porosity to max(0, 1 − mean(c) − nucleation).
New porosity starts at zero and relaxes upward toward this target by
1 − exp(−dt/growth_time). Defaults are --nucleation 0.001 and
--growth_time 1000 seconds. No healing is allowed. The porosity is a
diagnostic derived from depletion, with no second removal of atoms.
The original cavity is excluded from the reported new volume.

With --failure, a separate SciPy DC solve at each step uses conductivity
scaled by max(1 − porosity, 1e-6). The threshold is relative to undamaged
resistance at the same initial defect and temperature. --failure_fraction
0.1 means a 10% increase. The reported time has one-step resolution.
An unreached threshold has null time. No extrapolation is performed.

Inspect damage.png, damage.vtu and damage.csv. The original fields remain
fixed during transport. There is no moving cavity boundary, stress feedback
from redistribution, or calibrated service lifetime. Contact depletion
can dominate this global criterion. Inspect both via minima separately.

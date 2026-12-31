# Numerical verification

Run `python validation/check.py` from the project root. Reference values are in
[reference.txt](reference.txt). Gmsh versions may produce slightly different meshes.

- The straight bar has length 6 µm, width 2 µm and depth 3 µm. At 12 mA the exact solution
  has uniform current density 2 GA/m² and linear voltage. Check resistance against
  $R=L/(\sigma w d)$ and integrated heating against $I^2R$. Mixed triangle orientations
  test the gradient sign.
- Check the meshed copper and dielectric areas. Doubling current must double voltage
  and quadruple power. Doubling the depth at fixed current must halve resistance.
- Compare three mesh spacings per case. Require the two finest resistances to agree
  within 1% and the healthy branches to split the current within 0.1 percentage points.
  Refinement does not establish convergence of peak current at sharp corners.
- The optional command `python validation/check.py --fenicsx` also solves the analytic
  case and compares the two P1 voltage fields on each mesh. It requires a real-valued
  DOLFINx installation with PETSc. Use `python main.py --backend fenicsx` for a single run.

## Implementation details

All lengths enter the assembly in metres. For constant depth $d$ the element matrix is
$K_{ab}=\sigma d A_e\nabla N_a\cdot\nabla N_b$. The uniform factor $\sigma d$ cancels
in the FEniCSx unit-voltage weak form. Both paths use the dimensional matrix to recover
contact reactions. Their sum at the inlet determines the scale for the requested current.

The downward branch current is $I_i=-(d/H)\sum_{e\in i}j_{z,e} A_e$.
This averages across the via height $H$. The cavity contributes zero.
Compare $d\sum_e q_e A_e$ with the terminal power $I\Delta V$.
The maximum reported error is the largest of the relative power mismatch, outlet
imbalance, branch imbalance and largest free-node residual divided by applied current.

The Gmsh file uses µm. The copper VTU uses metres and maps physical (x,z) to file (x,y).
Joule heat density is in W/m³. The colour scale clips the peaks for display only.
These checks verify the discretization against simple cases. There is no experimental
calibration. No thermal or mass-transport equation is solved.

## Adding physics

1. Test the new solver alone against an exact solution with known units and
   boundary conditions. Test zero forcing and material interfaces.
2. Check the transferred field and integral balance across physics. Include
   a scaling test and reject missing dependencies.
3. Compare three meshes for healthy and defective cases. Track the quantity
   of interest separately from the algebraic residual.
4. Disable the new physics and rerun earlier tests. Verify output fields and
   replay commands. Preserve a failing example as a test whenever a bug is fixed.
5. Compare with independent measurements before using predictions for design.

Run python validation/test_thermal.py -v for the heat tests. For a slab
of thickness L, rise at height z is q z (2L − z)/(2k). The suite checks
convergence to this profile, a two-layer interface, zero heating, heat
removed versus IV, fourfold rise at double current, unchanged DC potential,
and less than 1% change in peak rise between the two finest via meshes.
Run one case with python validation/test_thermal.py Heat.test_interface.

Run python validation/test_feedback.py --fenicsx -v to test the zero-coefficient
limit, local conductivity and heating laws, heat balance, relaxation independence,
failure handling and cross-backend agreement. Omit --fenicsx for SciPy only.
The elevated current is a numerical test input, not an operating recommendation.

## Thermomechanical checks

Run python validation/test_mechanics.py -v. For a uniform free thermal strain e,
in-plane expansion under plane strain is (1+ν)e and the out-of-plane stress is
−Ee. Full restraint gives equal normal stresses −Ee/(1−2ν) and zero von Mises.
Checks include zero applied load, linear scaling, unchanged upstream solutions,
field export and less than 2% change in area-average copper von Mises stress
between the two finest meshes for both geometries. These benchmarks test
numerical implementation. Actual support conditions and stress-free temperature
require independent validation.

Run python validation/test_transport.py -v for transient cosine decay
under refinement and the zero-flux exponential steady profile for both
drift directions. Uniform density must stay uniform with zero drift.
Also check the coupled via with reversed charge, mass conservation and
independent time-step refinement before interpreting depletion.

Run python validation/test_damage.py -v for stress recovery, signed thermal
and stress drift, superposition, pulse heating, irreversible porosity and
the resistance ratio 1/(1−p) for spatially uniform porosity p. Tests cover
both reached and unreached thresholds. These checks do not calibrate the
porosity law or establish a physical failure criterion.

## Weak forms and run diagnostics

Run `python validation/test_audit.py -v`. A mixed-orientation patch reconstructs
gradients by inverting the affine interpolation matrix independently of the
production routine. It checks the following discrete balances against test
functions that vanish on the prescribed degrees of freedom. Integrals include
the uniform model depth. Natural boundary terms vanish on insulated, free or
blocking faces.

- **Charge** — $\int \sigma \nabla V\cdot\nabla w=0$. Scale the unit-drop
  solution to the requested mean current. For rectangular pulses the mean
  heating equals mean current times mean voltage divided by the duty fraction.
- **Heat** — $\int k\nabla T\cdot\nabla w=\int q w$ with a fixed bottom temperature.
- **Mechanics** — $\int \epsilon(w):\sigma=0$ with
  $\sigma=\mathbb C:(\epsilon(u)-\alpha_T(T-T_0)I)$.
  Plane strain sets total out-of-plane strain to zero. Thermal strain remains
  three-dimensional. Cell-mean temperature gives the exact linear element load.
- **Transport** — $w^T M_L(c^{n+1}-c^n)/\Delta t=\int \nabla w\cdot F^{n+1}$
  with lumped mass and $F=-D\nabla c+c v$. The drift velocity is constant per
  cell. Testing with one explains conservation of the lumped total density.

The feedback iteration and irreversible porosity law are algebraic updates.
Their separate checks cover fixed-point consistency and the prescribed damage
law. These tests cannot validate the physical material inputs.

Each `log.txt` includes elapsed seconds and enabled checks. The electrical,
thermal and mechanical normalized errors have a 1e-6 limit. Transport checks
nonnegative density, relative mass error and the infinity norm of the linear
residual divided by the RHS infinity norm (both errors limited to 1e-8).
The element Péclet limit is a drift-resolution screen. Passing it does not
guarantee monotonicity or spatial accuracy.

### Refinement example

SciPy, 1.3 µm cavity, 10 mA, 10,000 s, all optional physics enabled.
Depletion is one minus the minimum normalized density in the right via.

| Mesh size (µm) | Steps | Initial R (mΩ) | Right depletion (ppm) | Resistance increase (%) |
|---:|---:|---:|---:|---:|
| 0.62 | 20 | 56.23204 | 3.213 | 0.007413 |
| 0.42 | 20 | 56.27797 | 3.483 | 0.007479 |
| 0.30 | 20 | 56.30443 | 3.887 | 0.007501 |
| 0.42 | 40 | 56.27797 | 3.488 | 0.007407 |
| 0.42 | 80 | 56.27797 | 3.491 | 0.007367 |

Vary `--size` and `--steps` separately in the combined example in MODEL.md.
Peak right-via depletion remains mesh sensitive. Check stress recovery near
corners and contact conditions before using this local quantity for design.

## Reading resolution warnings

The logged edge range is measured on the generated mesh. Triangle quality
is $4\sqrt{3}A/\sum_i l_i^2$ and values below 0.2 flag thin elements.
The transient checks use each copper triangle's shortest altitude $h$,
the actual step $\Delta t$ and the local drift speed. Steady solves have
no physical time step.

- Fo = $D\Delta t/h^2$ compares step duration with local diffusion time.
- Co = $|v|\Delta t/h$ measures drift distance in mesh units.
- The rate indicator $\Delta t\|M_L^{-1} A\|_\infty$ bounds the magnitude
  of the fastest discrete eigenvalue times the step. It can overestimate
  the rates excited by this loading. It is not a stiffness ratio.
- The 1-norm condition estimate for $M_L+\Delta t A$ uses the existing
  sparse LU factors. This lower estimate can miss ill-conditioning.
  Above 1e10, inspect distorted elements and large differences in mesh size.

Fo or Co above 1, or a rate indicator above 10, triggers an accuracy advisory
when drift is present. These are heuristics, not backward Euler stability
limits. Double --steps without changing --duration and compare the outputs
of interest. For damage, also resolve --growth_time. Vary --size separately
and recheck time resolution after refining. No warning changes solver settings.

## Diagnosing a run

Read the final status in `log.txt`, then find the first WARNING, ERROR or
CRITICAL line. Times on the left are elapsed wall seconds. The physics label
indicates where an issue was detected. An upstream field may be the cause.
Nonfinite field indices are zero-based in the solver's local node or cell
order. The mechanical stiffness diagonal spread is only a lower bound on
the condition number for a supported positive-definite system.

- `feedback.csv` records every completed iteration, including undamped
  residual, ratio to the previous residual and electrical and thermal errors.
  Ratios above one indicate growth. The first ratio is blank.
- `history.csv` records each completed transport step in simulated seconds,
  including concentration extrema, maximum local depletion rate (1/s),
  solve residual and mass error. Damage adds growth in µm³/s, volume and
  peak porosity. Resistance screening adds fractional resistance change
  and its DC balance error. The log shows up to ten progress updates.

Rows are written during the solve. If a step fails, use the last completed
row and the step or iteration reported in the log. Each CSV exists only
once its corresponding solver has completed at least one update.

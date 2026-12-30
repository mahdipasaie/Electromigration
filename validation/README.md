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

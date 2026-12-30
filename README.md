# Electromigration | Stage 1 · Electrical current sharing

How does a cavity in the left copper via change the current in its healthy neighbour at fixed total current? This first model calculates DC conduction and the Joule heat source. Thermal evolution, stress, atomic transport and lifetime prediction are future stages.

## Run from the extracted folder

Use the existing tsv environment. The default direct solver uses SciPy. If dependencies are missing, conda-forge supplies numpy scipy matplotlib python-gmsh meshio. Avoid installing a second Gmsh binding if one is already present.

    conda activate tsv
    python -c "import numpy, scipy, gmsh, matplotlib, meshio"
    python main.py --mesh-only
    python main.py
    python main.py --radius 1.3
    python main.py --pitch 10 --radius 1.3
    python validation/check.py

For the optional DOLFINx backend use a recent real-scalar FEniCSx installation, in serial. This path has not been executed in the build environment. The second command compares both solvers on six meshes.

    python main.py --backend fenicsx --radius 1.3
    python validation/check.py --fenicsx

## Inspect the results

Open plots/ for the mesh and current-density images. The colour scale clips the highest corner values for readability. Each results/ subfolder contains a Gmsh domain.msh in micrometres (physical groups 1 copper, 2 dielectric, 11 inlet, 12 outlet). Solved cases include summary.json and copper.vtu in metres for ParaView. Select J_A_per_m2 magnitude for current density or Joule_W_per_m3 for the heating source. Planar coordinates x,z are stored as x,y. Reruns with identical pitch, radius, size and backend replace the corresponding results. Back up examples before editing other parameters.

## Model and checks

Dimensions and current in config.py are illustrative. The 2D cross-section is extruded uniformly through 4 µm. Each via is a strip, and the circular cavity passes through that depth. This cannot represent current bypassing a spherical void in 3D.

Solve div(sigma grad V) = 0 with linear triangular elements on copper only. The upper left end is equipotential, the lower right end grounded. All other boundaries block current. Scale a unit voltage solution to 10 mA using terminal reactions. Compute J = -sigma grad V. Branch currents are integrals of downward J over each leg multiplied by depth and divided by height. This averages cross-section currents over the leg, with zero contribution from the cavity.

Check terminal balance, branch sum, interior residual and integrated Joule power against I times voltage drop. See validation/reference.txt for the three mesh sizes in each case. The check requires under 1% resistance change from the medium to fine mesh. Sharp corners lead to mesh-sensitive peak densities. Compare integrated quantities, not nodal peaks. The symmetric layout at zero radius gives a 50/50 split by rotational symmetry at every pitch. Introduce a cavity to study imbalance.

The example runs used Gmsh 5 and SciPy. Other mesher versions can produce different element counts. These are numerical checks, not experimental validation.

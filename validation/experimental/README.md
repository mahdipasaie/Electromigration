# Experimental validation proposal

[Project overview](../../README.md) · [Model assumptions](../../MODEL.md) · [Numerical tests](../README.md)

**Status — proposed.** No experimental benchmark below has been completed. The goal is to determine which model outputs can support comparisons between a defective via and its healthy neighbour.

**First priority — copper drift.** Start by checking whether the pure-copper measurements in Stage 2 support an independent test. While gathering those data, run Stage 1 as the simplest electrical benchmark. Keep all benchmark geometries and fitted coefficients separate from the paired-via defaults.

| Stage | Observable | Proposed decision rule |
|---|---|---|
| 1. Single via | Four-terminal resistance | Less than 10% relative error against the measured median |
| 2. Copper strip | Cathode depletion-front speed | Correct direction and less than 20% relative error on each reserved condition |
| 3. TSV and metal line | Damage locations | Compare predefined regions with microscopy and report misses and false positives |

The percentages are proposed research targets. They have no standing as industrial acceptance limits. Set the evaluation rules before fitting and report measurement and numerical uncertainty alongside each error.

## 1. Single-via resistance

[Lamy et al., DC electrical measurements and Fig. 3](https://pure.tue.nl/ws/files/3074222/Metis247388.pdf#page=3) report a **15.3 mΩ median** from 250 individual vias measured with a Kelvin structure. Their nominal cylinder is 20 µm in diameter and 250 µm deep. They use a plated-copper resistivity of 2.0 µΩ·cm.

1. Use the electrical solver alone. Match the central via's voltage-sense planes and exclude lead resistance. Do not compare the full paired-via resistance with the single-via measurement.
2. Check the analytical cylinder value $R=4\rho L/(\pi d^2)$, about **15.9 mΩ**. A uniform 2D strip of width $d$ and depth $\pi d/4$ preserves the conducting area for this axial check. It cannot resolve 3D current spreading at pads.
3. Compare FEM with the analytical value first, then with the measured median. Vary diameter and resistivity within documented uncertainties. Report any unresolved contact or geometry effects.

## 2. Copper drift under electromigration

Use the pure-Cu specimens from [Lee, Hu and Tu (1995)](https://doi.org/10.1063/1.359851). [Tu’s review, Fig. 4](https://www.seas.ucla.edu/ethinfilm/paper/JAP05451.pdf#page=3) shows a useful reference sequence at **400 °C**, **2.1 × 10⁶ A/cm²** and **2.5, 3.5 and 4.5 h**. The reported drift speed is approximately **2 µm/h**.

### Data check before implementation

Confirm the strip dimensions, cap and substrate, electrical return path, temperature definition, electron direction and SEM scale. Record the displacement of the same cathode feature at each image time. Estimate uncertainty from the image scale and repeated readings. The three frames form one time series, not three independent tests.

Reserve at least one different current density or temperature before fitting. If only one usable series is available, label the result a calibration exercise and seek another dataset before claiming validation.

### Minimal benchmark changes

- Add an isolated strip case using the existing electrical and transport kernels. Convert current density to current using the measured copper area. Prescribe 673.15 K for the reference case and supply resistivity at that temperature. Changing the sink alone leaves the default electrical conductivity unchanged when feedback is off.
- Start with diffusion and electromigration. Leave thermal feedback, stress and damage off to isolate drift. Check whether the experimental strip length and constraints justify neglecting back stress.
- Match the experimental mass exchange at each end. The current blocking-contact model cannot directly predict a receding surface. Define a measurable front or justify a mass-loss-to-displacement conversion before comparing speeds. Never equate local drift velocity or the minimum density with the observed front speed without this check.
- For temperature sweeps, add $D(T)=D_0\exp[-E_a/(k_B T)]$ with consistent energy units. The paper reports 0.73 eV for pure copper. Treat this as a source-specific input and disclose its use. Drift alone constrains the product of effective charge and diffusivity, so avoid fitting both independently.

Fit the slope of front position against time using the same observation times in the model and images. Freeze parameters, predict the reserved cases and report each signed velocity, absolute error and relative error. Plot the measured points with uncertainty beside the prediction.

## 3. Damage location in a TSV structure

The [2024 TSV–metal line study, Tables 1–2 and Figs. 1–2, 5–6, 10–11](https://www.mdpi.com/2073-4352/14/1/37) describes 20 µm diameter, 100 µm deep vias. Sample A used 0.159 A at 100 °C for 210 h. Use each specimen’s own loading and images. The lower-interface observations in Figs. 10–11 belong to sample B.

Reconstruct the actual current path and layer stack. Verify the cross-section used to define current density before assigning the load. Mark upper and lower interfaces at the cathode and anode before running the simulation. Compare the predicted depletion ranking with visible changes in each region. Record obscured regions as unknown. Treat this as a qualitative location check because the model omits grain structure and moving interfaces.

## Reproducibility and scope

For each proposed case, keep a separate folder here with source references, extracted data and units, parameters, a run script, a comparison script and a short report. Preserve figure identifiers, digitization uncertainty and calibration versus reserved labels. Link to source images unless redistribution is permitted.

- Run the [existing checks](../README.md) first. Refine mesh and time step separately and report how the chosen observable changes.
- For nonzero observations, report $100|y_{sim}-y_{obs}|/|y_{obs}|$. Use absolute error near zero. Keep failed comparisons in the report.
- Record the commit, software versions, boundary conditions and all fitted quantities. Keep generated runs out of version control.

**Estimated effort** is 11–19 working days, assuming usable data and no major solver redesign. Allow 1–2 days for extraction, 1–2 for resistance, 3–5 for drift, 4–7 for TSV geometry and imaging, and 1–2 for reporting. Reassess after the data check if a moving boundary is essential.

Even successful component benchmarks leave the central hypothesis open. Testing whether a defect accelerates degradation in a neighbouring via requires matched healthy and defective parallel-via measurements at equal total current, with branch-resolved observations.

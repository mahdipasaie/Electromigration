# Two parallel copper vias

2026-12-30T23:17:11.188761+00:00 · scipy · 31,619 triangles · 15,950 nodes

The left via has a centred cavity of radius 1.3 µm (zero means healthy).
Pitch is 14 µm. Both strips are 4 µm wide and 10 µm high,
with a uniform out-of-plane depth of 4 µm.

## DC results

A fixed 10 mA enters the top left and exits the bottom right.
All other copper boundaries are insulating. Conductivity is 5.8e+07 S/m.

| Quantity | Result |
|---|---:|
| Left current | 47.2685% |
| Right current | 52.7315% |
| Resistance | 56.27823 mΩ |
| Potential drop | 0.562782 mV |
| Joule power | 5.627823 µW |

Current, power and residual checks passed. Maximum normalized error was 3.32e-13
(limit 1e-6). This checks consistency only. It does not measure discretization error.
This electrical-only run does not calculate temperature, degradation or lifetime.

![Simulation output](preview.png)

## Reproduce the electrical case from the project root

This archived example predates the optional coupled solvers. Mesh counts and output metadata can vary with software versions.

```sh
python main.py --length 32.0 --rail 2.0 --height 10.0 --width 4.0 --pitch 14.0 --depth 4.0 --radius 1.3 --current 0.01 --size 0.42 --backend scipy
```

See [summary.json](summary.json) for input values, software versions and source fingerprint.

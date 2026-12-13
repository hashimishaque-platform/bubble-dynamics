# Bubble dynamics

[![checks](https://github.com/hashimishaque-platform/bubble-dynamics/actions/workflows/checks.yml/badge.svg)](https://github.com/hashimishaque-platform/bubble-dynamics/actions/workflows/checks.yml)

A single gas bubble in water driven by an ultrasonic or megasonic sound field, as in wafer
cleaning, computed with the Rayleigh-Plesset and Keller-Miksis equations, with the sound pressure at
which inertial cavitation starts. It is a single-page browser program with no server and no
libraries, plus a Python model with more physics.

**Open the program:** https://hashimishaque.com/bubble-dynamics/

![Radius of a 1 µm bubble driven at 1 MHz and 300 kPa, and the cavitation threshold against bubble size](screenshot.png)

## How to run it

Use it online at the link above, or run it on your own computer. You need
[Node.js](https://nodejs.org) 18 or newer for the checks and Python 3 to rebuild the page.
No packages need to be installed for the page itself.

```
git clone https://github.com/hashimishaque-platform/bubble-dynamics.git
cd bubble-dynamics
python3 -m http.server 8000      # then open http://localhost:8000 in a browser
```

The Python model needs NumPy (SciPy, Matplotlib and Numba are optional):

```
pip install numpy scipy matplotlib
python3 python/bubble_dynamics.py --simulate 2 40 150
```

To change the program, edit `template.html` or `bubble.js` and rebuild the page with `python3 build.py`.
Then run the checks with `node checks.js`; it prints a table of each check with the
expected value and the result of the program.

## About the data

This is a theoretical simulation built from published equations. The checks compare it with known
analytical results. No measured data, and no data from any research centre, were used.

## What it does

- Solves the Keller-Miksis equation (the Rayleigh-Plesset equation with a correction for the
  compressibility of the liquid) with surface tension, viscosity, vapour pressure and a polytropic
  gas, using an adaptive Dormand-Prince Runge-Kutta method.
- The gas can be adiabatic, isothermal, or exchange heat with the liquid. The last option takes an
  effective polytropic exponent and a thermal damping from the linear theory of Prosperetti, Crum
  and Commander (1988), for the chosen bubble size and frequency.
- The liquid can be water at 20, 40 or 60 °C (IAPWS formulations) or 2-propanol at 25 °C
  (published measurements), or any properties typed in. The sources are listed in the page.
- Shows the bubble radius and the sound pressure against time.
- Maps, for bubbles of different sizes, the sound pressure at which a bubble first grows to twice
  its starting radius (a common rule of thumb for inertial cavitation), next to the static Blake
  threshold. A second line shows the same threshold for another gas model (with heat exchange,
  or adiabatic if heat exchange is chosen), so the effect of heat exchange can be seen.
- Draws a regime map of frequency against sound pressure for the chosen bubble: in each cell the
  largest radius is below 1.1 R₀ (near-linear), between 1.1 and 2 R₀ (stable nonlinear) or 2 R₀
  and more (inertial), with the bubble's resonance and the static Blake threshold marked. The map
  is computed in small pieces so the page stays responsive.
- Draws a second regime map, of bubble radius against sound pressure at the chosen frequency, with
  the same bands, the radius in resonance and the static Blake threshold marked.
- Gives the rectified diffusion threshold of the chosen bubble: the sound pressure above which it
  takes up more dissolved gas than it loses in each cycle and grows slowly. It follows Eller and
  Flynn (1965): the gas pressure averaged with weight R⁴ over a cycle of the computed oscillation
  is compared with the dissolved gas c∞/c₀ entered in the form.

## Checks

`node checks.js` runs the same checks as the page:

| Check | Expected | This program |
|---|---|---|
| Period of a small free oscillation divided by the linear-theory period | 1 | 1.000000 |
| Minnaert constant f₀R₀ for air in water without surface tension (m/s) | 3.286 | 3.286 |
| Collapse time of an empty cavity divided by Rayleigh's 0.915 R₀ (ρ/p₀)<sup>1/2</sup> | 1 | 1.00000 |
| Slow driving at 0.97 times the Blake threshold: largest radius | below 2.24 R₀ | 1.81 R₀ |
| Slow driving at 1.03 times the Blake threshold: largest radius | far beyond 2.24 R₀ | 31.4 R₀ |
| Keller-Miksis with c = 10⁹ m/s divided by Rayleigh-Plesset, largest radius | 1 | 1.000000 |
| Heat exchange: κ, μ<sub>th</sub> against the Python model at three sizes and frequencies | equal | equal to 7 digits |
| Heat exchange limits: κ for 0.1 µm at 1 kHz, and for 1 mm at 1 MHz | 1, close to 1.4 | 1.000000, 1.398 |
| Resonant radius at 1 MHz with heat exchange (µm) | between 3.144 and 3.707 | 3.184 |
| Threshold of a 3 µm bubble at 1 MHz with heat exchange, divided by the same with fixed κ and μ + μ<sub>th</sub> | 1 | 1.000000 |
| Water presets at 20, 40 and 60 °C: surface tension and vapour pressure against IAPWS R1-76 and Wagner and Pruss (1993) | equal to 4 digits | equal to 4 digits |
| Static Blake threshold of a 1 µm bubble, water at 20, 40, 60 °C and 2-propanol at 25 °C (kPa) | falling | 142.2, 135.3, 121.5, 104.4 |
| Regime map of a 1 µm bubble at 0.5, 1 and 2 MHz: the threshold found by bisection lies between the highest non-inertial and the lowest inertial cell of each column (kPa) | between | 157 < 169, 173, 176 ≤ 191 |
| Regime map of a 1 µm bubble at 20 kHz (isothermal, half a cycle): boundary cells against the static Blake threshold (kPa) | 142.2 in between | 129.0, 157.0 |
| Regime map of 36 by 30 cells computed in pieces of 30 ms (Node only) | several calls, all short | yes |
| Size map at 1 MHz for 1, 2 and 3 µm: the threshold found by bisection lies between the highest non-inertial and the lowest inertial cell of each column (kPa) | between | 157 < 173 ≤ 191; 129 < 144 ≤ 157; 58.7 < 58.9 ≤ 71.5 |
| Size map column for 1 µm at 1 MHz against the 1 MHz column of the frequency map for 1 µm (Node only) | 30 of 30 cells equal | 30 of 30 |
| Size map at 20 kHz (isothermal, half a cycle) for 0.5, 1, 2 and 5 µm: static Blake threshold between the boundary cells (kPa) | between | 195.8, 142.2, 117.2, 104.3 each in between |
| Size map of 36 by 30 cells computed in pieces of 30 ms (Node only) | several calls, all short | yes |
| Rectified diffusion: 6.097 µm argon bubble at 26.5 kHz in the model of Hilgenfeldt, Lohse and Brenner (1996); sound pressure for equilibrium at c∞/c₀ = 0.035, and ⟨p_g⟩₄/p₀ at 1.15 atm | 1.15 atm; 0.035 | 1.150 atm; 0.03499 |
| Rectified diffusion of a 3 µm bubble at 1 MHz without sound: ⟨p_g⟩₄/p₀ against the gas pressure at rest; threshold with 1 % more dissolved gas | 1.455903; 0 | 1.455903; 0 |

## Files

| File | Contents |
|---|---|
| `index.html` | The program, built from the files below |
| `bubble.js` | The equations and the integrator |
| `template.html` | The page around the code |
| `checks.js` | The checks, for Node.js 18 or newer |
| `build.py` | Puts the page together, with its title, description and preview tags: `python3 build.py` |
| `screenshot.png`, `social.png` | Screenshot for this README, and the preview image shown when the page is shared |
| `python/bubble_dynamics.py` | The Python model: thermal damping after Prosperetti, a Rosenbrock (Rodas4) integrator and regime maps |

## Python model

The Python model came first; the browser page is a simpler implementation of the same equations.
`python/bubble_dynamics.py` solves the Keller-Miksis equation with more physics than the page:
an effective polytropic exponent and thermal damping from Prosperetti's linear theory, a van der
Waals hard core for the gas, and an adaptive Rosenbrock integrator (Rodas4) with an analytic
Jacobian. It also draws regime maps over bubble size, frequency and pressure. It needs NumPy;
SciPy is used for cross-checks, Matplotlib for the figure, and Numba speeds up the maps.

```
python3 python/bubble_dynamics.py --simulate 2 40 150     # R0 = 2 µm, 40 kHz, 150 kPa
python3 python/bubble_dynamics.py --figure maps.png       # regime maps (slow without Numba)
```

At 40 kHz and 150 kPa a 2 µm bubble grows to 15.5 times its radius and collapses; at 1 MHz the
same bubble reaches only 1.87 times. Its result agrees with SciPy's Radau solver to about 10<sup>−7</sup>.

## Limitations

- One spherical bubble in an unbounded liquid; no jets near walls.
- Heat exchange only through linear theory. Gas diffusion does not change the radius during a run; the
  rectified diffusion threshold only tells whether the bubble would grow or dissolve over many cycles.
- The Keller-Miksis equation is first order in the Mach number of the wall.

## References

Lord Rayleigh, Phil. Mag. 34 (1917) 94; Minnaert, Phil. Mag. 16 (1933) 235; Plesset, J. Appl.
Mech. 16 (1949) 277; Blake (1949); Keller and Miksis, J. Acoust. Soc. Am. 68 (1980) 628;
Dormand and Prince, J. Comput. Appl. Math. 6 (1980) 19; Leighton, *The Acoustic Bubble* (1994);
Brennen, *Cavitation and Bubble Dynamics* (1995); Lauterborn and Kurz, Rep. Prog. Phys. 73
(2010) 106501; Eller and Flynn, J. Acoust. Soc. Am. 37 (1965) 493; Fyrillas and Szeri, J. Fluid
Mech. 277 (1994) 381; Hilgenfeldt, Lohse and Brenner, Phys. Fluids 8 (1996) 2808; Brenner,
Hilgenfeldt and Lohse, Rev. Mod. Phys. 74 (2002) 425.

## How to cite

Use the "Cite this repository" box on the GitHub page, which reads `CITATION.cff`. Each
release is archived with its own DOI on Zenodo once the archive is switched on for this
repository. Please give the version you used.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). New models need a source and a check, and the checks
run on every change.

## License

MIT, see `LICENSE`.

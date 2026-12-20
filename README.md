# QTIE — Quantum Time-independent Isotope Engine

QTIE models alpha decay of a deformed heavy nucleus (configured in `main.cpp` with `Z1 = 92.0`, `Z2 = 2.0`, `meow = 3663.6` MeV) by solving the radial Schrödinger equation across $360$ polar angles using a vectorized Numerov integrator, stabilizing the barrier region via inward stitching, normalizing the 3D wavefunction over a sphere, computing the half-life via the WKB Gamow integral, and rendering 3D and $(z, \rho)$ plots through Gnuplot.

---

## Files

* **`main.cpp`** — Defines `PotConst`, `potential()`, `find_inner_turning_point()`, `stitch_inward_tail()`, `compute_3d_norm()`, `to_wavefunction()`, `compute_half_life()`, and `main()`.
* **`dirac.h`** — Defines the `Dirac` wrapper class around `Eigen::VectorXcd` (`ket()`, `bra()`, `set()`, `norm()`).
* **`numet.h`** — Defines the templated `numerov()` integrator returning `Eigen::MatrixXcd`.
* **`plotter.h`** — Declares `plot_wave3d()` and `plot_z_rho()`.
* **`plotter.cpp`** — Implements `plot_wave3d()` and `plot_z_rho()` using a temporary script file (`mkstemp`, `fdopen`, `fork`, `execlp`, `waitpid`) passed to `gnuplot`.

---

## Physical Model & Constants (`PotConst` in `main.cpp`)

| Symbol | Code field | Default | Comment in source |
| :---: | :---: | :---: | :--- |
| $\hbar c$ | `hbar` | $197.32698$ | `hbar * c [MeV * fm]` |
| $k$ | `k` | $1.4399645$ | `e^2 / (4 * pi * eps0) [MeV * fm]` |
| $Z_1$ | `Z1` | $92.0$ | `Uranium daughter` |
| $Z_2$ | `Z2` | $2.0$ | `Alpha particle` |
| $\mu$ | `meow` | $3663.6$ | `Reduced mass (MeV) for Pu-239 -> U-236 + alpha` |
| $\beta_2$ | `beta2` | $0.215$ | — |
| $\beta_4$ | `beta4` | $0.093$ | — |
| $R_{d0}$ | `Rd0` | $7.41$ | `fm` |
| $R_\alpha$ | `Ralfa` | $1.9$ | `fm` |
| $a$ | `a` | $0.55$ | `fm` |
| $V_0$ | `v0` | $150.0$ | `MeV` (overridden by `argv[1]`) |
| $l$ | `l` | $0$ | overridden by `argv[3]` |
| `con` | `con` | $\frac{2\mu}{\hbar^2}$ | `2.0 * meow / (hbar * hbar)` |
| $S_\alpha$ | `S_alpha` | $1.0$ | `Preformation factor (1.0 = bare WKB, ~0.001-0.01 for even-even, smaller for odd-A)` (overridden by `argv[7]`) |

---

## Deformed Interaction Potential (`potential()`)

Using the $m = 0$ spherical harmonics:

$$
Y_{20}(\theta) = \sqrt{\frac{5}{16\pi}}\left(3\cos^2\theta - 1\right), \qquad Y_{40}(\theta) = \frac{3}{16\sqrt{\pi}}\left(35\cos^4\theta - 30\cos^2\theta + 3\right)
$$

The angle-dependent radius is:

$$
R(\theta) = R_{d0}\left(1 + \beta_2 Y_{20}(\theta) + \beta_4 Y_{40}(\theta)\right) + R_\alpha
$$

The total potential is:

$$
V(r, \theta) = V_C(r, \theta) + V_W(r, \theta) + V_{\text{cfg}}(r)
$$

* **Coulomb potential ($V_C$):**

$$
V_C(r, \theta) = \begin{cases} \dfrac{Z_1 Z_2 k}{2 R(\theta)}\left(3 - \dfrac{r^2}{R(\theta)^2}\right), & r \le R(\theta) \\[10pt] \dfrac{Z_1 Z_2 k}{r}\left[1 + \dfrac{3}{5}\left(\dfrac{R_{d0}}{r}\right)^2 \beta_2 Y_{20}(\theta) + \dfrac{1}{3}\left(\dfrac{R_{d0}}{r}\right)^4 \beta_4 Y_{40}(\theta)\right], & r > R(\theta) \end{cases}
$$

* **Woods–Saxon nuclear potential ($V_W$):**

$$
V_W(r, \theta) = -\frac{V_0}{1 + \exp\!\left(\dfrac{r - R(\theta)}{a}\right)}
$$

* **Centrifugal potential ($V_{\text{cfg}}$)** (computed when `l > 0` and `r > 1e-12`):

$$
V_{\text{cfg}}(r) = \frac{\hbar^2 l(l + 1)}{2\mu r^2}
$$

---

## Radial Solver & Numerov Integration (`numet.h`)

The simulation grid in `main()` uses:

* `angles = 360`, `theta = VectorXd::LinSpaced(angles, 0.0, 2.0 * M_PI)`, `dtheta = (2.0 * M_PI) / (angles - 1)`.
* `dr = 0.01`, `steps = 20000` ($r \in [0, 199.99]\text{ fm}$).
* Complex energy `E(e_re, 0)` with $g(r, \theta) = \text{con} \cdot (E - V(r, \theta))$.
* Initial conditions via `Dirac`: $y_0(\theta) = 0$ and $y_1(\theta) = (\Delta r)^{l+1}$.

`numerov()` propagates all angles simultaneously using:

$$
y_{i+1} = \frac{2(1 - 5 w_i)\,y_i - (1 + w_{i-1})\,y_{i-1}}{1 + w_{i+1}}, \qquad w_i = \frac{(\Delta r)^2}{12}\,g_i
$$

---

## Inward Barrier Stitching (`stitch_inward_tail()`)

Using `r_far = 50.0` fm (`idx_far = min(steps - 1, llround(r_far / dr))`):

1. **Inner turning point (`find_inner_turning_point()`):** for each angle, finds the first index `i` in `[2, idx_far)` where $V(r, \theta) - \operatorname{Re}(E)$ crosses from `< 0.0` to `>= 0.0`.
2. **Inward pass:** seeds at `r_far` and `r_far - dr`:

   $$
   \kappa_{\text{far}}(\theta) = \sqrt{\text{con}\cdot\left(V(r_{\text{far}}, \theta) - E\right)}
   $$

   $$
   y_{\text{in},0}(\theta) = 10^{-12}, \qquad y_{\text{in},1}(\theta) = 10^{-12}\exp\!\left(\kappa_{\text{far}}(\theta)\,\Delta r\right)
   $$

   and runs `numerov()` backward from `idx_far` down to `idx_start = min_j(m_j - 1)`.
3. **Log-derivative diagnostic:** before overwriting `u`, prints at the pole (`j = 0`) if `idx_m[0] >= 2` and both amplitudes exceed `1e-300`:

   $$
   \text{dlog\_out} = \frac{u(0, m_0 + 1) - u(0, m_0 - 1)}{2\,\Delta r\,u(0, m_0)}, \qquad \text{dlog\_in} = \frac{u_{\text{in}}(0, k_{m_0} - 1) - u_{\text{in}}(0, k_{m_0} + 1)}{2\,\Delta r\,u_{\text{in}}(0, k_{m_0})}
   $$

   printing `Pole r2 = <m0 * dr> fm | dlog mismatch = <(dlog_out - dlog_in).real()> fm^-1`.
4. **Amplitude matching:** for each angle with `m >= 2`, rescales `u_in` by `scale = u(j, m) / u_in(j, km)` and overwrites `u(j, i)` for `i` in `[m + 1, idx_far]`.
5. **Outward continuation:** seeds `numerov()` from `u.col(idx_far - 1)` and `u.col(idx_far)` and fills `u.rightCols(steps - (idx_far - 1))`.

---

## Normalization & Wavefunction Reconstruction

`compute_3d_norm()` integrates over $r \in [0, r_{\text{norm}}]$ (`r_norm = 15.0` fm) with the composite trapezoidal rule in both $r$ and $\theta$:

$$
N = \pi \int_0^{2\pi} |\sin\theta| \left(\int_0^{r_{\text{norm}}} |u(r, \theta)|^2\,dr\right) d\theta, \qquad u \leftarrow \frac{u}{\sqrt{N}}
$$

`to_wavefunction()` computes $\psi(r, \theta) = u(r, \theta) / r$ for $r > 0$, and at $r = 0$:

$$
\psi(0, \theta) = \begin{cases} \dfrac{u(\Delta r, \theta)}{\Delta r}, & l = 0 \\[6pt] 0, & l \ne 0 \end{cases}
$$

---

## Half-Life Calculation (`compute_half_life()`)

Integrates over $\theta \in [0, \pi]$ (breaks when `th > M_PI + 1e-12`):

1. Finds inner turning point `i2` via `find_inner_turning_point()` and outer turning point `i3` where $V(r, \theta) - E$ crosses from `>= 0.0` to `< 0.0`.
2. Evaluates the WKB Gamow integral (trapezoidal rule over `diff > 0.0`):

   $$
   G(\theta) = \int_{r_2(\theta)}^{r_3(\theta)} \sqrt{\text{con}\cdot\left(V(r, \theta) - E\right)}\,dr, \qquad P(\theta) = \exp\!\left(-2\,G(\theta)\right)
   $$
3. Uses $c = 2.99792458 \times 10^{23}\text{ fm/s}$:

   $$
   v_{\text{out}} = c\sqrt{\frac{2E}{\mu}}, \qquad f(\theta) = \frac{v_{\text{out}}}{2\,r_2(\theta)}, \qquad \lambda(\theta) = f(\theta)\,P(\theta)
   $$
4. Averages with $\sin\theta\,d\theta$ weighting (trapezoidal endpoint factor `0.5` at $\theta = 0$ and $\theta = \pi$) and scales by $S_\alpha$:

   $$
   \lambda_{\text{avg}} = S_\alpha\,\frac{\int_0^\pi \lambda(\theta)\sin\theta\,d\theta}{\int_0^\pi \sin\theta\,d\theta}, \qquad T_{1/2} = \frac{\ln 2}{\lambda_{\text{avg}}}
   $$

Returns `-1.0` if `weight_total <= 0.0 || lambda_total <= 0.0`. Printed in seconds and years (`365.25 * 24.0 * 3600.0` s/yr).

---

## CLI Usage

```bash
qtie {well depth} {alpha energy} {quantum number} {3d plot (Y/N)} {|psi|^2 plot (Y/N)} {plot range} {Preformation factor}
```

| Arg | Parsed into | Default | Notes |
| :---: | :---: | :---: | :--- |
| `argv[1]` | `Vtot.v0` | required | Woods–Saxon depth (`strtod`) |
| `argv[2]` | `e_re` | required | Real energy part $\operatorname{Re}(E)$ (`strtod`); $\operatorname{Im}(E) = 0$ |
| `argv[3]` | `Vtot.l` | required | Orbital quantum number (`strtod` assigned to `int`) |
| `argv[4]` | `d3` | required | `"Y"` enables `plot_wave3d()` |
| `argv[5]` | `modpsi` | required | `"Y"` enables `plot_z_rho()` |
| `argv[6]` | `r_plot` | `180.0` | Optional plot radius in fm (`if (argc > 6)`) |
| `argv[7]` | `Vtot.S_alpha` | `1.0` | Optional preformation factor (`if (argc > 7)`) |

If `argc < 6`, prints the usage message and returns `-1`.

---

## Plotting (`plotter.h` / `plotter.cpp`)

Both functions write a complete Gnuplot script (inline datablock + commands) to a temporary file created via `mkstemp` in `$TMPDIR` (or `/tmp`) with pattern `qtie_gp_XXXXXX`, flush and close it, execute `gnuplot <script>` via `fork()` + `execlp()` + `waitpid()`, and remove the temp file on exit via `~TempScript()`.

* **`plot_wave3d(psi, dr, dtheta, E_MeV, limit, step)`**
  * Caps grid density with `min_step = limit / 30.0` (`if (step <= 0.0 || step < min_step) step = min_step;`).
  * `main()` calls it with `limit = r_plot` and `step = 2.0`.
  * Cuts away the front octant (`x > 0.0 && y < 0.0 && z > 0.0`).
  * Plots linear $|\psi(x, y, z)|^2$ (`$wave3d << EOD`) using `set terminal x11 size 1000,800 enhanced font 'Sans,11'`, `set view equal xyz`, `set palette rgbformulae 33,13,10`, `set xyplane at 0`, `splot $wave3d using 1:2:3:4 with points pt 7 ps 0.85 palette notitle`, and `pause mouse close`.
* **`plot_z_rho(psi, theta, dr, E_MeV, r_max, use_log)`**
  * `main()` calls it with `r_max = r_plot` and `use_log = true`.
  * Uses `r_stride = max(1, idx_max / 150)` and `a_stride = 2`, explicitly closing the $0 / 2\pi$ seam if `(angles - 1) % a_stride != 0`.
  * Clamps log values with `log_floor = (psi2_max > 0.0) ? std::max(psi2_max * 1e-50, 1e-300) : 1e-300`.
  * Plots `$zrho << EOD` using `set terminal x11 size 1000,800 enhanced font 'Sans,11'`, `set view equal xy`, `set pm3d at s`, `set palette rgbformulae 33,13,10`, `splot $zrho using 1:2:3 with pm3d notitle`, and `pause mouse close`.

---

## License

Copyright (C) 2026 Kacper Śmieżewski, Stanisław Pokora, Karol Pluto Prądzyński.\
Licensed under the **GNU Affero General Public License v3.0 or later** (`AGPL-3.0-or-later`). See <https://www.gnu.org/licenses/>.

# Certified Analytical Theory, Literature Audit, and 3D Lattice-Gas Test of CNT Contact-Angle Scaling on Chemically Active Surfaces (`PC-2222`)

## Scope and Relationship to Earlier Work

This submission is a **partial result** toward Physics Commons problem **PC-2222** (*Validity of classical nucleation theory contact-angle scaling on chemically active surfaces*). It **explicitly builds on** (and does **not** repeat) accepted community submission `#3769` (Yu & Qian, Dec 2026), which established: (i) the sharp continuum disk-radius failure criterion ($b^2 \le 59/75$ for neutral background and contrast $4/5$) under zero line tension and zero elastic strain, (ii) a dense-cell nonperiodic homogenization bound (`0.49366 < F < 0.50054`), and (iii) geometric-proxy and asphericity reanalysis of hydroxylated kaolinite (001) (`arXiv:1611.06266`). Earlier continuum precedents are Valencia & Lipowsky (*Langmuir* **20**, 1986–1996, 2004, `10.1021/la0354741`) and Caffarelli & Mellet (*Contemp. Math.* **446**, 175–201, 2007, `10.1090/conm/446/08631`).

Here we resolve the **five physical mechanisms excluded by `#3769`** and test CNT directly with an **independently measured thermodynamic Young contact angle** and **reversible Umbrella Sampling barriers** (no FFS equal-prefactor assumption):

1. **Theorem 1:** Exact line-tension generalized CNT ($\tau \ne 0$), modified Young equation, fold vs zero-barrier breakdown, finite-drop measurement bias, and audit of edge-pinned line tension (`arXiv:2506.16978`).
2. **Theorem 2:** Exact anisotropic Wulff–Winterbottom faceted-nucleus theory for ice $I_h$ (basal, primary prismatic `pI`, secondary prismatic `pII`) and facet-orientation switching with Espinosa, Vega & Sanz (2016) TIP4P/Ice tensions.
3. **Theorem 3:** Active-site extreme-value crossover vs Cassie–Baxter, convexity/inflection theorem, nonzero-line-tension generalization of the circular-patch criterion (`b^2_crit(tau)`), and continuous barrier-distribution saddle point.
4. **Theorem 4:** Coherent lattice-mismatch strain amplification, exponentially decaying interfacial strain, and `J-CNT` inversion circularity sensitivity (`arXiv:2611.15806v1`, Nov 2026).
5. **Theorem 5:** Fully fluctuating 3D simple-cubic Ising lattice-gas Monte Carlo test (`src/ising_cnt.cpp`) at $k_B T / J = 3.0$, $H / J = 0.28$ (with `0.38` retained only for the supplementary checkerboard check), comparing reversible Umbrella Sampling barriers against independently measured thermodynamic Young angles and uniform-wall / line-tension-corrected baselines on uniform, checkerboard, periodic active-site array, and single strong localized active-site walls (plus 6-neighbor vs 18-neighbor order-parameter sensitivity and finite-size checks).
6. **Dynamic primary-source printed-PDF audit** (`scripts/audit_literature.py`, `data/audit_report.json`): 10 calculation-verified checks (zero hardcoded booleans) visually verified against rendered PDF page images, including both card sources (`arXiv:1611.06456`, `arXiv:2510.01420v1`), `arXiv:2611.15806v1`, `arXiv:2506.16978v1`, and `arXiv:1001.3336v1`.

Whether full atomistic TIP4P/Ice (or experimental) ice nucleation on realistic hydroxylated/ionic surfaces (such as kaolinite or K-feldspar with flexible hydrogen-bonding groups) obeys contact-angle scaling under a matched independent contact angle remains **open**.

---

## Theorem 1 — Line-Tension Generalized CNT, Fold vs Zero-Barrier Breakdown, and Finite-Drop Bias

**Setup.** Consider a spherical cap of curvature radius $R$ and contact angle $\theta$ ($c = \cos\theta$, $s = \sqrt{1-c^2}$) on a flat substrate with macroscopic Young angle $\theta_\infty$ ($c_\infty = \cos\theta_\infty = (\gamma_{sv} - \gamma_{si})/\gamma_{iw}$) and constant triple-line tension $\tau$. Normalize length by $R^*_{\mathrm{hom}} = 2\gamma_{iw}/|\Delta\mu_v|$ and energy by $\Delta G^*_{\mathrm{hom}} = \frac{4\pi}{3}\gamma_{iw}(R^*_{\mathrm{hom}})^2$, defining $\tilde{R} = R/R^*_{\mathrm{hom}}$ and $\tilde{\tau} = \tau/(\gamma_{iw} R^*_{\mathrm{hom}}) = \tau|\Delta\mu_v|/(2\gamma_{iw}^2)$. With $f(c) = \frac{1}{4}(2+c)(1-c)^2$, the dimensionless grand potential is:

$$\Phi(\tilde{R}, c; c_\infty, \tilde{\tau}) = -2\tilde{R}^3 f(c) + \frac{3}{2}\tilde{R}^2(1-c) - \frac{3}{4}\tilde{R}^2(1-c^2)c_\infty + \frac{3}{2}\tilde{\tau}\tilde{R}\sqrt{1-c^2}.$$

**Exact results (verified symbolically in `SymPy 1.14.0` and to 80 dps in `python-flint 0.9.0` Arb; `scripts/prove_theorem_1.py`, `data/results_t1.json`):**

1. **Classical limit:** $\Phi(\tilde{R}, c_\infty; c_\infty, 0) = (-2\tilde{R}^3 + 3\tilde{R}^2)f(c_\infty)$ identically (SymPy residual `0`).
2. **Fixed-volume modified Young equation:** Holding $\tilde{V} = \tilde{R}^3 f(c)$ fixed, $\partial\Phi/\partial c|_{\tilde{V}} = 0$ yields identically
   $$\tilde{\tau} = \tilde{R}\sqrt{1-c^2}\,(c_\infty - c),$$
   equivalent to $\cos\theta = \cos\theta_\infty - \tau/(\gamma_{iw} r)$ with base radius $r = R\sin\theta$. (Note: $\partial\Phi/\partial c|_{\tilde{R}}$ gives a distinct expression off-saddle, coinciding with the modified Young equation at $\tilde{R} = 1$.)
3. **Exact invariance of the critical radius:** Substituting $\tilde{\tau} = \tilde{R}s(c_\infty - c)$ into $\partial\Phi/\partial\tilde{R} = 0$ yields $-6\tilde{R}(\tilde{R}-1)f(c) = 0$, proving $\tilde{R}^* \equiv 1$ identically for all $(c_\infty, \tilde{\tau})$ on the partial-wetting cap branch.
4. **Exact parametric barrier ratio and Envelope Theorem:** Along $\tilde{R}^* = 1$,
   $$f_{\mathrm{LT}}(c; c_\infty) = f(c) + \frac{3}{4}(1-c^2)(c_\infty - c), \qquad \frac{df_{\mathrm{LT}}}{d\tilde{\tau}} = \frac{3}{2}\sin\theta^* \;\text{ (exact everywhere)},$$
   with curvature $\left.\frac{d^2 f_{\mathrm{LT}}}{d\tilde{\tau}^2}\right|_{\tilde{\tau}=0} = +\frac{3}{2}\frac{c_\infty}{1-c_\infty^2}$.
5. **Fold vs zero-barrier breakdown ($\tau < 0$):** Setting $d\tilde{\tau}/dc = 0$ yields the fold locus $c_{\mathrm{fold}} = (c_\infty + \sqrt{c_\infty^2 + 8})/4$, whereas $f_{\mathrm{LT}} = 0$ occurs along $4c^2 - (3c_\infty - 4)c - (2 + 3c_\infty) = 0$. At $\theta_\infty = 90^\circ$ ($c_\infty = 0$), the barrier **hits zero first** at $c_0 = (\sqrt{3}-1)/2 = 0.366025$ ($\theta_0 = 68.529^\circ$, $\tilde{\tau}_{\mathrm{zero}} = -0.340625019317$, Arb residual `< 2.3e-80`), **before** the fold bifurcation at $c_{\mathrm{fold}} = 1/\sqrt{2}$ ($\theta = 45^\circ$, $\tilde{\tau}_{\mathrm{fold}} = -1/2$, $f_{\mathrm{fold}} = -0.207107$).
6. **Finite-drop measurement bias:** If $\theta_{\mathrm{drop}}$ is measured independently on a sessile nanodrop of base radius $r_d = \alpha R^*_{\mathrm{hom}}$, plugging $c_{\mathrm{drop}} = c_\infty - \tilde{\tau}/\alpha$ into classical $f(c_{\mathrm{drop}})$ leaves first-order residual
   $$f_{\mathrm{LT}} - f(c_{\mathrm{drop}}) = \left(\frac{3}{2}\sin\theta_\infty - \frac{3}{4\alpha}\sin^2\theta_\infty\right)\tilde{\tau} + \mathcal{O}(\tilde{\tau}^2),$$
   which vanishes only at the sub-critical cancellation radius $\alpha_{\mathrm{cancel}} = \frac{1}{2}\sin\theta_\infty$ (half the critical cap base radius!).
7. **3D Ising benchmark prediction (Winter, Virnau & Binder 2009):** Using $\gamma_{v\ell}/(k_B T) = 0.434$ and $\tau/(k_B T) = -0.26$ at $\theta_\infty = 90^\circ$, at $R^* = 5$ we have $\tilde{\tau} = -0.119816$ and exact $f_{\mathrm{LT}} = 0.320711$ (`-35.86%` below classical `0.50`; linear approximation `0.320277`).
8. **Edge-pinned line tension (`arXiv:2506.16978v1` Eq. (5)):** At $(\phi_1, \phi_2, \theta) = (0, 30^\circ, 125^\circ)$, exact $\gamma^* = -\cos(\theta+\phi_1)[\cos(\theta+\phi_1+\phi_2)-\cos\theta]/\sin\phi_2 = -0.381693724$, giving $\gamma = -1.3359\times 10^{-9}\,\mathrm{N}$ at $R_c = 50\,\mathrm{nm}$, $\sigma = 0.07\,\mathrm{N/m}$ (matching the paper's approximate `-0.4` and `-1.4e-9 N`).

Independent ISO C++17 cross-check (`src/crosscheck.cpp`): `max_rel_err = 1.110e-16`.

---

## Theorem 2 — Anisotropic Wulff–Winterbottom Faceted-Nucleus Theory for Ice $I_h$

Ice $I_h$ is hexagonal rather than isotropic. Under the Winterbottom construction (Winterbottom 1967, `10.1016/0001-6160(67)90206-4`), the reversible barrier ratio equals the truncated-to-full Wulff volume fraction $f_{\mathrm{WB}} = V_{\mathrm{WB}}/V_{\mathrm{Wulff}}$. With $c = \cos\theta = (\gamma_{sv}-\gamma_{si})/\gamma_{\mathrm{facet}} \in [-1, 1]$ and side-face tension ratio $\rho = \gamma_{pII}/\gamma_{pI}$ (`scripts/prove_theorem_2.py`, `data/results_t2.json`):

1. **Basal $(0001)$ orientation (universal for any uniform prism cross-section):**
   $$f_{\mathrm{WB}}^{\mathrm{basal}}(c) = \frac{1-c}{2}, \qquad f_{\mathrm{WB}}^{\mathrm{basal}}(c) - f_{\mathrm{CNT}}(c) = \frac{1}{4}c(1-c^2).$$
   The exact maximum deviation from spherical-cap CNT is $\frac{1}{6\sqrt{3}} = 0.096225044865$ at $c = \pm 1/\sqrt{3}$ ($\theta = 54.736^\circ$ and $125.264^\circ$).
2. **General 12-sided dodecagonal prism ($\sqrt{3}/2 < \rho < 2/\sqrt{3}$):** Both primary prismatic `(1-100)` (`pI`) and secondary prismatic `(11-20)` (`pII`) faces appear on the equilibrium Wulff prism whenever each tension lies strictly below $\frac{2}{\sqrt{3}}\approx 1.154701$ times the other ($0.866025 < \rho < 1.154701$). Its cross-sectional area is $A_{12}(d_1, d_2) = 6\big[4d_1 d_2 - \sqrt{3}(d_1^2 + d_2^2)\big] = 6 d_1^2 D(\rho)$ with $D(\rho) = 4\rho - \sqrt{3}(1+\rho^2)$ and breakpoints $x_3 = 2 - \sqrt{3}\rho \le x_2 = \sqrt{3}\rho - 1 \le 1$. SymPy verifies the exact globally $C^1$-smooth Winterbottom ratio for $c \in [0, 1]$ (and $f_{12}(-c;\rho) = 1 - f_{12}(c;\rho)$ for $c \in [-1, 0]$):
   $$f_{12}(c;\rho) = \begin{cases} \dfrac{1}{2} - \dfrac{\rho c}{3 D(\rho)}, & 0 \le c \le x_3, \\[6pt] \dfrac{1}{3} + \dfrac{\sqrt{3}(c^2 - 4c + 1)}{18 D(\rho)}, & x_3 \le c \le x_2, \\[6pt] \dfrac{(1-c)\big(4\rho - \sqrt{3}(1+c)\big)}{6 D(\rho)}, & x_2 \le c \le 1. \end{cases}$$
   By exact $30^\circ$ duality, $f_{\mathrm{WB}}^{pI}(c) = f_{12}(c;\,\gamma_{pII}/\gamma_{pI})$ and $f_{\mathrm{WB}}^{pII}(c) = f_{12}(c;\,\gamma_{pI}/\gamma_{pII})$. Notice that the initial slope $-\rho/(3D(\rho)) = -[3(4 - \sqrt{3}(\rho + \rho^{-1}))]^{-1}$ is identically equal for `pI` and `pII`.
3. **Limiting 6-sided regular hexagonal prisms (recovered smoothly at the endpoints $\rho = 2/\sqrt{3}$ and $\rho = \sqrt{3}/2$):**
   - Pure `pI` ($\rho \ge 2/\sqrt{3}$, $C^1$-smooth): $f_{\mathrm{WB}}^{pI,\mathrm{hex6}}(c) = \frac{1}{6}(1-c)(3-c)$ for $c \ge 0$ (and $1 - \frac{1}{6}(1+c)(3+c)$ for $c < 0$), max $|f - f_{\mathrm{CNT}}| = 0.056153749370$ at $c = \pm(2+\sqrt{13})/9 = \pm 0.622839$.
   - Pure `pII` ($\rho \le \sqrt{3}/2$, $C^1$-smooth): $f_{\mathrm{WB}}^{pII,\mathrm{hex6}}(c) = \frac{2}{3}(1-c)^2$ on $[\tfrac{1}{2}, 1]$, $\frac{1}{2}-\frac{2}{3}c$ on $[-\tfrac{1}{2},\tfrac{1}{2}]$, and $1-\frac{2}{3}(1+c)^2$ on $[-1,-\tfrac{1}{2}]$, max $|f - f_{\mathrm{CNT}}| = \frac{1}{54} = 0.018518518519$ at $c = \pm 1/3$.
4. **Application to TIP4P/Ice (Espinosa, Vega & Sanz 2016, `10.1021/acs.jpcc.5b11221`):** Using $\gamma_b = 27.2(8)$, $\gamma_{pI} = 31.6(8)$, $\gamma_{pII} = 30.7(8)$, and $\bar{\gamma} = 29.8(8)\,\mathrm{mJ/m^2}$:
   - **12-sided equilibrium prism (robust across error box):** Because $\gamma_{pII} = 30.7 < \frac{2}{\sqrt{3}}(31.6) = 36.489\,\mathrm{mJ/m^2}$ and $\gamma_{pI} = 31.6 < \frac{2}{\sqrt{3}}(30.7) = 35.449\,\mathrm{mJ/m^2}$ ($0.866025 < \rho = 0.971519 < 1.154701$; full $\pm 0.8\,\mathrm{mJ/m^2}$ uncertainty box gives $\rho \in [0.9228, 1.0227]$), **both `pI` and `pII` faces appear** — the equilibrium Wulff prism has **12 side faces**, not 6.
   - **12-sided barrier deviations from CNT:** Both orientations share zero-$c$ slope `-0.623692`, with breakpoints `(x3, x2) = (0.317280, 0.682720)` for `pI` and `(0.217172, 0.782828)` for `pII`. Exact quadratic roots on segment `[x3, x2]` give:
     - `pI` (`rho = 30.7/31.6`): max $|f_{\mathrm{WB}}^{pI} - f_{\mathrm{CNT}}| = 0.038146555896$ at $c = \pm 0.516671$ ($\theta = 58.891^\circ, 121.109^\circ$).
     - `pII` (`1/rho = 31.6/30.7`): max $|f_{\mathrm{WB}}^{pII} - f_{\mathrm{CNT}}| = 0.047508403240$ at $c = \pm 0.581797$ ($\theta = 54.423^\circ, 125.577^\circ$).
   - **Homogeneous Wulff-to-isotropic-sphere barrier ratio:** Exact $2\gamma_b A_{12}(\gamma_{pI},\gamma_{pII}) / (\frac{4\pi}{3}\bar{\gamma}^3) = \mathbf{1.526677}$ (`gamma_wulff_eff = 34.3135 mJ/m^2`, vs regular 12-gon prism-to-sphere geometric factor `1.535236`; worst-case $\pm 0.8\,\mathrm{mJ/m^2}$ corner range `[1.4064, 1.6536]` at fixed $\bar{\gamma}=29.8$, or `[1.4874, 1.5273]` using self-averaged $\bar{\gamma}$).
   - **Non-selective orientation switching (`pII -> pI -> basal`):** Because all three facets appear on the 12-sided Wulff prism, $c_i = \min(\Delta\gamma/\gamma_i, 1)$ for $i \in \{\mathrm{basal}, pI, pII\}$. Under identical adhesion $\Delta\gamma = \gamma_{sl}-\gamma_{si}$:

| $\Delta\gamma$ ($\mathrm{mJ/m^2}$) | $f_{\mathrm{WB}}^{\mathrm{basal}}$ | $f_{\mathrm{WB}}^{pI}$ | $f_{\mathrm{WB}}^{pII}$ | Lowest barrier |
| :---: | :---: | :---: | :---: | :---: |
| `0` | `0.500000` | `0.500000` | `0.500000` | tie |
| `5` | `0.408088` | `0.401315` | **`0.398422`** | **`pII`** |
| `10` | `0.316176` | `0.302629` | **`0.298905`** | **`pII`** |
| `15` | `0.224265` | `0.208535` | **`0.208151`** | **`pII`** |
| `20` | `0.132353` | **`0.123721`** | `0.126677` | **`pI`** |
| `25` | **`0.040441`** | `0.052543` | `0.054830` | **`basal`** |

     Because both `pI` and `pII` share slope `-0.623692` at $c=0$ while $\gamma_{pII} < \gamma_{pI}$, **`pII` wins at weak/moderate wetting** up to $\Delta\gamma = 15.5750\,\mathrm{mJ/m^2}$; `pII` then enters its curved shoulder earlier (`x3 = 0.2172` vs `0.3173`), so **`pI` wins at intermediate wetting** ($15.5750 < \Delta\gamma < 22.8108\,\mathrm{mJ/m^2}$), and **`basal` wins only at strong wetting** ($\Delta\gamma > 22.8108\,\mathrm{mJ/m^2}$). At $\Delta\gamma = 15\,\mathrm{mJ/m^2}$, basal needs selectivity ratio $\eta^* = \mathbf{1.058438}$ to tie the winning `pII` facet (and `1.057045` to tie `pI`).
5. **Coupled basal active-site deficit:** A localized active site completely covered by a basal prism footprint (for any uniform prism cross-section) shifts the barrier by $-\frac{1}{2} a_{\mathrm{site}} \Delta c_{\mathrm{site}}$ while leaving $\tilde{R}^* = 1$ unchanged.

Independent ISO C++17 cross-check: `max_rel_err = 2.098e-16`.

---

## Theorem 3 — Active-Site Extreme-Value Crossover, Line-Tension Circular Patch, and Barrier Disorder

(`scripts/prove_theorem_3.py`, `data/results_t3.json`)

1. **Exact convexity/inflection theorem:** $f'(c) = -\frac{3}{4}(1-c^2) \le 0$ and $f''(c) = \frac{3}{2}c$. The inflection point sits exactly at $\theta = 90^\circ$ ($c = 0$): for hydrophilic surfaces ($\theta < 90^\circ$), $f$ is strictly convex ($f(\mathbb{E}[c]) \le \mathbb{E}[f(c)]$); for hydrophobic surfaces ($\theta > 90^\circ$), $f$ is strictly concave ($f(\mathbb{E}[c]) \ge \mathbb{E}[f(c)]$).
2. **Nonzero-line-tension generalization of circular active patch (`Valencia & Lipowsky 2004`; `#3769`):** For a disk of radius $r_p = b R^*_{\mathrm{hom}}$ with site $c_s > c_0$ and uniform line tension $\tilde{\tau}$, the pinned-edge branch ($r = b R^*_{\mathrm{hom}}$) preserves $\tilde{R}^* = 1$ identically (since $\tau L$ is constant along the pinned branch, adding $+\frac{3}{2}\tilde{\tau} b$). The outer-vs-inner crossover satisfies
   $$b^2_{\mathrm{crit}}(\tilde{\tau}) = \frac{4}{3(c_s - c_0)}\big[f_{\mathrm{LT}}(c^*(c_0,\tilde{\tau}); c_0) - f_{\mathrm{LT}}(c^*(c_s,\tilde{\tau}); c_s)\big],$$
   recovering exact `59/75 = 0.786667` at $(c_0, c_s, \tilde{\tau}) = (0, 4/5, 0)$, with exact linear sensitivity $\left.\frac{db^2_{\mathrm{crit}}}{d\tilde{\tau}}\right|_0 = \frac{2(\sin\theta_0 - \sin\theta_s)}{c_s - c_0}$ (`+1.0` at $(0, 4/5)$). Negative line tension shrinks $b^2_{\mathrm{crit}}$ (`0.765441` at $\tilde{\tau}=-0.02$; inner patch crosses its fold bifurcation at $\tilde{\tau}_{\mathrm{fold}}(0.8) = -0.0479$ before $\tilde{\tau} = -0.06$), while positive line tension enlarges it (`0.805637` at $\tilde{\tau}=+0.02$).
3. **Two-state extreme-value crossover vs Cassie–Baxter:** For rare active sites of area fraction $\phi$ ($f_s < f_0$, $A_s = A_0$), the active sites dominate over the background when $B \equiv \beta\Delta G^*_{\mathrm{hom}} > B_{\mathrm{cross}} = \frac{\ln[(1-\phi)A_0/(\phi A_s)]}{f_0 - f_s}$. At $(c_0, c_s) = (0, 0.8)$ and $\phi = 10^{-4}$ ($\theta_{\mathrm{CB}} = 89.995^\circ$), $B_{\mathrm{cross}} = 19.513\,k_B T$; at $B = 40\,k_B T$, the true total rate exceeds Cassie–Baxter by **`+4.198` orders of magnitude** (`log10(R_tot/R_CB) = 4.198464`), shifting the apparent prefactor by $\ln\phi$.
4. **Continuous Gaussian active-site barrier disorder:** Completing the square in SymPy proves $f_{\mathrm{eff}}(B) = -\frac{1}{B}\ln\langle e^{-Bf}\rangle = \mu_f - \frac{1}{2}B\sigma_f^2$, whereas the most probable active site sits at $f^* = \mu_f - B\sigma_f^2$ (twice the shift), producing intrinsic supercooling dependence ($B \propto \Delta T^{-2}$).

Independent ISO C++17 cross-check: `max_rel_err = 4.774e-15`.

---

## Theorem 4 — Coherent Lattice-Mismatch Strain and `J-CNT` Inversion Circularity

(`scripts/prove_theorem_4.py`, `data/results_t4.json`)

1. **Uniform coherent strain (Turnbull–Vonnegut / Fletcher):** With elastic strain energy density fraction $\sigma_{\mathrm{el}} = e_{\mathrm{el}}/|\Delta\mu_v| = \frac{1}{2}M\varepsilon^2/|\Delta\mu_v|$, exact optimization gives $\tilde{R}^* = (1-\sigma_{\mathrm{el}})^{-1}$ and
   $$f_{\mathrm{strain}}(c, \sigma_{\mathrm{el}}) = \frac{f(c)}{(1-\sigma_{\mathrm{el}})^2}.$$
   Absorbing strain into an apparent contact angle gives positive bias $\left.\frac{d\theta_{\mathrm{app}}}{d\sigma_{\mathrm{el}}}\right|_0 = \frac{2(2+c)(1-c)}{3(1+c)\sqrt{1-c^2}}$. At $\theta_{\mathrm{Young}} = 40^\circ$ and $\sigma_{\mathrm{el}} = 0.20$, $f_{\mathrm{strain}} = 0.059141$ (`1.5625x` amplification), yielding $\theta_{\mathrm{app}} = 45.232^\circ$ (`+5.232°` bias); at $\sigma_{\mathrm{el}} = 0.50$, $f$ quadruples to `0.151400` ($\theta_{\mathrm{app}} = 59.425^\circ$, `+19.425°` bias).
2. **Exponentially decaying interfacial strain ($e_{\mathrm{el}}(z) = e_0 e^{-z/\lambda}$, $u = R/\lambda$):** Exact spherical-cap integral gives attenuation $g(u, c)$ with $\lim_{u\to 0^+} g(u, c) = 1$ and large-$u$ asymptote $g(u, c) \sim \frac{3(1+c)}{u(2+c)(1-c)}$ (at $\theta = 40^\circ, u = 2$: $g = 0.857945$, matching C++17 Simpson quadrature `0.8579450480719839` to `4.44e-16`).
3. **`J-CNT` inversion circularity sensitivity (`arXiv:2611.15806v1` Table II):** When $\theta$ is inverted from $f(\theta) = \Delta G^*_{\mathrm{het}}/\Delta G^*_{\mathrm{hom}}$ rather than measured independently,
   $$\frac{\partial\theta}{\partial\ln A_{\mathrm{het}}} = \frac{4}{3\,(\Delta G^*_{\mathrm{hom}}/k_B T)\,\sin^3\theta}.$$
   Across all 6 rows of `arXiv:2611.15806v1` Table II (`TIP4P/Ice` $\delta=4,5,6\%$ and `mW` $\delta=5,7,8\%$), this gives `0.612–1.246 deg` per unit $\ln A_{\mathrm{het}}$ (`±10x` prefactor shift moves $\theta$ by only `1.4–2.9°`, e.g., `TIP4P/Ice δ=4`: `33.66°–37.55°` around inverted `35.75°` vs published `36°`).

Independent ISO C++17 cross-check: `max_rel_err = 4.441e-16`.

---

## Theorem 5 — 3D Simple-Cubic Ising Lattice-Gas Monte Carlo Test

We test CNT contact-angle scaling directly in a fully fluctuating 3D simple-cubic Ising lattice gas (`src/ising_cnt.cpp`, zero-dependency ISO C++17 `-std=c++17 -O3 -Wall -Wextra -Werror`) at $k_B T / J = 3.0$ ($T/T_c \approx 0.665$, above roughening $T_R/J \approx 2.45$, exact Hasenbusch–Pinn $\gamma_{v\ell}/(k_B T) = 0.434$, $\gamma_{v\ell}/J = 1.302$), with **zero FFS equal-prefactor assumption** and **zero barrier-fit circularity** (`scripts/analyze_ising.py`, `scripts/build_results_t5.py`, `data/results_t5.json`; Slurm CPU jobs `64139652`, `64139654`, `64139874`, `64140316`, `64140317`, `64140318`, all `RC=0`).

1. **Exact `2x2x2` validation (`--mode selftest`):** Over all $2^8 = 256$ states and $2{,}048$ transitions, `max_dE_err = 4.885e-15`, `op_mismatch_count = 0` across `3.2M` incremental flips, and `3M`-sweep MC matches exact enumeration: `m = 0.375832` (`0.377807`), `m0 = 0.503710` (`0.506099`), `mD = 0.247953` (`0.249516`), `max_p_err = 0.001324`, `max_win_err = 0.001574` (`pass: true`).
2. **Independent thermodynamic Young contact angle ($H = 0$, zero barrier fit):** Bulk coexistence magnetization $m_{\mathrm{coex}}(L=32) = 0.94591 \pm 0.00003$. Integrating $\cos\theta_{\mathrm{Young}}(H_1) = \frac{1}{\gamma_{v\ell}/J}\int_0^{H_1/J} [m_{1,+}(H_1') - m_{1,-}(H_1')]\,d(H_1'/J)$ on `L=32, D=28` (and finite-size check `L=24, D=20`, agreeing within `<= 0.04°` for $H_1/J \le 0.50$) reproduces Winter, Virnau & Binder (2009) Fig. 4a within `<= 0.06°`:

| $H_1/J$ | $\theta_{L=32}$ (deg) | $\theta_{L=24}$ (deg) | WVB 2009 Fig. 4a (deg) | Diff (deg) |
| :---: | :---: | :---: | :---: | :---: |
| `0.00` | `90.000` | `90.000` | `90.0` | `0.000` |
| `0.10` | `82.348 ± 0.0012` | `82.351` | `82.3` | `+0.048` |
| `0.20` | `74.585 ± 0.0020` | `74.593` | `74.6` | `-0.015` |
| `0.30` | `66.580 ± 0.0028` | `66.598` | `66.6` | `-0.020` |
| `0.40` | `58.181 ± 0.0038` | `58.210` | `58.2` | `-0.019` |
| `0.50` | `49.155 ± 0.0057` | `49.195` | `49.1` | `+0.055` |

   Critical wetting completes near $H_1/J \approx 0.90$ ($\cos\theta = 1.0023$). On the symmetric 50/50 `1x1` checkerboard (`H = -0.4/+0.4`), `Z2` + shift symmetry is verified numerically: $m_{1,+} + m_{1,-} = +0.000897 \pm 0.000834$ ($\theta_{\mathrm{Young}} \equiv 90.0^\circ$). Crucially, on the periodic `2x2` active-site array (`arr24`, $\phi = 4/144 = 0.02778$, $H_s/J = 2.0$), exact site-integrated thermodynamic integration yields $\cos\theta_{\mathrm{Young,exact}} = 0.06695$ ($\theta = 86.161^\circ$, $f = 0.4499$) — **`2.410x`** larger than capped Cassie–Baxter $\cos\theta_{\mathrm{CB}} = 0.02778$ ($f_{\mathrm{CB}} = 0.4792$), because the localized `2x2` site does not nucleate a macroscopic wetting film in vapor (`m_{s,-} = -0.2400` at $H_s/J = 2.0$).
3. **Homogeneous benchmark, uniform walls, fine vs coarse checkerboard, and convergence ($H/J = 0.28$):** Overlapping hard-window Umbrella Sampling stitched by exact vectorized 1D WHAM/MLE (`8` independent blocks for SE):
   - **Homogeneous `hom28` ($24^3$):** $n^* = 485$ (exact CNT `484.17`, `+0.17%`), $\beta F(n^*) = 47.858 \pm 0.224$, and $\beta[F(n^*)-F(1)] = 43.804$ vs exact CNT **`43.933`** (**`-0.293%`**!).
   - **Uniform neutral wall `u00_28` ($\theta = 90.0^\circ$):** $\beta F(n^*) = 20.103 \pm 0.101$ ($n^* = 256$, $R_{\mathrm{abs}} = 0.4200 \pm 0.0029$, i.e. **`-15.99% ± 0.58%` below CNT `0.5000`**, neutral-wall offset $f_{\mathrm{CNT}}(90^\circ)/R_{u00} = \mathbf{1.1903 \pm 0.0081}$; $R_{\mathrm{sub1}} = 0.3763$, offset `1.3287 ± 0.0106`, implied $\tau_{\mathrm{eff}}/k_B T = -0.1759$). Converged under **finite-size check** `u00L32_28` (`L=32`: `20.240 ± 0.243`, `+0.14 k_B T`) and **two-definition cluster connectivity check** `u00n18_28` (`18`-neighbor vs `6`-neighbor: `20.193 ± 0.216`, `+0.09 k_B T`, directly addressing the `PC-2219` order-parameter caveat).
   - **Uniform hydrophilic wall `u02_28` ($\theta = 74.585^\circ$, $f_{\mathrm{CNT}} = 0.3053$):** $\beta F(n^*) = 11.464 \pm 0.107$ ($n^* = 150$, $R_{\mathrm{abs}} = 0.2395 \pm 0.0025$, i.e. **`-21.55% ± 0.82%` below CNT `0.3053`**, offset $f_{\mathrm{CNT}}/R_{u02} = 1.2747 \pm 0.0133$; $R_{\mathrm{sub1}} = 0.1787$, implied $\tau_{\mathrm{eff}}/k_B T = -0.1868$, consistent with the negative line-tension mechanism of Theorem 1).
   - **Fine vs coarse checkerboard (exact $\theta_{\mathrm{Young}} \equiv 90.0^\circ$, free of uniform-wall offset):** `cb1_28` (`1x1`) matches uniform `u00_28` (`20.042 ± 0.158`, `-0.06 k_B T`, confirming fine-scale homogenization), whereas `cb4_28` (`4x4`) drops by **`-1.031 ± 0.216 k_B T` (`4.8 sigma`, `-5.1%`)** to `19.011 ± 0.146`, with `+0.4`-patch occupancy `site_frac = 0.580` vs `0.514` on `cb1_28`. (Consistent with the completed `H/J = 0.38` check: `cb1 = 10.404 ± 0.082` vs `cb4 = 9.794 ± 0.185`, `site_frac = 0.619` vs `0.518`. Note: `H/J = 0.38` is past the wetting spinodal for uniform $H_1/J \ge 0.2$, motivating our main `H/J = 0.28` study.)
   - **Periodic active-site array (`arr24_28`, $\phi = 1/36$, $H_s/J = 2.0$):** $\beta F(n^*) = 16.955 \pm 0.096$ ($n^* = 233$, $R_{\mathrm{abs}} = 0.3543 \pm 0.0026$). Directly against un-capped exact TI Young-angle CNT ($f = 0.4499$), this sits `-21.25% ± 0.58%` lower (and `-26.1%` below capped $f_{\mathrm{CB}} = 0.4792$). **Crucially, most of that `21%` shortfall is already present on uniform walls** (`-15.99%` at `90.0°`, `-21.55%` at `74.585°`) due to finite-size / negative line tension: linearly interpolating the uniform-wall ratio $\beta F^*/f_{\mathrm{CNT}}$ in $\cos\theta$ to $\theta_{\mathrm{Young,exact}} = 86.161^\circ$ gives baseline `17.786 ± 0.078 k_B T`, leaving an **excess chemical-activity shortfall of `-0.831 ± 0.124 k_B T` (`-4.67% ± 0.70%`, `6.7 sigma`)** (note: `dG_hom` cancels; interpolating in $\theta$ gives `-4.69%`, direct linear interpolation of $\beta F^*(\cos\theta)$ gives `17.927 k_B T` / `-5.42%`). Against Theorem 1 line-tension-corrected CNT $f_{\mathrm{LT}}(\cos\theta_{\mathrm{exact}};\tau_{\mathrm{avg}})$, the excess shortfall is **`-6.13%` (`-0.868 k_B T`)** using `F_1`-subtracted $\tau_{\mathrm{avg}}/k_B T = -0.1814$ (`f_LT = 0.3232` vs `R_sub1 = 0.3033`), **`-5.80%` (`-1.044 k_B T`)** using absolute $\tau_{\mathrm{avg}}/k_B T = -0.1054$, or **`-4.32%` (`-0.765 k_B T`)** using `u00_28`'s $\tau_{\mathrm{abs}}/k_B T = -0.1137$ — all consistent with the `-1.031 k_B T` (`-5.1%`) coarse-checkerboard drop. Smaller box `arr12_28` (`16.557 ± 0.149`, $n^* = 160$) is explicitly flagged for periodic-image bridging above $n \approx 160$.
4. **Single strong localized active sites on neutral $24\times 24$ wall ($H/J = 0.28$, `op_mode = 2`, exact basin-to-peak $\beta\Delta G^*_{\mathrm{basin}}$):** Global 345-window `acc_rate` audit flagged one steric-neighbor-blocking event in `sp2h4_28_w0` (`seed=24000`, `acc=0.0665`), cleanly rerun as `seed=24007` (`acc=0.0834`, stationary `b0..b7`). Every site anchors `90.8–102.8%` of the expected pinned footprint fraction. Below we report **both** raw Cassie–Baxter factors and the **excess factors after dividing out the `1.1903 ± 0.0081×` neutral-wall offset** ($f_{\mathrm{CNT}}(90^\circ)/R_{u00,\mathrm{abs}}$, where $\Delta G^*_{\mathrm{hom}}$ cancels identically):

| Case | Active area $\phi$ | $n_{\mathrm{pre}}$ / $n^*$ | $\beta\Delta G^*_{\mathrm{basin}}$ | $\beta\Delta G^*_{\mathrm{wall}}(L=24)$ | vs `u00_28` | Raw $f_{\mathrm{CB,wall}}/R$ (excess vs `u00`) | Raw $f_{\mathrm{CB,fp}}/R$ (excess vs `u00`) | `site_frac` (obs / pinned) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sp1h2_28` (`1x1, H_s=2`) | `0.17%` | `0 / 233` | `14.815 ± 0.135` | `21.171` | `+1.069` (bg wins) | `1.611x` (`1.353 ± 0.014x`) | `1.585x` (`1.331 ± 0.014x`) | `0.0128 / 0.0125` |
| `sp2h2_28` (`2x2, H_s=2`) | `0.69%` | `0 / 214` | `12.669 ± 0.178` | `19.025` | `-1.077` | `1.869x` (`1.570 ± 0.023x`) | `1.734x` (`1.456 ± 0.022x`) | `0.0531 / 0.0548` |
| `sp2h4_28` (`2x2, H_s=4`) | `0.69%` | `7 / 214` | `11.404 ± 0.242` | `17.760` | `-2.342` | `2.076x` (`1.744 ± 0.038x`) | `1.936x` (`1.626 ± 0.035x`) | `0.0527 / 0.0517` |
| `sp3h1_28` (`3x3, H_s=1`) | `1.56%` | `0 / 197` | `11.414 ± 0.138` | `17.770` | `-2.332` | `2.047x` (`1.720 ± 0.022x`) | `1.695x` (`1.424 ± 0.019x`) | `0.1166 / 0.1284` |
| `sp3h2_28` (`3x3, H_s=2`) | `1.56%` | `13 / 196` | **`9.306 ± 0.149`** | **`15.662`** | **`-4.441`** (`85x`!) | **`2.511x`** (**`2.110 ± 0.035x`**) | **`2.070x`** (**`1.739 ± 0.029x`**) | `0.1297 / 0.1307` |

   Three quantitative conclusions follow directly: (i) **extreme-value crossover** — on $L=24$, a single `1x1` site (`+1.069 ± 0.168` vs `u00_28`) loses to the 575 background sites while `2x2` and `3x3` sites dominate the total wall rate (up to **`85x`** enhancement for just `1.56%` active area; full-`L=24` raw CB factor `1.492x` = `1.190x × 1.254 ± 0.013x` vs `u00_28`); (ii) **failure even after removing the `1.190x` neutral-wall offset** — `sp3h2_28` sits **`2.110 ± 0.035x`** below `u00_28`-scaled wall Cassie–Baxter (`2.039x` even without subtracting `F_basin = 0.321 k_B T`) and **`1.739 ± 0.029x`** below `u00_28`-scaled local-footprint Cassie–Baxter; similarly `sp2h2_28` sits **`1.540 ± 0.023x`** (`-6.847 ± 0.201 k_B T`) below the uniform-wall interpolated exact TI Young-angle baseline `19.516 ± 0.092 k_B T` (`1.562x` below abs LT-CNT `19.785 k_B T`; raw `1.841x` vs un-corrected `f_Young = 0.4874`); and (iii) **non-saturation past uniform complete wetting** (offset-free matched-area comparison) — doubling $H_s$ from `2.0 J` (`2.35x` $H_{1,w}$) to `4.0 J` on the `2x2` site still lowers $\beta\Delta G^*_{\mathrm{basin}}$ by **`1.265 ± 0.300 k_B T`** (`4.2 sigma`).

---

## Dynamic Primary-Source Printed-PDF Audit

(`scripts/audit_literature.py`, `data/audit_report.json`; zero hardcoded `verified`/`confirmed` booleans; `10` calculation-verified checks, `8` programmatically flagged, `17` manual-reading-only entries; key table pages rendered to PNG via Ghostscript and visually inspected):

- **`AUD-01` (flagged) — `arXiv:2510.01420v1` Table IV:** Checkerboard $\log_{10} R_{\mathrm{het}}$ rises non-monotonically from `-9.6795 ± 0.0554` (`T* = 0.511`) to `-9.4458 ± 0.0648` (`T* = 0.512`): jump `+0.2337` dec (`+5.37 SE` under 95% CI interpretation).
- **`AUD-02` (flagged) — `arXiv:2510.01420v1` Tables V & VI:** WLS refit of Table V in $\log_{10}$ units gives `A = 4.9900`, `C = -0.167759` vs printed `A = 5.136`, `C = -0.1708` (`1.78%` diff; OLS gives `A = 5.0453`, `C = -0.168369`, confirming Table VI reports $\log_{10}$ parameters despite Eqs. (14)–(15) writing $\ln R$); `A` shifts by `+9.222` $\log_{10}$ units (checkerboard vs homogeneous), and `C_het` (`p*=0.05, T_m=0.624`) is divided by `C_hom` (`p*=0, T_m=0.619`).
- **`AUD-03` (flagged) — `arXiv:2510.01420v1` Sec. III.C:** Even on the chemically **uniform** surface, geometric potency `0.830 ± 0.160` exceeds CNT-inferred `0.3816 ± 0.0502` by `2.175x` (`2.67 sigma`).
- **`AUD-04` (flagged) — `arXiv:2510.01420v1` Table II:** `n_B = 2304`, `n_C = 6912` implies `phi_B = 0.25` (`25%` liquiphilic), matching the 4-in-16 dark-patch lattice in Fig. 1b/9a rather than a 50/50 checkerboard.
- **`AUD-05` (flagged) — `arXiv:2510.01420v1` Tables III–V headers:** Printed unit headers show $\epsilon_{AA}^{-1/2}$ instead of $\epsilon_{AA}^{+1/2}$ (sign flip; Fig. 1c axes correctly display $\tau^{-1}\sigma_{AA}^{-d}$).
- **`AUD-06` (flagged) — `arXiv:2611.15806v1` Table II Eq. (2):** All three TIP4P/Ice rows match Eq. (2) within `<= 0.02` dec; all three mW rows sit `0.27–0.33` dec (`~2x`, close to $\log_{10} 2 = 0.301$) below printed `23.6`.
- **`AUD-07` (unflagged) — `arXiv:2611.15806v1` Table II Eqs. (3) & (5):** All 6 rows satisfy Eqs. (3) & (5) within `0.0026` (integer-degree rounding of $\theta$), confirming $\theta$ is J-CNT-inverted, not independent.
- **`AUD-08` (unflagged) — `arXiv:2506.16978v1` Eq. (5):** Exact `-0.381694` (`-1.336e-9 N`) matches paper's approximate `-0.4` (`-1.4e-9 N`) within `4.58%`.
- **`AUD-09` (flagged) — `arXiv:1001.3336v1` Fig. 5 caption:** Downward slab slope is `-0.259` (matching Fig. 4b triangle `-0.26` and text "negative"); caption omits the minus sign (`0.26±0.001`).
- **`AUD-10` (flagged) — `arXiv:1001.3336v1` Eq. (6) & Fig. 4a:** With $\gamma_{v\ell}/J = 3\times 0.434 = 1.302$, Fig. 4a's linear initial drop to `82.3°` at `H1/J=0.1` implies `m_0 = 0.8723`, matching exact integrand `m_{1,+}(H_1) - m_{1,-}(H_1) = m_1(H_1) + m_D(-H_1)` rather than literal `m_D - m_1`.

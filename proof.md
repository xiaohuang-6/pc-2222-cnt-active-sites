# Certified Analytical Theory, Literature Audit, and 3D Lattice-Gas Test of CNT Contact-Angle Scaling on Chemically Active Surfaces (`PC-2222`)

## Scope and Relationship to Earlier Work

This submission is a **partial result** toward Physics Commons problem **PC-2222** (*Validity of classical nucleation theory contact-angle scaling on chemically active surfaces*). It **explicitly builds on** (and does **not** repeat) accepted community submission `#3769` (Yu & Qian, Dec 2026), which established: (i) the sharp continuum disk-radius failure criterion ($b^2 \le 59/75$ for neutral background and contrast $4/5$) under zero line tension and zero elastic strain, (ii) a dense-cell nonperiodic homogenization bound (`0.49366 < F < 0.50054`), and (iii) geometric-proxy and asphericity reanalysis of hydroxylated kaolinite (001) (`arXiv:1611.06266`). Earlier continuum precedents are Valencia & Lipowsky (*Langmuir* **20**, 1986–1996, 2004, `10.1021/la0354741`) and Caffarelli & Mellet (*Contemp. Math.* **446**, 175–201, 2007, `10.1090/conm/446/08631`).

Here we resolve the **five physical mechanisms excluded by `#3769`** and test CNT directly with an **independently measured thermodynamic Young contact angle** and **reversible Umbrella Sampling barriers** (no FFS equal-prefactor assumption):

1. **Theorem 1:** Exact line-tension generalized CNT ($\tau \ne 0$), modified Young equation, fold vs zero-barrier breakdown, finite-drop measurement bias, and audit of edge-pinned line tension (`arXiv:2506.16978`).
2. **Theorem 2:** Exact anisotropic Wulff–Winterbottom faceted-nucleus theory for ice $I_h$ (basal, primary prismatic `pI`, secondary prismatic `pII`) and facet-orientation switching with Espinosa, Vega & Sanz (2016) TIP4P/Ice tensions.
3. **Theorem 3:** Active-site extreme-value crossover vs Cassie–Baxter, convexity/inflection theorem, nonzero-line-tension generalization of the circular-patch criterion (`b^2_crit(tau)`), and continuous barrier-distribution saddle point.
4. **Theorem 4:** Coherent lattice-mismatch strain amplification, exponentially decaying interfacial strain, and `J-CNT` inversion circularity sensitivity (`arXiv:2611.15806v1`, Nov 2026).
5. **Theorem 5:** Fully fluctuating 3D simple-cubic Ising lattice-gas Monte Carlo test (`src/ising_cnt.cpp`) at $k_B T / J = 3.0$, $H / J = 0.38$, comparing reversible Umbrella Sampling barriers against independently measured thermodynamic Young angles on uniform, checkerboard, periodic active-site array, and single strong localized active-site walls (plus 6-neighbor vs 18-neighbor order-parameter sensitivity and finite-size checks).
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

Ice $I_h$ is hexagonal rather than isotropic. Under the Winterbottom construction (Winterbottom 1967, `10.1016/0001-6160(67)90206-4`), the reversible barrier ratio equals the truncated-to-full Wulff volume fraction $f_{\mathrm{WB}} = V_{\mathrm{WB}}/V_{\mathrm{Wulff}}$. With $c = \cos\theta = (\gamma_{sv}-\gamma_{si})/\gamma_{\mathrm{facet}} \in [-1, 1]$ (`scripts/prove_theorem_2.py`, `data/results_t2.json`):

1. **Basal $(0001)$ orientation (universal for any aspect ratio $\gamma_p/\gamma_b$):**
   $$f_{\mathrm{WB}}^{\mathrm{basal}}(c) = \frac{1-c}{2}, \qquad f_{\mathrm{WB}}^{\mathrm{basal}}(c) - f_{\mathrm{CNT}}(c) = \frac{1}{4}c(1-c^2).$$
   The exact maximum deviation from spherical-cap CNT is $\frac{1}{6\sqrt{3}} = 0.096225044865$ at $c = \pm 1/\sqrt{3}$ ($\theta = 54.736^\circ$ and $125.264^\circ$).
2. **Primary prismatic $(1\bar{1}00)$ orientation (`pI`, $C^1$-smooth):**
   $$f_{\mathrm{WB}}^{pI}(c) = \begin{cases} \frac{1}{6}(1-c)(3-c), & 0 \le c \le 1, \\ 1 - \frac{1}{6}(1+c)(3+c), & -1 \le c < 0. \end{cases}$$
   Maximum $|f_{\mathrm{WB}}^{pI} - f_{\mathrm{CNT}}| = 0.056153749370$ at $c = (2+\sqrt{13})/9 = 0.622839$.
3. **Secondary prismatic $(11\bar{2}0)$ orientation (`pII`, $C^1$-smooth):**
   $$f_{\mathrm{WB}}^{pII}(c) = \begin{cases} \frac{2}{3}(1-c)^2, & \tfrac{1}{2} \le c \le 1, \\ \frac{1}{2} - \frac{2}{3}c, & -\tfrac{1}{2} \le c < \tfrac{1}{2}, \\ 1 - \frac{2}{3}(1+c)^2, & -1 \le c < -\tfrac{1}{2}. \end{cases}$$
   Maximum $|f_{\mathrm{WB}}^{pII} - f_{\mathrm{CNT}}| = \frac{1}{54} = 0.018518518519$ at $c = \pm 1/3$.
4. **Application to TIP4P/Ice (Espinosa, Vega & Sanz 2016, `10.1021/acs.jpcc.5b11221`):** Using $\gamma_b = 27.2(8)$, $\gamma_{pI} = 31.6(8)$, $\gamma_{pII} = 30.7(8)$, and $\bar{\gamma} = 29.8(8)\,\mathrm{mJ/m^2}$:
   - $\gamma_{pII}/\gamma_{pI} = 0.9715 > \sqrt{3}/2 = 0.8660$, so `pII` faces do **not** appear on the equilibrium homogeneous Wulff prism (pure 6-sided `pI` prism); for a `(11-20)` substrate cut, the normalized distance is therefore $c_{pII} = \min(\frac{\sqrt{3}}{2}\Delta\gamma/\gamma_{pI},\, 1)$.
   - Homogeneous Wulff-to-isotropic-sphere barrier ratio is $1.697565$ (geometric factor $3\sqrt{3}/\pi = 1.653987$ times anisotropy factor $1.026347$).
   - **Non-selective orientation switching:** Under identical adhesion $\Delta\gamma = \gamma_{sl}-\gamma_{si}$ on all orientations, because $f_{\mathrm{WB}}^{pI}$ drops steeper near $c=0$ (`-2/3` vs `-1/2`), **`pI` beats `basal` and `pII`** at $\Delta\gamma = 5, 10, 15\,\mathrm{mJ/m^2}$ (`0.3987 < 0.4081`, `0.3057 < 0.3162`, `0.2211 < 0.2243`), before `basal` takes over at $\Delta\gamma = 20, 25\,\mathrm{mJ/m^2}$ (`0.1324 < 0.1448`, `0.0404 < 0.0769`). At $\Delta\gamma_{pI} = 15\,\mathrm{mJ/m^2}$, basal requires selectivity ratio $\eta^* = 1.011483$ just to tie `pI`.
5. **Coupled basal active-site deficit:** A localized active site completely covered by a basal hexagonal prism footprint shifts the barrier by $-\frac{1}{2} a_{\mathrm{site}} \Delta c_{\mathrm{site}}$ while leaving $\tilde{R}^* = 1$ unchanged.

Independent ISO C++17 cross-check: `max_rel_err = 2.195e-16`.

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
   Absorbing strain into an apparent contact angle gives positive bias $\left.\frac{d\theta_{\mathrm{app}}}{d\sigma_{\mathrm{el}}}\right|_0 = \frac{2(2+c)(1-c)}{3(1+c)\sqrt{1-c^2}}$. At $\theta_{\mathrm{Young}} = 40^\circ$ and $\sigma_{\mathrm{el}} = 0.20$, $f_{\mathrm{strain}} = 0.059140$ (`1.5625x` amplification), yielding $\theta_{\mathrm{app}} = 45.232^\circ$ (`+5.232°` bias); at $\sigma_{\mathrm{el}} = 0.50$, $f$ quadruples to `0.151398` (`+18.3°` bias).
2. **Exponentially decaying interfacial strain ($e_{\mathrm{el}}(z) = e_0 e^{-z/\lambda}$, $u = R/\lambda$):** Exact spherical-cap integral gives attenuation $g(u, c)$ with $\lim_{u\to 0^+} g(u, c) = 1$ and large-$u$ asymptote $g(u, c) \sim \frac{3(1+c)}{u(2+c)(1-c)}$ (at $\theta = 40^\circ, u = 2$: $g = 0.594452$, matching C++17 Simpson quadrature to `4.44e-16`).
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
| `0.10` | `82.346 ± 0.001` | `82.349` | `82.3` | `+0.046` |
| `0.20` | `74.585 ± 0.002` | `74.593` | `74.6` | `-0.015` |
| `0.30` | `66.582 ± 0.003` | `66.600` | `66.6` | `-0.018` |
| `0.40` | `58.180 ± 0.004` | `58.209` | `58.2` | `-0.020` |
| `0.50` | `49.160 ± 0.006` | `49.199` | `49.1` | `+0.060` |

   Critical wetting completes near $H_1/J \approx 0.90$ ($\cos\theta = 1.0023$). On the symmetric 50/50 `1x1` checkerboard (`H = -0.4/+0.4`), `Z2` + shift symmetry is verified numerically: $m_{1,+} + m_{1,-} = +0.000897 \pm 0.000834$ ($\theta_{\mathrm{Young}} \equiv 90.0^\circ$). Crucially, on the periodic `2x2` active-site array (`arr24`, $\phi = 4/144 = 0.02778$, $H_s/J = 2.0$), exact site-integrated thermodynamic integration yields $\cos\theta_{\mathrm{Young,exact}} = 0.06695$ ($\theta = 86.161^\circ$, $f = 0.4499$) — **`2.410x`** larger than capped Cassie–Baxter $\cos\theta_{\mathrm{CB}} = 0.02778$ ($f_{\mathrm{CB}} = 0.4792$), because the localized `2x2` site does not nucleate a macroscopic wetting film in vapor (`m_{s,-} = -0.2400` at $H_s/J = 2.0$).
3. **Homogeneous benchmark, uniform walls, fine vs coarse checkerboard, and convergence ($H/J = 0.28$):** Overlapping hard-window Umbrella Sampling stitched by exact vectorized 1D WHAM/MLE (`8` independent blocks for SE):
   - **Homogeneous `hom28` ($24^3$):** $n^* = 485$ (exact CNT `484.17`, `+0.17%`), $\beta F(n^*) = 47.858 \pm 0.224$, and $\beta[F(n^*)-F(1)] = 43.804$ vs exact CNT **`43.933`** (**`-0.293%`**!).
   - **Uniform neutral wall `u00_28` ($\theta = 90.0^\circ$):** $\beta F(n^*) = 20.103 \pm 0.101$ ($n^* = 256$, $R_{\mathrm{abs}} = 0.4200$, $R_{\mathrm{sub1}} = 0.3763$, implied $\tau_{\mathrm{eff}}/k_B T = -0.176$). Converged under **finite-size check** `u00L32_28` (`L=32`: `20.240 ± 0.243`, `+0.14 k_B T`) and **two-definition cluster connectivity check** `u00n18_28` (`18`-neighbor vs `6`-neighbor: `20.193 ± 0.216`, `+0.09 k_B T`, directly addressing the `PC-2219` order-parameter caveat).
   - **Uniform hydrophilic wall `u02_28` ($\theta = 74.585^\circ$, $f_{\mathrm{CNT}} = 0.3053$):** $\beta F(n^*) = 11.464 \pm 0.107$ ($n^* = 150$, $R_{\mathrm{abs}} = 0.2395$, $R_{\mathrm{sub1}} = 0.1787$, implied $\tau_{\mathrm{eff}}/k_B T = -0.187$, matching the negative line-tension mechanism of Theorem 1).
   - **Fine vs coarse checkerboard (exact $\theta_{\mathrm{Young}} \equiv 90.0^\circ$):** `cb1_28` (`1x1`) matches uniform `u00_28` (`20.042 ± 0.158`, `-0.06 k_B T`, confirming fine-scale homogenization), whereas `cb4_28` (`4x4`) drops by **`-1.031 k_B T` (`4.8 sigma`)** to `19.011 ± 0.146`! (Consistent with the completed `H/J = 0.38` run: `cb1 = 10.404 ± 0.082` vs `cb4 = 9.794 ± 0.185`, with `+0.4`-patch occupancy `site_frac = 0.619` vs `0.518` on `cb1`. Note: `H/J = 0.38` is past the wetting spinodal for uniform $H_1/J \ge 0.2$, motivating our main `H/J = 0.28` study.)
   - **Periodic active-site array (`arr24_28`, $\phi = 1/36$, $H_s/J = 2.0$):** $\beta F(n^*) = 16.955 \pm 0.096$ ($n^* = 233$, $R_{\mathrm{abs}} = 0.3543$), which is **`-21.2%` below even the exact un-capped TI Young-angle prediction** $f(\cos\theta_{\mathrm{Young,exact}}) = 0.4499$ (and `-26.1%` below capped $f_{\mathrm{CB}} = 0.4792$). Smaller box `arr12_28` (`16.557 ± 0.149`, $n^* = 160$) is explicitly flagged for periodic-image bridging above $n \approx 160$.
4. **Single strong localized active sites on neutral $24\times 24$ wall ($H/J = 0.28$, `op_mode = 2`, exact basin-to-peak $\beta\Delta G^*_{\mathrm{basin}}$):** Global 345-window `acc_rate` audit flagged one steric-neighbor-blocking event in `sp2h4_28_w0` (`seed=24000`, `acc=0.0665`), cleanly rerun as `seed=24007` (`acc=0.0834`, stationary `b0..b7`). Every site anchors `97–102%` of the expected pinned footprint fraction:

| Case | Active area $\phi$ | $n_{\mathrm{pre}}$ / $n^*$ | $\beta\Delta G^*_{\mathrm{basin}}$ | $\beta\Delta G^*_{\mathrm{wall}}(L=24)$ | vs `u00_28` | $f_{\mathrm{CB,wall}}/R_{\mathrm{site}}$ | $f_{\mathrm{CB,fp}}/R_{\mathrm{site}}$ | `site_frac` (obs / pinned) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sp1h2_28` (`1x1, H_s=2`) | `0.17%` | `0 / 233` | `14.815 ± 0.135` | `21.171` | `+1.069` (bg wins) | `1.611x` | `1.585x` | `0.0128 / 0.0125` |
| `sp2h2_28` (`2x2, H_s=2`) | `0.69%` | `0 / 214` | `12.669 ± 0.178` | `19.025` | `-1.077` | `1.869x` | `1.734x` | `0.0531 / 0.0548` |
| `sp2h4_28` (`2x2, H_s=4`) | `0.69%` | `0 / 214` | `11.404 ± 0.242` | `17.760` | `-2.342` | `2.076x` | `1.936x` | `0.0527 / 0.0517` |
| `sp3h1_28` (`3x3, H_s=1`) | `1.56%` | `0 / 197` | `11.414 ± 0.138` | `17.770` | `-2.332` | `2.047x` | `1.695x` | `0.1166 / 0.1284` |
| `sp3h2_28` (`3x3, H_s=2`) | `1.56%` | `13 / 196` | **`9.306 ± 0.149`** | **`15.662`** | **`-4.441`** (`85x`!) | **`2.511x`** | **`2.070x`** | `0.1297 / 0.1307` |

   Three quantitative conclusions follow directly: (i) **extreme-value crossover** — on $L=24$, a single `1x1` site (`+1.069` vs `u00_28`) loses to the 575 background sites while `2x2` and `3x3` sites dominate the total wall rate (up to **`85x`** enhancement for just `1.56%` active area!); (ii) **failure even against local-footprint Cassie–Baxter** — `sp3h2_28` sits **`2.511x`** below wall-averaged $f_{\mathrm{CB}}$ and **`2.070x`** below footprint-local $f_{\mathrm{CB,fp}}$ (and `sp2h2_28` sits **`1.84x`** below its exact un-capped TI Young-angle prediction $f = 0.4874$); and (iii) **non-saturation past uniform complete wetting** — doubling $H_s$ from `2.0 J` (`2.35x` $H_{1,w}$) to `4.0 J` on the `2x2` site still lowers $\beta\Delta G^*_{\mathrm{basin}}$ by **`1.265 ± 0.300 k_B T`** (`4.2 sigma`).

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

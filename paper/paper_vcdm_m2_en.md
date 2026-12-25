# Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate: Bayesian Model Selection and Perturbation Audit in VCDM with Planck PR4, ACT DR6, SPT-3G D1, DESI DR2, and SN Ia

**Author:** Elnur Estebesov ([ORCID: 0009-0009-5030-1251](https://orcid.org/0009-0009-5030-1251))  
**Code and Data Repository:** [https://github.com/eestebesov/vcdm-m2](https://github.com/eestebesov/vcdm-m2)  
**Archival Release with DOI:** Archived via Zenodo upon `v1.0.0` release (see `README.md` and `CITATION.cff` for the minted DOI)  
**Version:** 2.5 (final polished text after nine rounds of review and symbolic-bibliographic audit, December 25, 2026)

---

## Abstract

Recent baryon acoustic oscillation (BAO) measurements from DESI DR2, combined with cosmic microwave background (CMB) and Type Ia supernova (SN Ia) observations, point to a preference for dynamical dark energy that smoothly crosses the phantom divide $w_{\mathrm{DE}} = -1$ around $z \approx 0.4\text{–}0.6$. Standard phenomenological parametrizations (CPL, Barboza–Alcaniz, HoloEoS, F42, Mirage), however, introduce $\Delta k = 1\text{–}2$ extra free parameters relative to flat $\Lambda\text{CDM}$, substantially weakening their Bayesian evidence through the Occam penalty. In this work, we formulate and test a **strictly parameter-free** ($\Delta k = 0$) modified Friedmann equation with independently conserved matter and radiation, in which the effective cosmological constant is proportional to the growth rate of the Hubble-horizon entropy:

$$H^2 + \frac{c^3}{V_{\ast}}\thinspace\frac{\dot{H}}{H^3} = \frac{8\pi G}{3}\left(\rho_m + \rho_r\right) \quad \Longleftrightarrow \quad \Lambda_{\mathrm{eff}}(t) = \frac{\ell_P^2}{c\thinspace V_{\ast}^{(\Lambda)}}\thinspace\frac{dS_H}{dt}, \qquad V_{\ast}^{(\Lambda)} = \frac{2\pi}{3} V_{\ast},$$

where the single dimensional macro-constant $V_{\ast}$ is fixed by spatial flatness in the exact same way as $\Lambda_0$ in $\Lambda\text{CDM}$. With zero shape parameters, the equation automatically predicts a phantom regime $w_{\mathrm{DE}} \to -3/2$ during matter domination (with a negligible early fraction $\Omega_{\mathrm{DE}}(z_{\ast}) = 1.51 \times 10^{-13}$ at recombination and $\lesssim 3 \times 10^{-48}$ at BBN), a smooth crossing of $w_{\mathrm{DE}} = -1$ at $z_\times = 0.541\text{–}0.542 \pm 0.009$, a present-day value $w_0 = -0.876 \pm 0.001$, and an asymptotic decay of acceleration in the vacuum future without an eternal de Sitter horizon ($R_H \propto t^{1/4}$, matching the $f = 3/4$ special case of Barrow's intermediate expansion). A ghost-free Lagrangian realization of the model is constructed within type-II minimally modified gravity (VCDM; hereafter `VCDM-M2`).

On two independent raw datasets—Set I (`Planck PR4 CamSpec + LoLLiPoP + low-ℓ TT + PR4 Lensing + DESI DR2`, without supernovae) and Set II (`PlanckActCut + ACT DR6 + SPT-3G D1 + LoLLiPoP + low-ℓ TT + PR4 Lensing + DESI DR2 + DES-Dovekie`)—we perform a unified 9-model Bayesian model selection (`Cobaya + CAMB`, exact Fermi–Dirac integral for $\sum m_\nu = 0.06\thinspace\text{eV}$, Bayesian evidence computed via TG-RIS and cross-checked with the Laplace approximation) against $\Lambda\text{CDM}$, PEDE, wCDM, F42-VCDM, Mirage, CPL, BA, and HoloEoS-VCDM. `VCDM-M2` ranks 1st in Bayes factor $\ln B$, $\Delta\mathrm{AIC}$, and $\Delta\mathrm{BIC}$ on both datasets (and 1st in $\Delta\mathrm{DIC}$ on Set I, while remaining statistically tied with `Mirage` and `F42-VCDM` in $\Delta\mathrm{DIC}$ on Set II within $0.31$): on Set I it yields $\Delta\chi^2_{\mathrm{best}} = -8.29$ ($\Delta\mathrm{DIC} = -7.33$, $\ln B_{\mathrm{M2},\Lambda} = +4.03 \pm 0.10$, pairwise lead over closest rival Mirage $\ln B = +1.99$), and on Set II it yields $\Delta\chi^2_{\mathrm{best}} = -13.15$ ($\Delta\mathrm{DIC} = -11.52$, $\ln B_{\mathrm{M2},\Lambda} = +6.48 \pm 0.06$, over Mirage $\ln B = +2.17$, over F42-VCDM $\ln B = +3.33$), with the extracted constant agreeing between the two sets within $0.18\sigma$: $V_{\ast} = (5.374 \pm 0.105) \times 10^{182}\thinspace\ell_P^3$ and $(5.347 \pm 0.109) \times 10^{182}\thinspace\ell_P^3$. In a 5-strike background stress test (compressed Planck 2018 distance priors + DESI DR2 + SN Ia), the integer scaling exponent $q = 4$ is recovered within $0.07\sigma\text{–}0.72\sigma$ across all five supernova compilations (`none`, `Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3`), in a leave-one-bin-out jackknife across all 7 DESI DR2 bins ($\max\lvert\Delta q\rvert = 0.061$), and completely without CMB ($q = 4.24 \pm 0.29$ for the `DES-Dovekie` baseline; $q = 3.91\text{–}4.25$ across all five supernova options). An exact relativistic audit of linear VCDM perturbations ($\Gamma \equiv 0$) confirms the safety of the PPF approximation at low multipoles ($|\Delta\chi^2_{\mathrm{low}\ell.\mathrm{TT}}| \le 0.0010$) and consistency across 10 RSD structure-growth bins ($\Delta\chi^2_{\mathrm{RSD}} = -0.33\text{ to }-0.37$). At the same time, we explicitly document the model's main limitations and vulnerabilities: deepening of the $H_0$ tension with SH0ES to $5.38\sigma\text{–}5.48\sigma$, tension with DES Y6 (2026) weak lensing at $2.63\sigma\text{–}2.85\sigma$ (analytic penalty $\Delta\chi^2_{\mathrm{Y6}} = +3.84\text{ to }+4.61$ under combined uncertainty $\sigma_{\mathrm{obs}}\oplus\sigma_{\mathrm{mod}}$; up to $+5.56\text{ to }+6.51$ and $3.11\sigma\text{–}3.36\sigma$ in a conservative fixed-MAP upper bound, while retaining 1st place in $\Delta\mathrm{BIC}$), a degenerate $(q, m)$ ridge along $q - m \approx 3$ ($\rho = +0.953$), and a flat plateau toward a negative bare constant $\Lambda_0 < 0$. We propose interpreting the `VCDM-M2` equation as an effective macroscopic transport law of the current phase of the Universe.

---

## 1. Introduction

For more than two decades, the spatially flat $\Lambda\text{CDM}$ model has served as the benchmark description of the Universe, reconciling cosmic microwave background (CMB) anisotropies, Big Bang nucleosynthesis (BBN), and large-scale structure. Nevertheless, the 2024–2026 observational suite—most notably the second data release of baryon acoustic oscillations from DESI (DESI DR2 [3]) combined with high-resolution CMB data (Planck PR4 [4–6], ACT DR6 [7], SPT-3G D1 [8]) and updated Type Ia supernova samples (`Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3` [9])—has revealed a persistent preference for dynamical dark energy whose density passed through a gentle maximum around $z \approx 0.4\text{–}0.6$, crossing the phantom divide $w_{\mathrm{DE}} = -1$ from below to above as redshift decreases (a Quintom-B scenario).

Methodologically, the main obstacle for most dynamical extensions of $\Lambda\text{CDM}$ is the price of extra degrees of freedom. The standard two-parameter Chevallier–Polarski–Linder parametrization (CPL: $w(a) = w_0 + w_a(1-a)$, $\Delta k = 2$ [15]) and its counterparts such as Barboza–Alcaniz (BA, $\Delta k = 2$ [16]) or the holographically motivated HoloEoS-VCDM ($w(a) = w_0(H/H_0)^q$, $\Delta k = 2$, De Felice et al. 2026 [12]) do improve the fit by $\Delta\chi^2 \approx -9\text{ to }-13$, yet under broad priors they lose or barely break even in Bayesian evidence $\ln B$ and the Bayesian Information Criterion (BIC). To reduce this penalty, minimal one-parameter ($\Delta k = 1$) models with smooth phantom crossing were proposed in 2025–2026: the Mirage approximation ($w_a = -3.66(1+w_0)$, DESI Collaboration 2025 [14]) and the symbolically discovered F42-VCDM model ($w(a) = w_0 a^{-1/2}$, Borghetto et al. 2026 [11]; De Felice et al. 2026 [10, 13]).

The natural limiting question is whether a **strictly 0-parameter** ($\Delta k = 0$) expansion law with conserved matter ($\dot{\rho}_m + 3H\rho_m = 0$) exists that:
1. has the exact same number of free parameters as $\Lambda\text{CDM}$;
2. admits a ghost- and gradient-instability-free realization in a Lagrangian theory of gravity; and
3. automatically reproduces the observed corridor $(w_0 \approx -0.88, z_\times \approx 0.54)$ while outperforming $\Lambda\text{CDM}$ and all $\Delta k = 1, 2$ competitors in full Bayesian evidence $\ln B$.

A systematic audit of the 1990–2026 cosmology literature shows that this niche remains open:
* **0-parameter models without smooth phantom crossing or with singularities:** phenomenological emergent dark energy (PEDE; Li & Shafieloo 2019 [18]) remains strictly phantom ($w < -1$) and fails on DESI DR2; 0-parameter $f(Q)$-gravity models tested on DESI DR2 (Nájera et al. 2026 [20]) either fail to cross $w = -1$, exhibit a $\rho_{\mathrm{DE}} = 0$ pole, or degenerate to $z_\times \approx 0$; Cohen–Kaplan–Nelson bound models (Adolf et al. 2024, 2025 [21]) violate matter conservation and yield no phantom crossing at $\Delta k = 0$; the unrefereed preprint "Two–Four Law" (Gerrard, December 2026 [22]) specifies a purely algebraic parametrization $w(\Omega_{\mathrm{DE}})$ with no link to horizon thermodynamics and no Lagrangian perturbation theory.
* **Closest entropic and running-vacuum families (different equations):** entropic cosmologies of Easson–Frampton–Smoot [36] and Komatsu–Kimura [37], holographic dark energy (HDE / Ricci DE [38]), mass-to-horizon entropic cosmology MHEC (Gohar–Salzano / Denkiewicz–Gohar [39]), and the running-vacuum family RVM / Flipped RVM / $\Lambda$XCDM (Solà Peracaula et al. 2026 [23, 24]) either contain only non-negative powers of $H^2$ and $\dot{H}$ (no $1/H^3$ term), violate independent dark-matter conservation ($Q \neq 0$), or require $\Delta k = 1\text{–}3$ free parameters; in Song (2025 [25]), the same apparent-horizon entropy growth rate $\dot{S}_H \propto -\dot{H}/H^3$ appears, but in Hayward's balance the $1/H^3$ factor cancels against the volume $V_H$, reducing the vacuum sector to standard RVM.
* **Ghost-free models in VCDM (2024–2026):** VCDM theory (De Felice, Doll & Mukohyama 2020 [1, 2]) has become the standard ghost-free carrier for phantom-crossing histories on DESI DR2 ($\Lambda_s\text{CDM}$ [26], step-like $\tanh$ transitions [27], CPL/BA/JBP/EXP/LOG [28], F42-VCDM [10, 11, 13], HoloEoS-VCDM [12]), yet the minimum number of added parameters in it has so far been $\Delta k = 1$ (F42) and $\Delta k = 2$ (HoloEoS).
* **Barrow's (1990) vacuum limit:** as shown in Section 2.2, the strictly vacuum limit ($\rho_m \to 0$) of our equation yields the asymptotics $a(t) \sim \exp(C t^{3/4})$, which is the $f = 3/4$ special case of Barrow's "intermediate expansion" (Barrow 1990 [19]). However, once real matter and radiation ($\rho_m + \rho_r > 0$) are included, our differential equation behaves fundamentally differently—it has no pole as $z \to \infty$, requires no extra parameters, and generates a smooth Quintom-B transition at $z_\times \approx 0.54$.

In this paper we investigate this 0-parameter equation coupled to VCDM (the `VCDM-M2` model), perform a comprehensive Bayesian benchmark against 8 leading 2025–2026 competitors on raw data, subject the model to a 5-strike stress test and a full audit of linear perturbations (ISW and $f\sigma_8$ structure growth, DES Y6), and formulate its physical interpretation as an effective macroscopic transport law of the current phase of the Universe.

---

## 2. Theoretical Model `VCDM-M2`

### 2.1. Background Equation and Exact Dimensional Relations

Consider a spatially flat Friedmann–Lemaître–Robertson–Walker (FLRW) metric with scale factor $a(t)$, Hubble parameter $H = \dot{a}/a$, and standard independent conservation of matter, radiation, and massive neutrinos:

$$\dot{\rho}_i + 3H(\rho_i + p_i) = 0, \qquad i \in \lbrace b, c, \gamma, \nu \rbrace. \qquad \text{(1)}$$

The dimensionless Bekenstein–Hawking entropy of the apparent (Hubble) horizon of radius $R_H = c/H$ (in nats, $k_B = 1$) and its growth rate are

$$S_H(t) = \frac{A_H}{4\ell_P^2} = \frac{\pi R_H^2}{\ell_P^2} = \frac{\pi c^2}{\ell_P^2 H^2}, \qquad \frac{dS_H}{dt} = -\frac{2\pi c^2}{\ell_P^2}\thinspace\frac{\dot{H}}{H^3} = \frac{2\pi R_H \dot{R}_H}{\ell_P^2} \quad [\text{s}^{-1}], \qquad \text{(2)}$$

where $A_H = 4\pi R_H^2$ is the horizon surface area and $\ell_P = \sqrt{\hbar G / c^3}$ is the Planck length.

We postulate an effective negative-feedback macro-law in which the effective cosmological constant $\Lambda_{\mathrm{eff}}\enspace [\text{m}^{-2}]$ is proportional to the horizon entropy generation rate per unit light-travel distance $d(ct)$:

$$\Lambda_{\mathrm{eff}}(t) = \frac{\ell_P^2}{V_{\ast}^{(\Lambda)}}\thinspace\frac{dS_H}{d(ct)} = \frac{\ell_P^2}{c\thinspace V_{\ast}^{(\Lambda)}}\thinspace\frac{dS_H}{dt} \quad \Longleftrightarrow \quad \rho_{\mathrm{DE}}(t)\thinspace c^2 = \frac{c^4}{8\pi G}\Lambda_{\mathrm{eff}} = \frac{\hbar}{8\pi V_{\ast}^{(\Lambda)}}\thinspace\frac{dS_H}{dt} \quad [\text{J/m}^3], \qquad \text{(3)}$$

where $V_{\ast}^{(\Lambda)} = \mathrm{const}\enspace [\text{m}^3]$ is the single dimensional volume macro-constant. Passing from $\Lambda_{\mathrm{eff}}$ to energy density $\rho_{\mathrm{DE}} c^2$ cancels the external factors of $G$ and $c$ exactly via $\ell_P^2 = \hbar G/c^3$ (while retaining them inside $S_H$).

Substituting Eqs. (2)–(3) into the first Friedmann equation $H^2 = \frac{8\pi G}{3}(\rho_m + \rho_r) + \frac{c^2}{3}\Lambda_{\mathrm{eff}}$ yields a closed first-order differential equation for $H(t)$:

$$H^2 + \frac{c^3}{V_{\ast}}\thinspace\frac{\dot{H}}{H^3} = \frac{8\pi G}{3}\left(\rho_m + \rho_r\right), \qquad \alpha \equiv \frac{c^3}{V_{\ast}}\enspace [\text{s}^{-3}], \qquad V_{\ast}^{(\Lambda)} = \frac{2\pi}{3}\thinspace V_{\ast}, \qquad V_{\mathrm{buf}} \equiv 4 V_{\ast}^{(\Lambda)} = \frac{8\pi}{3}\thinspace V_{\ast}. \qquad \text{(4)}$$

All three volume scales ($V_{\ast}$, $V_{\ast}^{(\Lambda)}$, and $V_{\mathrm{buf}}$) differ only by order-unity geometric factors and represent one and the same macro-constant.

Switching to the logarithmic variable $N = \ln a$, and defining the dimensionless Hubble rate $E(N) = H(N)/H_0$, normalized dark-energy density $u(N) = \rho_{\mathrm{DE}}(N)/\rho_{\mathrm{DE}}(0)$, and baseline matter-plus-radiation sum $b(N) \equiv (\rho_m(N)+\rho_r(N))/\rho_{c,0}$, Eq. (4) reduces to a stiff, stable first-order ODE:

$$u'(N) = \mathrm{src}(N) - \frac{2 s_0}{\Omega_{\mathrm{DE},0}}\thinspace E(N)^3\thinspace u(N), \qquad E^2(N) = b(N) + \Omega_{\mathrm{DE},0}\thinspace u(N), \qquad \text{(5)}$$

where $\mathrm{src}(N) \equiv -b'(N)/\Omega_{\mathrm{DE},0}$ and the dimensionless parameter is $s_0 \equiv -\frac{H'(0)}{H(0)} = \Omega_{\mathrm{DE},0}\thinspace (V_{\ast} / R_{H0}^3)$. Although Eq. (5) is a first-order differential equation, its initial condition $u(N_{\mathrm{ini}})$ **does not introduce an extra degree of freedom**: for any small perturbation $\delta u(N)$ around the quasi-stationary branch, the linearized homogeneous equation is exactly $\delta u' = -\frac{2s_0}{\Omega_{\mathrm{DE},0}}E^3\left(1 + \frac{3}{2}\Omega_{\mathrm{DE}}\right)\delta u$. Since $\Omega_{\mathrm{DE}} \ll 1$ and $E^3 \propto e^{-6N}$ during radiation domination, any departure from the early attractor is damped super-exponentially ($\propto \exp[-\mathrm{const}\cdot e^{-6N_{\mathrm{ini}}}]$) within a tiny fraction of an $e$-fold, completely erasing memory of $u(N_{\mathrm{ini}})$. Equivalently, integrating backward from $u(0) = 1$ (spatial flatness $\Omega_m + \Omega_r + \Omega_{\mathrm{DE},0} = 1$) selects a unique critical value of $s_0$ yielding a regular solution as $a \to 0$. Hence the number of extra free dark-energy parameters is strictly $\Delta k = 0$.

### 2.2. Analytical Asymptotics, Phantom Crossing, and the Barrow Limit

Four characteristic dynamical properties follow directly from Eqs. (4)–(5) without approximation (treating the equation as an effective infrared macro-law at classical scales $H \ll M_{\mathrm{Pl}}$):

1. **Early Universe ($z \gg 1$, radiation and matter eras):** in the quasi-stationary regime $u' \ll \mathrm{src}$, we have $u(N) \approx \frac{\Omega_{\mathrm{DE},0}\thinspace\mathrm{src}(N)}{2s_0\thinspace b(N)^{3/2}}$.
   * During radiation domination ($b \propto a^{-4}$, $\mathrm{src} \propto a^{-4}$): $u \propto a^{+2}$, giving $w_{\mathrm{DE}}^{\mathrm{rad}} = -1 - \frac{1}{3}\frac{d\ln u}{dN} \to -\frac{5}{3}$ and $\Omega_{\mathrm{DE}} \propto a^6$. At Big Bang nucleosynthesis ($z \sim 10^9$), the dark-energy fraction is suppressed to $\Omega_{\mathrm{DE}} \approx 2.6 \times 10^{-48}$ (for constant $g_{\ast}$; even smaller by a factor of several after accounting for $e^+e^-$ annihilation), so the early phantom slope causes no observational or thermodynamic pathologies.
   * During matter domination ($b \propto a^{-3}$, $\mathrm{src} \propto a^{-3}$): $u \propto a^{+3/2}$, giving $w_{\mathrm{DE}}^{\mathrm{mat}} \to -\frac{3}{2}$ and $\Omega_{\mathrm{DE}} \propto a^{9/2}$.
   At recombination ($z_{\ast} = 1089.9$), the dark-energy fraction is only $\Omega_{\mathrm{DE}}(z_{\ast}) = 1.51 \times 10^{-13}$, completely preserving early-Universe physics, BBN, and the sound-horizon acoustic scale $r_d$.
2. **Smooth Quintom-B phantom crossing:** because $u(N)$ grows at early times (phantom regime $w_{\mathrm{DE}} < -1$) while the damping term $E^3 u$ overtakes the declining source $\mathrm{src}(N)$ as $E \to 1$, the density $\rho_{\mathrm{DE}}(z)$ passes through a **smooth maximum** ($u'(N_\times) = 0 \iff w_{\mathrm{DE}}(z_\times) = -1$) at $z_\times = 0.541\text{–}0.542 \pm 0.009$ and enters the quintessence regime ($w_{\mathrm{DE}} > -1$), reaching $w_0 = -0.876 \pm 0.001$ today.
3. **Decaying vacuum future (no eternal de Sitter horizon):** as $\rho_m, \rho_r \to 0$, Eq. (4) becomes

   $$R_H^3\thinspace\dot{R}_H = c V_{\ast} = \mathrm{const} \quad \Longleftrightarrow \quad \frac{d(S_H^2)}{dt} = D_S \equiv \frac{4\pi^2 c V_{\ast}}{\ell_P^4} = \mathrm{const}, \qquad \text{(6)}$$

   which integrates exactly to

   $$R_H(t) = (4 c V_{\ast} t)^{1/4}, \qquad S_H(t) \propto t^{1/2}, \qquad \rho_{\mathrm{DE}}(t) \propto t^{-1/2}, \qquad a(t) \sim \exp\left[\frac{4}{3}\left(\frac{\alpha}{4}\right)^{1/4} t^{3/4}\right]. \qquad \text{(7)}$$

   In the strict vacuum limit, solution (7) coincides with the $f = 3/4$ special case of Barrow's "intermediate expansion" (Barrow 1990 [19]). In the asymptotic future, $w_{\mathrm{DE}}(t) = -1 + \frac{1}{3(4\alpha)^{1/4} t^{3/4}} \to -1^+$ from above: the Universe continues to accelerate, but without forming a static eternal de Sitter horizon.
4. **Generalized family for stress testing:** to test the rigidity of selecting specifically the exponent $q = 4$ and linearity in $\dot{R}_H$ ($m = 1$), Section 5.1 considers the two-parameter generalization $\Omega_{\mathrm{DE}} \propto R_H^{q-1} (\dot{R}_H/c)^m$ and an admixture of a bare constant $\Lambda_0$ with fraction $1 - f_{\mathrm{dyn}}$:

   $$E^2(N) = b(N) + \Omega_{\mathrm{DE},0}\left[(1 - f_{\mathrm{dyn}}) + v(N)\right], \qquad v'(N) = \mathrm{src}(N) - \kappa\thinspace E^{2+(q-3)/m}\thinspace v^{1/m}, \quad v(0) = f_{\mathrm{dyn}}, \qquad \text{(8)}$$

   where `VCDM-M2` corresponds to the exact integer node $(q = 4, m = 1, f_{\mathrm{dyn}} = 1)$, and $\Lambda\text{CDM}$ corresponds to the limit $f_{\mathrm{dyn}} = 0$.

### 2.3. Ghost-Free Realization in VCDM and Linear Perturbations

Direct crossing of $w_{\mathrm{DE}} = -1$ in single-field quintessence is forbidden by the ghost-instability no-go theorem, while adding higher-derivative 4D curvature invariants introduces an Ostrogradsky spin-2 ghost. To obtain a consistent perturbation theory, background (4) is realized within **type-II minimally modified gravity (VCDM)** [1, 2], in which an auxiliary field $\phi$ defines a preferred $1+3\text{D}$ foliation and propagates no extra scalar degree of freedom. The gravitational sector of VCDM retains strictly two massless tensor modes propagating at $c_T \equiv c$ (in exact agreement with GW170817), while in the quasi-static spherically symmetric limit ($H_0 r \ll 1$, $\phi \approx \mathrm{const}$) the identities $\gamma_{\mathrm{PPN}} = \beta_{\mathrm{PPN}} = 1$ hold (no fifth force in the Solar System up to negligible cosmological corrections $\mathcal{O}((H_0 r)^2) \sim 10^{-30}$).

For any regular background $H(t)$ with $\dot{H} < 0$, the VCDM potential $V(\phi)$ is uniquely reconstructed from the background equations (in units $M_{\mathrm{Pl}} = 1$, $3H^2 = \rho_{\mathrm{tot}}$, with non-relativistic late-time neutrinos absorbed into $\Omega_m$):

$$\phi'(N) = \frac{9}{2}H(N)\left(\Omega_m + \frac{4}{3}\Omega_r\right) > 0, \qquad V(\phi) = \frac{1}{3}\phi^2 - \left(\rho_m + \rho_r\right) = 3H^2\Omega_{\mathrm{DE}} + \frac{1}{3}\psi^2 - 2H\psi, \qquad \text{(9)}$$

where we introduce the regular residual $\psi(N) \equiv \phi(N) + 3H(N)$ (our sign convention $\phi = -3H + \psi$, $\dot{\phi} > 0$, relates to Ref. [1] by the trivial replacement $\phi \to -\phi$; in $\Lambda\text{CDM}$, $\psi \equiv 0$ and $V \equiv 3H^2\Omega_\Lambda = \Lambda$ identically). The potential derivatives are given exactly by

$$V_{,\phi} = \frac{2}{3}\psi = \frac{2}{3}\left(\phi + 3H\right), \qquad V_{,\phi\phi} = \frac{2}{3}\left[1 + \frac{2\xi}{3\left(\Omega_m + \frac{4}{3}\Omega_r\right)}\right] = -\frac{2}{3}\thinspace\frac{(1 + w_{\mathrm{DE}})\thinspace\Omega_{\mathrm{DE}}}{\Omega_m + \frac{4}{3}\Omega_r}, \qquad \xi \equiv \frac{d\ln H}{d\ln a}. \qquad \text{(9b)}$$

In `VCDM-M2`, the monotonicity condition $\phi'(N) > 0$ holds everywhere, guaranteeing a single-valued $V(\phi)$, while the phantom-crossing point $z_\times = 0.541\text{–}0.542$ ($w_{\mathrm{DE}} = -1$) corresponds by the second equality in (9b) exactly to a smooth inflection point $V_{,\phi\phi}(\phi_\times) = 0$ (even with radiation included), free of singularities.

In linear scalar perturbation theory in conformal Newtonian gauge without matter anisotropic stress ($\pi_m = 0$), VCDM introduces no extra gravitational slip beyond GR ($\Phi = \Psi$, $\eta \equiv \Psi/\Phi = 1$, and lensing function $\Sigma \equiv 1$). The sole difference between exact VCDM perturbation equations and GR is a "shadow" (instantaneous, non-propagating) modification of the effective gravitational coupling in the Poisson–Einstein equation, which in the late-time dust regime ($\Omega_r \ll \Omega_m$) takes the form

$$\mu_g(K, a) \equiv \frac{G_{\mathrm{eff}}(k, a)}{G_N} = \frac{K^2 - 3\thinspace\xi(a)}{K^2 + \frac{9}{2}\Omega_m(a)}, \qquad K \equiv \frac{k}{aH}. \qquad \text{(10)}$$

Equation (4) directly implies the algebraic identity $-\xi(a) = \frac{V_{\ast}}{c^3}H^3\Omega_{\mathrm{DE}} > 0$ for any $\Omega_{\mathrm{DE}} > 0$: this analytically guarantees $\dot{H} < 0$ (no super-acceleration and no Big Rip singularity) and strict positivity $\mu_g(K, a) > 0$ at all scales and epochs. A distinctive feature of Eq. (10) is an **exact sign flip of $\mu_g - 1$ at the $w_{\mathrm{DE}} = -1$ crossing**:
* for $z < z_\times$ ($w_{\mathrm{DE}} > -1$): $\mu_g > 1$ (up to $+15.9$% at horizon scale $K = 1$ at $z = 0$);
* at $z = z_\times \approx 0.542$: $\mu_g \equiv 1$ on all scales $K$;
* for $z > z_\times$ ($w_{\mathrm{DE}} < -1$): $\mu_g < 1$ (down to $-2.9$% at $K = 1$, $z \approx 1$);
* on sub-horizon clustering and lensing scales ($k \gtrsim 0.05\text{–}0.1\thinspace h/\text{Mpc}$, $K \gg 100$): $|\mu_g - 1| \lesssim 10^{-5}$, so structure growth $f\sigma_8(z)$ agrees with GR to $2.1 \times 10^{-7}$ in relative terms (at $k = 0.1\thinspace h/\text{Mpc}$).

The exact VCDM perturbation system ($\Gamma \equiv 0$) is the strict $c_s^2 \to \infty$ ($c_\Gamma \to \infty$) limit of the 3-ODE Parameterized Post-Friedmann (PPF) system of Fang, Hu & Lewis (2008) [29] implemented in `CAMB`. A quantitative check of this approximation at low CMB multipoles is presented in Section 5.2.

---

## 3. Data and Methodology

### 3.1. Observational Datasets

To avoid dependence on any single CMB release or supernova systematics, the primary 9-model Bayesian benchmark is performed on **two independent raw likelihood suites** in `Cobaya 3.6.2 + CAMB` [17]:

1. **Set I (`camspec_none`, no supernovae, $N_{\mathrm{data}} \approx 9960$, $\ln N = 9.21$):**
   * `planck_2018_lowl.TT` ($\ell = 2\text{–}29$ [40]);
   * `planck_2020_lollipop.lowlE` (PR4 low-$\ell$ polarization [5]);
   * `planck_NPIPE_highl_CamSpec.TTTEEE` (unbinned raw Planck PR4 NPIPE spectra [4]);
   * `planckpr4lensing.PlanckPR4Lensing` (PR4 CMB lensing [6]);
   * `bao.desi_dr2` (13 DESI DR2 BAO measurements across 7 redshift bins $z \in [0.295, 2.330]$ with full covariance [3]).
2. **Set II (`pactspt_desdovekie`, combined Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie, $N_{\mathrm{data}} \approx 2510$, $\ln N = 7.83$):**
   * `planck_2018_lowl.TT` + `planck_2020_lollipop.lowlE`;
   * `act_dr6_cmbonly.PlanckActCut` + `act_dr6_cmbonly` (non-overlapping Planck + ACT DR6 multipoles [7] with official calibration priors $A_{\mathrm{ACT}} = 1.000 \pm 0.003$ and $P_{\mathrm{ACT}} \in [0.9, 1.1]$);
   * `spt3g_d1_tne_lite` (SPT-3G D1 [8] via `candl`, with its internal $\tau$ prior removed to prevent double-counting with LoLLiPoP);
   * `planckpr4lensing.PlanckPR4Lensing` *(unlike the official CMB-SPA combination [10, 12] which uses ACT DR6 Lensing, here Planck PR4 Lensing is used in MCMC while the ACT DR6 Lensing constraint [34] is audited separately in Table 5)*;
   * `bao.desi_dr2` + `sn.desdovekie` (updated DES-SN5YR Dovekie calibration, 1,820 supernovae [9]).

In all runs, massive neutrinos are fixed at the minimal normal-hierarchy mass sum $\sum m_\nu = 0.06\thinspace\text{eV}$ ($N_{\mathrm{eff}} = 3.044$, one massive eigenstate), using an exact 32-node Gauss–Laguerre Fermi–Dirac integral inside the `VCDM-M2` and `HoloEoS` background solvers.

For the 5-strike stress test (`run_vcdm_torture_test_en.py`), we additionally employ all five supernova options (`none`, `Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3` [9]), compressed Planck 2018 distance priors (Chen, Huang & Wang 2019 [33]) with automatic CAMB calibration of $r_d$ and $r_{\ast}$, and—in Strike 5 (no CMB)—the standard BBN baryon prior $\Omega_b h^2 = 0.02218 \pm 0.00055$ (Schöneberg 2024 [33]). For the structure-growth audit (Rubicon 3), we use a non-overlapping compilation of 10 independent RSD $f\sigma_8(z)$ measurements (6dFGS, SDSS MGS, BOSS DR12, eBOSS DR16 LRG/ELG/QSO, VIPERS PDR-2, FastSound [32]) with exact Alcock–Paczynski (AP) correction, together with external $S_8$ constraints from DES Y6 3x2pt ($0.789 \pm 0.012$ [30]), KiDS-Legacy ($0.815^{+0.016}_{-0.021}$ [31]), DESI DR1 Full-Shape ($0.836 \pm 0.035$ [34]), and ACT DR6 Lensing ($0.840 \pm 0.028$ [34]).

### 3.2. Competing Models and Bayesian Protocol

All 9 models are sampled under a uniform protocol with identical baseline cosmological priors ($\ln(10^{10}A_s) \in [2.6, 3.5]$, $n_s \in [0.88, 1.05]$, $H_0 \in [50, 85]$, $\Omega_b h^2 \in [0.019, 0.025]$, $\Omega_c h^2 \in [0.095, 0.145]$, $\tau \in [0.01, 0.15]$):
* **$\Delta k = 0$:** $\Lambda\text{CDM}$ ($w \equiv -1$), **`VCDM-M2`** (Eq. (4)), PEDE ($w(a) = -1 - \frac{1 - \tanh(\log_{10}a)}{3\ln 10}$ [18]).
* **$\Delta k = +1$:** wCDM ($w(a) \equiv w_0$, $w_0 \in [-2.0, -0.3]$), **F42-VCDM** ($w(a) = w_0 a^{-1/2}$, $w_0 \in [-1.5, -0.2]$ [10, 11]; for numerical stability of CAMB PPF, a floor $w \ge -6$ is applied, activating only at $z \gtrsim 51$ where the normalized density has already fallen to $u \approx 4.8 \times 10^{-9}$ and the relative shift in $E(z)$ is $|\Delta E/E| < 10^{-13}$), **Mirage** ($w(a) = w_0 - 3.66(1+w_0)(1-a)$, $w_0 \in [-1.5, -0.3]$ [14]).
* **$\Delta k = +2$:** **CPL** ($w(a) = w_0 + w_a(1-a)$, $w_0 \in [-2.0, 0.5]$, $w_a \in [-3.5, 1.5]$ [15]), **BA** ($w(a) = w_0 + w_a^{\mathrm{BA}}\frac{1-a}{a^2 + (1-a)^2}$, $w_0 \in [-2.0, 0.5]$, $w_a^{\mathrm{BA}} \in [-2.5, 1.5]$ [16]), **HoloEoS-VCDM** ($w(a) = w_0 (H/H_0)^q$, $w_0 \in [-2.0, -0.2]$, $q \in [-1.0, 2.0]$ [12]).

Our prior widths for CPL and BA are slightly *narrower* than the standard DESI DR2 priors ($w_0 \in [-3, 1]$, $w_a \in [-3, 2]$), making our Bayesian test conservative (giving CPL and BA a head start in $\ln B$ of about $+0.47$ and $+0.69$, respectively). Likewise, for the closest $\Delta k = 1$ rivals (`Mirage` and `F42-VCDM`), even an extreme compression of the $w_0$ prior width from $1.2\text{–}1.3$ down to a narrow window of width $0.4$ (e.g., $w_0 \in [-1.0, -0.6]$) would raise their Set II $\ln B$ only to $+5.41$ and $+4.33$, keeping `VCDM-M2` ($+6.48$) ahead by more than $1.0\text{–}2.1$ units of $\ln B$. All MCMC chains converged to a strict 4-split Gelman–Rubin criterion $R - 1 = \max(B/W) \le 0.027$ with effective sample sizes $N_{\mathrm{eff}} = 2495\text{–}5707$.

**Selection criteria and estimator systematics:** because the nominal data-point count $N_{\mathrm{data}}$ for CMB likelihoods (and hence the $\Delta k \ln N$ penalty in BIC) depends on spectrum binning (`lite` vs. unbinned `CamSpec`), our **primary, binning-invariant selection criteria** are the **Bayes factor $\ln B_{M,\Lambda} = \ln Z_M - \ln Z_\Lambda$** and the **Deviance Information Criterion $\Delta\mathrm{DIC}$** ($\mathrm{DIC} = \langle\chi^2\rangle + \frac{1}{2}\mathrm{Var}(\chi^2)$), while $\Delta\mathrm{AIC}$ and $\Delta\mathrm{BIC}$ are reported as complementary frequentist benchmarks. Evidences $\ln Z$ are computed directly from weighted MCMC chains via Truncated Gaussian Reciprocal Importance Sampling (TG-RIS [41]) with Monte Carlo prior-boundary correction, 8-block jackknife uncertainty $\pm\sigma$, scale-stability checks over $\alpha_{\mathrm{scale}} \in [0.70, 0.90]$, and independent cross-validation via the Laplace approximation $\ln Z_{\mathrm{Lap}}$. Since CMB nuisance calibration parameters are nearly Gaussian and shared across all 9 models, any residual high-dimensional shift in TG-RIS cancels out in the difference $\ln B_{M,\Lambda} = \ln Z_M - \ln Z_\Lambda$, independently corroborated by agreement between TG-RIS and Laplace within $0.08\text{–}0.15$ and stability across $\alpha_{\mathrm{scale}}$ at the $\pm 0.01\text{–}\pm 0.06$ level.

---

## 4. Main Results: 9-Model Bayesian Model Selection

Summary results of the 9-model tournament are presented in Tables 1–3 and Figures 1–2 (`benchmark_dashboard_camspec_none.png` and `benchmark_dashboard_pactspt_desdovekie.png`).

### Table 1. 9-Model Selection on Set I (`Planck PR4 CamSpec + LoLLiPoP + PR4 Lensing + DESI DR2`, no SN; baseline $\chi^2_{\mathrm{best}}(\Lambda\mathrm{CDM}) = 10623.33$, $N_{\mathrm{data}} \approx 9960$, $\ln N = 9.21$)

| Model | $\Delta k$ | $\Delta\chi^2_{\mathrm{best}}$ | $\Delta\chi^2_{\mathrm{MAP}}$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\mathrm{DIC}$ | $\ln B$ (TG-RIS) | $\ln B$ (Lap) | $P(M\mid D)$ | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Lambda\text{CDM}$ (base) | 0 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00 \pm 0.00$ | $0.00$ | 1.36% | $68.23 \pm 0.26$ | $0.3019 \pm 0.0034$ | $0.8103 \pm 0.0074$ |
| **VCDM-M2 (ours)** | **0** | **$-8.29$** | **$-9.08$** | **$-8.29$** | **$-8.29$** | **$-7.33$** | **$+4.03 \pm 0.10$** | **$+3.95$** | **76.45%** | **$67.20 \pm 0.23$** | **$0.3138 \pm 0.0034$** | **$0.8263 \pm 0.0076$** |
| PEDE | 0 | $+8.67$ | $+7.30$ | $+8.67$ | $+8.67$ | $+11.01$ | $-4.28 \pm 0.09$ | $-4.34$ | 0.02% | $72.14 \pm 0.33$ | $0.2742 \pm 0.0035$ | $0.8182 \pm 0.0074$ |
| wCDM | 1 | $-1.71$ | $-1.71$ | $+0.29$ | $+7.50$ | $+0.68$ | $-1.90 \pm 0.12$ | $-1.89$ | 0.20% | $69.35 \pm 0.96$ | $0.2936 \pm 0.0076$ | $0.8126 \pm 0.0077$ |
| F42-VCDM [11] | 1 | $-8.75$ | $-8.94$ | $-6.75$ | $+0.46$ | $-5.48$ | $+1.54 \pm 0.08$ | $+1.41$ | 6.37% | $66.66 \pm 0.81$ | $0.3192 \pm 0.0073$ | $0.8294 \pm 0.0077$ |
| Mirage [14] | 1 | $-7.32$ | $-7.40$ | $-5.32$ | $+1.89$ | $-5.16$ | $+2.04 \pm 0.09$ | $+2.01$ | 10.46% | $67.07 \pm 0.58$ | $0.3159 \pm 0.0069$ | $0.8309 \pm 0.0103$ |
| CPL | 2 | $-9.91$ | $-9.15$ | $-5.91$ | $+8.50$ | $-2.25$ | $+0.58 \pm 0.13$ | $+0.96$ | 2.43% | $64.00 \pm 2.00$ | $0.3480 \pm 0.0223$ | $0.8427 \pm 0.0126$ |
| BA | 2 | $-9.99$ | $-10.51$ | $-5.99$ | $+8.43$ | $-6.52$ | $-0.25 \pm 0.11$ | $-0.01$ | 1.06% | $64.34 \pm 1.85$ | $0.3440 \pm 0.0203$ | $0.8411 \pm 0.0121$ |
| HoloEoS [12] | 2 | $-9.01$ | $-8.83$ | $-5.01$ | $+9.40$ | $-4.88$ | $+0.19 \pm 0.10$ | $+0.40$ | 1.64% | $66.24 \pm 1.41$ | $0.3242 \pm 0.0142$ | $0.8339 \pm 0.0108$ |

*(Note to Table 1: the exact unrounded value for `VCDM-M2` is $\Delta\chi^2_{\mathrm{best}} = \Delta\mathrm{AIC} = \Delta\mathrm{BIC} = -8.285$. Because the MAP point minimizes $\chi^2 - 2\ln\pi$ including Gaussian nuisance priors, the multidimensional offset $\chi^2_{\mathrm{MAP}} - \chi^2_{\mathrm{best}}$ happened to be larger for $\Lambda\text{CDM}$ than for `VCDM-M2` and `BA`, yielding a more negative $\Delta\chi^2_{\mathrm{MAP}}$.)*

### Table 2. 9-Model Selection on Set II (`Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie`; baseline $\chi^2_{\mathrm{best}}(\Lambda\mathrm{CDM}) = 2255.12$, $N_{\mathrm{data}} \approx 2510$, $\ln N = 7.83$)

| Model | $\Delta k$ | $\Delta\chi^2_{\mathrm{best}}$ | $\Delta\chi^2_{\mathrm{MAP}}$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\mathrm{DIC}$ | $\ln B$ (TG-RIS) | $\ln B$ (Lap) | $P(M\mid D)$ | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Lambda\text{CDM}$ (base) | 0 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00 \pm 0.00$ | $0.00$ | 0.13% | $68.16 \pm 0.25$ | $0.3035 \pm 0.0034$ | $0.8177 \pm 0.0070$ |
| **VCDM-M2 (ours)** | **0** | **$-13.15$** | **$-12.33$** | **$-13.15$** | **$-13.15$** | **$-11.52$** | **$+6.48 \pm 0.06$** | **$+6.40$** | **86.24%** | **$67.34 \pm 0.21$** | **$0.3130 \pm 0.0032$** | **$0.8293 \pm 0.0075$** |
| PEDE | 0 | $+66.07$ | $+65.60$ | $+66.07$ | $+66.07$ | $+63.80$ | $-32.97 \pm 0.05$ | $-32.89$ | 0.00% | $71.74 \pm 0.28$ | $0.2799 \pm 0.0032$ | $0.8323 \pm 0.0066$ |
| wCDM | 1 | $-0.46$ | $-0.34$ | $+1.54$ | $+7.37$ | $-0.22$ | $-3.35 \pm 0.07$ | $-3.30$ | 0.00% | $67.85 \pm 0.52$ | $0.3059 \pm 0.0046$ | $0.8163 \pm 0.0068$ |
| F42-VCDM [11] | 1 | $-12.85$ | $-12.44$ | $-10.85$ | $-5.02$ | $-11.73$ | $+3.15 \pm 0.06$ | $+3.16$ | 3.09% | $67.49 \pm 0.53$ | $0.3124 \pm 0.0049$ | $0.8323 \pm 0.0067$ |
| Mirage [14] | 1 | $-12.78$ | $-12.49$ | $-10.78$ | $-4.95$ | $-11.83$ | $+4.31 \pm 0.06$ | $+4.25$ | 9.83% | $67.50 \pm 0.33$ | $0.3117 \pm 0.0043$ | $0.8298 \pm 0.0077$ |
| CPL | 2 | $-12.83$ | $-12.49$ | $-8.83$ | $+2.83$ | $-10.79$ | $+0.44 \pm 0.06$ | $+0.43$ | 0.20% | $67.44 \pm 0.54$ | $0.3122 \pm 0.0052$ | $0.8297 \pm 0.0076$ |
| BA | 2 | $-12.56$ | $-12.37$ | $-8.56$ | $+3.10$ | $-10.79$ | $-0.28 \pm 0.07$ | $-0.25$ | 0.10% | $67.47 \pm 0.54$ | $0.3119 \pm 0.0051$ | $0.8292 \pm 0.0079$ |
| HoloEoS [12] | 2 | $-13.29$ | $-12.49$ | $-9.29$ | $+2.37$ | $-11.41$ | $+1.13 \pm 0.06$ | $+1.28$ | 0.41% | $67.56 \pm 0.53$ | $0.3116 \pm 0.0051$ | $0.8312 \pm 0.0080$ |

*(Note to Table 2: $\Delta\mathrm{BIC}$ values are evaluated at the exact DES-Dovekie supernova count of $1820$, i.e., $N_{\mathrm{data}} \approx 2510$, $\ln N = 7.828$; in the benchmark report using a nominal estimate $N \approx 2519$, $\ln N = 7.832$, the three $\Delta k = 2$ models shift by $+0.01$ with no effect on any conclusions.)*

### Table 3. Per-Likelihood Decomposition of $\Delta\chi^2_{\mathrm{best}} = \chi^2_{\mathrm{mod}} - \chi^2_{\Lambda\mathrm{CDM}}$ for Key Models

| Likelihood Channel | $\chi^2(\Lambda\mathrm{CDM})$ | **VCDM-M2** ($\Delta k=0$) | F42-VCDM ($\Delta k=1$) | Mirage ($\Delta k=1$) | CPL ($\Delta k=2$) | HoloEoS ($\Delta k=2$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| ***Set I (`camspec_none`)*** | | | | | | |
| `bao.desi_dr2` | $12.40$ | **$-3.99$** | $-4.39$ | $-2.73$ | $-5.41$ | $-4.45$ |
| `planck_NPIPE_highl_CamSpec.TTTEEE` | $10545.86$ | **$-3.28$** | $-3.42$ | $-3.68$ | $-3.74$ | $-3.76$ |
| `planck_2020_lollipop.lowlE` | $33.37$ | **$-0.82$** | $-0.81$ | $-0.87$ | $-0.87$ | $-0.87$ |
| `planckpr4lensing.PlanckPR4Lensing` | $8.91$ | **$-0.60$** | $-0.60$ | $-0.55$ | $-0.53$ | $-0.53$ |
| `planck_2018_lowl.TT` | $22.79$ | **$+0.41$** | $+0.46$ | $+0.51$ | $+0.64$ | $+0.59$ |
| ***Set II (`pactspt_desdovekie`)*** | | | | | | |
| `bao.desi_dr2` | $13.76$ | **$-5.24$** | $-4.52$ | $-3.94$ | $-4.19$ | $-4.91$ |
| `sn.desdovekie` | $1634.64$ | **$-4.17$** | $-4.53$ | $-5.25$ | $-5.14$ | $-4.62$ |
| `act_dr6_cmbonly` | $159.34$ | **$-1.78$** | $-1.90$ | $-1.61$ | $-1.53$ | $-1.73$ |
| `spt3g_d1_tne_lite` | $162.95$ | **$-1.39$** | $-1.64$ | $-1.38$ | $-1.30$ | $-1.54$ |
| `planck_2020_lollipop.lowlE` | $34.07$ | **$-1.03$** | $-1.23$ | $-1.10$ | $-1.07$ | $-1.16$ |
| `act_dr6_cmbonly.PlanckActCut` | $219.99$ | **$-0.16$** | $-0.18$ | $-0.27$ | $-0.28$ | $-0.29$ |
| `planckpr4lensing.PlanckPR4Lensing` | $8.31$ | **$+0.47$** | $+0.86$ | $+0.55$ | $+0.49$ | $+0.70$ |
| `planck_2018_lowl.TT` | $22.07$ | **$+0.16$** | $+0.28$ | $+0.21$ | $+0.20$ | $+0.26$ |

*(Note: total $\Delta\chi^2_{\mathrm{best}}$ entries in Tables 1–2 and 5 are computed prior to rounding per-channel contributions, so the sum of rounded cells may differ in the last digit by $\pm 0.01$.)*

### Key Findings from the 9-Model Benchmark

1. **Pairwise Bayes factors (invariant to the model roster).** Regardless of which competitors are included in the table, the fundamental metric is the pairwise Bayes factor of `VCDM-M2` against each rival:
   * vs. $\Lambda\text{CDM}$: $\ln B = +4.03 \pm 0.10$ (Set I, odds $56:1$) and $+6.48 \pm 0.06$ (Set II, odds $652:1$, strong evidence on the Jeffreys scale);
   * vs. closest 1-parameter competitor Mirage: $\ln B = +1.99$ ($7.3:1$) on Set I and $+2.17$ ($8.8:1$) on Set II;
   * vs. minimal VCDM rival F42-VCDM: $\ln B = +2.49$ ($12.1:1$) and $+3.33$ ($27.9:1$);
   * vs. 2-parameter CPL and HoloEoS: $\ln B = +3.45\text{ to }+6.04$ (odds factor $31\text{–}420\times$).
   Under equal prior model weights across all 9 tested models, this corresponds to normalized posterior model weights $P(\text{VCDM-M2}\mid D) = 76.5$% (Set I) and 86.2% (Set II). In $\Delta\mathrm{DIC}$, `VCDM-M2` leads clearly on Set I ($-7.33$ vs. $-6.52$ for BA and $-5.48$ for F42) and ties for the lead within statistical noise on Set II ($-11.52$ vs. $-11.83$ for Mirage and $-11.73$ for F42).
2. **Independence from the Planck lensing anomaly ($A_L$).** On Set I, nearly half of the `VCDM-M2` gain ($\Delta\chi^2 = -8.29$) comes from Planck spectra ($-3.28$ in CamSpec TTTEEE, also accounting for the difference from $-5.68$ under compressed distance priors in Table 4). Yet this gain cannot be reduced to the well-known $A_L$ peak-smoothing anomaly for three reasons: (i) on Set II, the ground-based surveys `ACT DR6` ($-1.78$) and `SPT-3G D1` ($-1.39$), which are free of the $A_L$ anomaly, improve simultaneously; (ii) in `CamSpec PR4` (where $A_L$ is consistent with unity within $1\sigma$), direct lensing `PR4 Lensing` improves concurrently by $-0.60$; and (iii) in Strike 5 of the stress test, the preference for `VCDM-M2` persists when Planck CMB is removed altogether.
3. **Why $\Delta\chi^2_{\mathrm{best}}$ closely matches 2-parameter CPL.** On Set II, `VCDM-M2` attains $\Delta\chi^2_{\mathrm{best}} = -13.15$ vs. $-12.83$ for CPL for two straightforward reasons: first, `VCDM-M2` is **not nested** inside the linear-in-$a$ CPL family (its nonlinear curvature $w(z) \to -3/2$ cannot be reproduced by a straight line $w_0 + w_a(1-a)$); second, the raw $\chi^2$ minimum in an MCMC chain carries finite sampling scatter $\sim 0.3\text{–}0.8$ due to nuisance calibration priors (`A_act`, `SPT`). At the global MAP point ($\arg\min(-\ln P)$), all six phantom-crossing models cluster inside the narrow band $[-12.33, -12.49]$ (spread $< 0.16$), confirming equal goodness of fit while saving $1\text{–}2$ parameters.
4. **Parameter stability and invariance of $V_{\ast}$.** Unlike CPL and BA, which drift into a degenerate tail without supernovae ($H_0 = 64.0 \pm 2.0$, $\Omega_m = 0.348 \pm 0.022$), `VCDM-M2` preserves tight, stable parameters on both datasets ($H_0 = 67.20 \pm 0.23$ vs. $67.34 \pm 0.21$, $\Omega_m = 0.3138 \pm 0.0034$ vs. $0.3130 \pm 0.0032$), and the inferred constant $V_{\ast}$ agrees to $0.18\sigma$:

   $$V_{\ast} = (5.374 \pm 0.105) \times 10^{182}\thinspace\ell_P^3 \quad (\text{Set I}), \qquad V_{\ast} = (5.347 \pm 0.109) \times 10^{182}\thinspace\ell_P^3 \quad (\text{Set II}), \qquad \text{(11)}$$

   corresponding to $V_{\ast}^{(\Lambda)} = 1.120\text{–}1.126 \times 10^{183}\thinspace\ell_P^3$ (characteristic radius $R_{\ast}^{(\Lambda)} = 11.01\text{–}11.02\thinspace\text{Gly}$) and $V_{\mathrm{buf}} = 4.479\text{–}4.502 \times 10^{183}\thinspace\ell_P^3$ ($R_{\mathrm{buf}} = 17.47\text{–}17.50\thinspace\text{Gly}$).

---

## 5. Robustness Stress Tests and Linear Perturbation Audit

### 5.1. Five-Strike Background Stress Test (Torture Test)

Results of the 5-strike stress test (`run_vcdm_torture_test_en.py`, C++17, Figure 3 — `torture_dashboard_desdovekie.png`) are summarized in Table 4.

### Table 4. Summary of the 5-Strike Background Stress Test of `VCDM-M2` (Compressed Planck 2018 Distance Priors + DESI DR2 + SN Ia, C++17; Baseline SN Catalog: `DES-Dovekie`)

| Strike | Hypothesis Tested | Key Quantitative Result | Verdict |
| :--- | :--- | :--- | :---: |
| **Strike 1** | Stability of $q = 4$ across all 5 SN catalogs + competing models (8-start optimization) | `none`: $q = 4.048 \pm 0.224$ ($0.21\sigma$, $\Delta\chi^2_{\mathrm{M2}} = -5.68$, $\Delta\mathrm{BIC}_{\text{M2-CPL}} = -3.87$); `Pantheon+`: $4.133 \pm 0.184$ ($0.72\sigma$, $-7.51$, $-15.69$); `DES-Dovekie`: $4.115 \pm 0.168$ ($0.69\sigma$, $-9.64$, $-14.95$); `DESY5`: $3.988 \pm 0.165$ ($0.07\sigma$, $-15.93$, $-14.33$); `Union3`: $3.967 \pm 0.188$ ($0.18\sigma$, $-11.23$, $-5.51$) | **PASS** |
| **Strike 2** | 2D separation of $(q, m)$ in $\Omega_{\mathrm{DE}} \propto R_H^{q-1}(\dot{R}_H/c)^m$ (5D MCMC, $R-1=0.0031$) | 2D MAP $(4.087, 0.992)$, $\Delta\chi^2((4,1)-\text{MAP}) = +0.34$; however, a strong degenerate ridge along $q - m \approx 3$ ($\rho = +0.953$): nodes $(3,1), (5,1), (4,2)$ are excluded at $+73.40 / +21.35 / +26.35$, whereas $(5,2)$ lies only $\Delta\chi^2 = +0.62$ away | **DEGENERATE** |
| **Strike 3** | Bare constant admixture $\Lambda_0$: $f_{\mathrm{dyn}} \in [0, 1.8]$ (4D MCMC, $R-1=0.0097$) | $f_{\mathrm{dyn}} = 1.055 \pm 0.442$ (median $1.084\thinspace [0.569, 1.552]$). $\Lambda\text{CDM}$ ($f=0$) is disfavored by $\Delta\chi^2 = +9.64$ ($P(f < 0.1) = 1.63$%), but the profile is flat: $f=0.5$ ($+1.13$) and AdS $f=1.5$ ($+0.15$) remain within $\sim 1\sigma$ | **DEGENERATE** |
| **Strike 4** | DESI DR2 Jackknife (dropping each of 7 $z$-bins with exact covariance marginalization) | Baseline $q_{\mathrm{MAP}} = 4.095$, $\Delta\chi^2 = -9.64$. Removing any single bin shifts $q$ by at most $\max\lvert\Delta q\rvert = 0.061$ (when dropping $z=0.510$); largest pull comes from $z=0.706$, yet without it $\Delta\chi^2$ remains $-6.07$ | **PASS** |
| **Strike 5** | Late-time Universe **without CMB** (DESI DR2 + SN + BBN $\Omega_b h^2$ prior only) | `none`: $q = 4.05 \pm 0.46$ ($0.10\sigma$); `Pantheon+`: $4.25 \pm 0.30$ ($0.81\sigma$); `DES-Dovekie`: $4.24 \pm 0.29$ ($0.81\sigma$, $\Delta\chi^2=-6.37$); `DESY5`: $3.98 \pm 0.29$ ($0.08\sigma$, $-12.30$); `Union3`: $3.91 \pm 0.35$ ($0.27\sigma$, $-8.32$) | **PASS** |

This stress test demonstrates exceptional robustness of the exponent $q \approx 4$ across all 5 SN catalogs, all DESI bins, and complete removal of Planck, while honestly exposing two background degeneracies unresolved by current geometric data: the $(4,1) \leftrightarrow (5,2)$ ridge and a flat plateau toward $\Lambda_0 < 0$.

### 5.2. Rubicon 2: Exact VCDM "Shadow" Mode vs. PPF and the ISW Effect

In `run_vcdm_rubicon2_isw_en.py` (Figures 4–5), we solve the exact relativistic 2-ODE/3-ODE linear perturbation system over scales $k \in [3.5 \times 10^{-5}, 0.045]\thinspace\text{Mpc}^{-1}$:
1. **Limiting theorem:** at $c_s^2 = 10^6$ ($c_\Gamma = 400$), the 3-ODE PPF system of Fang–Hu–Lewis converges to the exact VCDM "shadow" mode ($\Gamma \equiv 0$) with maximum residual $\max|\Phi_{\mathrm{PPF}} - \Phi_{\mathrm{EXACT}}| = 1.245 \times 10^{-6}$ over all $(k, N)$.
2. **Full validation of the 9-model benchmark:** injecting the exact shift $\Delta D_\ell^{\mathrm{SW+ISW}}(\mathrm{EXACT} - \mathrm{PPF})$ (peaking at $-0.19\thinspace\mu\text{K}^2$ at the quadrupole $\ell = 2$) into the `CAMB` spectrum and evaluating the raw `planck_2018_lowl.TT` likelihood shifts $\chi^2$ by only **$\Delta\chi^2_{\mathrm{low}\ell.\mathrm{TT}} = -0.0010$** (`camspec_none`) and **$-0.0009$** (`pactspt_desdovekie`). The `PPF` approximation in our MCMC benchmarks is completely safe.
3. **Observational limit of ISW $\times$ galaxy tomography:** despite a clean theoretical signature—the sign flip of $\mu_g - 1$ at $z_\times = 0.542$—cross-correlating Planck maps with a two-bin Euclid/Rubin-like galaxy sample ($z \in [0.05, 0.54]$ and $[0.54, 1.80]$, $f_{\mathrm{sky}} = 0.5$) is cosmic-variance limited at low $\ell$, capping the total distinguishability of `VCDM-M2` from $\Lambda\text{CDM}$ at $0.115\sigma\text{–}0.141\sigma$, and from PPF at $0.002\sigma$. The ISW channel is therefore not a viable observational discriminator.

### 5.3. Rubicon 3: Structure Growth $f\sigma_8(z)$, $S_8$ Decomposition, and the DES Y6 (2026) Test

The primary observational vulnerability of `VCDM-M2` (shared across the entire DESI DR2 phantom-crossing class) is an elevated $S_8 = 0.8263\text{–}0.8293$ compared to $0.8103\text{–}0.8177$ in $\Lambda\text{CDM}$. The audit in `run_vcdm_rubicon3_growth_en.py` (Figures 6–7, Table 5) reveals the following:

* **Decomposition of $S_8 = \sigma_8 \sqrt{\Omega_m / 0.3}$:** the intrinsic linear matter fluctuation amplitude $\sigma_8(0)$ in `VCDM-M2` **barely changes** relative to $\Lambda\text{CDM}$: $0.8079$ vs. $0.8077$ ($+0.02$%) on `camspec_none` and $0.8119$ vs. $0.8130$ ($-0.13$%) on `pactspt_desdovekie`. The entire $+0.012\text{ to }+0.016$ rise in $S_8$ is purely geometric, driven by the higher $\Omega_m \approx 0.313$ (at lower $H_0 \approx 67.3$).
* **Direct test on 10 independent RSD $f\sigma_8(z)$ bins (with exact AP correction):** `VCDM-M2` shows a slight gain over $\Lambda\text{CDM}$ on both sets in the linear growth ODE solver—$\Delta\chi^2_{\mathrm{RSD}} = -0.328$ (`camspec_none`) and $-0.367$ (`pactspt_desdovekie`), reproduced on the 5-bin BOSS+eBOSS core ($-0.328$ and $-0.365$)—and independently confirmed by the full `CAMB`-RSD cross-check ($6.982$ vs. $7.326$, $\Delta\chi^2 = -0.344$ on Set I; $6.774$ vs. $7.164$, $\Delta\chi^2 = -0.390$ on Set II). On `camspec_none`, two-parameter CPL and BA incur noticeable RSD penalties ($+2.68$ and $+2.45$), whereas `VCDM-M2` stays negative. The sub-horizon VCDM correction to $f\sigma_8(z)$ induced by $\mu_g(k=0.1\thinspace h/\text{Mpc})$ never exceeds $2.1 \times 10^{-7}$ in relative terms.
* **Analytic budget under the DES Y6 (2026) penalty:** against the newest DES Y6 3x2pt weak-lensing measurement ($S_8 = 0.789 \pm 0.012$ [30]), tension increases from $1.51\sigma\text{–}2.07\sigma$ ($\Lambda\text{CDM}$) to **$2.63\sigma\text{–}2.85\sigma$** (`VCDM-M2`, using combined uncertainty $\sigma_{\mathrm{obs}}\oplus\sigma_{\mathrm{mod}}$; or $3.11\sigma\text{–}3.36\sigma$ at fixed MAP). Adding an analytic Gaussian DES Y6 penalty on top of existing chains (without a full joint 3x2pt MCMC) substantially cuts the advantage of all dynamical models. Even under the harshest conservative upper bound (fixed MAP, $\sigma_{\mathrm{obs}}$ alone in the denominator) plus RSD, however, `VCDM-M2` **retains 1st place in $\Delta\mathrm{BIC}$ on both datasets**, and in the combined convention ($\sigma_{\mathrm{obs}} \oplus \sigma_{\mathrm{mod}}$) remains the leader even in net $\Delta\chi^2_{\mathrm{net}}$ ($-3.67$ and $-9.31$ without RSD; $-4.00$ and $-9.68$ with RSD). Other independent 2024–2025 growth probes agree with `VCDM-M2`: `KiDS-Legacy` gives a small shift ($+0.45/+0.77$), while `DESI DR1 Full-Shape` ($-0.46/-0.24$) and `ACT DR6 Lensing` ($-0.89/-0.49$) further support the model.

### Table 5. 2024–2026 Structure-Growth Budget on Top of Baseline Benchmarks (RSD + Analytic Penalties from DES Y6 / KiDS-Legacy / DESI FS / ACT Lens)

| Dataset / Model | Base $\Delta\chi^2$ | $\Delta\chi^2_{\mathrm{RSD}}$ (10 bins) | $+ \text{DES Y6}$ (MAP / comb.) | $+ \text{KiDS-L}$ (2025) | $+ \text{DESI-FS}$ | $+ \text{ACT-L}$ ($S_8$) | Net $\Delta\chi^2$ (MAP Y6+RSD) | Net $\Delta\mathrm{BIC}$ (MAP Y6+RSD) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ***Set I (`camspec_none`)*** ($\ln N = 9.21$) | | | | | | | | |
| **VCDM-M2 ($\Delta k=0$)** | **$-8.29$** | **$-0.33$** | **$+6.51$ / $+4.61$** | **$+0.45$** | **$-0.46$** | **$-0.89$** | **$-2.10$** | **$-2.10$** |
| Mirage ($\Delta k=1$) | $-7.32$ | $-0.53$ | $+9.04$ / $+4.74$ | $+0.94$ | $-0.52$ | $-1.02$ | $+1.20$ | $+10.41$ |
| CPL ($\Delta k=2$) | $-9.91$ | $+2.68$ | $+16.87$ / $+7.24$ | $+2.95$ | $-0.50$ | $-1.12$ | $+9.64$ | $+28.06$ |
| BA ($\Delta k=2$) | $-9.99$ | $+2.45$ | $+15.70$ / $+7.06$ | $+2.61$ | $-0.52$ | $-1.12$ | $+8.16$ | $+26.58$ |
| ***Set II (`pactspt_desdovekie`)*** ($\ln N = 7.83$) | | | | | | | | |
| **VCDM-M2 ($\Delta k=0$)** | **$-13.15$** | **$-0.37$** | **$+5.56$ / $+3.84$** | **$+0.77$** | **$-0.24$** | **$-0.49$** | **$-7.96$** | **$-7.96$** |
| Mirage ($\Delta k=1$) | $-12.78$ | $-0.51$ | $+5.84$ / $+3.92$ | $+0.83$ | $-0.24$ | $-0.50$ | $-7.44$ | $+0.39$ |
| CPL ($\Delta k=2$) | $-12.83$ | $-0.44$ | $+5.78$ / $+3.94$ | $+0.82$ | $-0.24$ | $-0.50$ | $-7.48$ | $+8.18$ |
| BA ($\Delta k=2$) | $-12.56$ | $-0.43$ | $+5.50$ / $+3.56$ | $+0.76$ | $-0.24$ | $-0.49$ | $-7.48$ | $+8.18$ |

*(Note: net values in the right-hand columns are computed prior to rounding individual terms; the combined penalty $+3.84$ is evaluated from the rounded $S_8 = 0.8293$ and differs from the full-chain value $+3.83$ by $0.01$.)*

---

## 6. Discussion

### 6.1. Effective Macroscopic Transport Law and Equivalent Representations of $V_{\ast}$

The central theoretical question of the model is the physical origin of the dimensionless number $V_{\ast}/\ell_P^3 \approx 5.35 \times 10^{182}$. We propose treating Eq. (4) not as a fundamental microscopic action, but as an **effective macroscopic transport (dissipative) law of the current phase of the Universe**—analogous to effective transport equations in hydrodynamics and condensed-matter physics, where complex nonlinear microphysics collapses into a single effective coefficient (such as viscosity $\eta$ or diffusivity $D$) that remains constant within a given phase and cannot be derived from the macro-equation alone.

From this viewpoint, three constant algebraic reformulations of the `VCDM-M2` equation—together with its present-epoch relaxation projection—are not competing hypotheses, but equivalent macroscopic representations of one and the same spacetime transport coefficient:

1. **4D-volume growth ceiling ($K_4 = c V_{\ast}$):** rewritten in terms of the horizon radius, Eq. (4) takes the form

   $$R_H^3\thinspace\dot{R}_H = c V_{\ast}\thinspace\Omega_{\mathrm{DE}}(t) \le K_4 \equiv c V_{\ast} \quad [\text{m}^4/\text{s}], \qquad \text{(12)}$$

   fixing the vacuum-limit growth rate of 4D volume to $\frac{d(R_H^4)}{dt} = 4 K_4 = \mathrm{const}$ (in the spirit of holographic complexity–volume duality [42] and fourth-order transport laws $R^3\dot{R} = K_4$).
2. **Parabolic diffusion in horizon-entropy space ($D_S = 4\pi^2 c V_{\ast}/\ell_P^4$):** Eq. (6) is equivalent to $\frac{d(S_H^2)}{dt} = D_S$ ($\dot{S}_H \propto 1/S_H$ in the vacuum limit), where $D_S$ acts as an intensive permeability parameter of spacetime without requiring $V_{\ast}$ to correspond to any localized geometric object in the early Universe.
3. **Present-epoch horizon relaxation scale ($\tau_{\ast}$):** factoring the buffer volume $V_{\mathrm{buf}} = 4 V_{\ast}^{(\Lambda)}$ by the surface area of today's Hubble horizon $A_{H0} = 4\pi R_{H0}^2 = 4 S_{H0}\ell_P^2$ ($S_{H0} = 2.27 \times 10^{122}$) yields a strictly dimensionally consistent present-epoch projection:

   $$V_{\mathrm{buf}} = A_{H0}\cdot c\tau_{\ast} \quad \Longleftrightarrow \quad V_{\ast}^{(\Lambda)} = \frac{A_{H0}}{4}\cdot c\tau_{\ast} = \left(S_{H0}\thinspace\ell_P^2\right) c\tau_{\ast}, \qquad \tau_{\ast} \approx 8.43\thinspace\text{Gyr}, \qquad H_0\tau_{\ast} \approx 0.581, \qquad \text{(13)}$$

   matching the order of magnitude of the Hubble relaxation timescale in causal Israel–Stewart bulk-viscous cosmology ($H_0\tau \sim \mathcal{O}(1)$ [43]).
4. **Energy balance of a single Hubble tick:** introducing the Gibbons–Hawking temperature $k_B T_H = \frac{\hbar H}{2\pi}$ and entropy-flux power $P_H = k_B T_H \dot{S}_H$, Eq. (3) rewrites as

   $$\rho_{\mathrm{DE}} c^2 = \frac{P_H \cdot t_H}{V_{\mathrm{buf}}}, \qquad t_H \equiv \frac{1}{H}, \qquad V_{\mathrm{buf}} = \frac{8\pi}{3} V_{\ast} \approx 4.48 \times 10^{183}\thinspace\ell_P^3, \qquad \text{(14)}$$

   linking dark-energy density to the entropy-generation energy over one Hubble tick $t_H$ distributed across the effective buffer volume $V_{\mathrm{buf}}$.

### 6.2. Limitations, Open Tensions, and Responses to Potential Criticism

An honest scientific audit requires explicitly stating six open vulnerabilities and methodological limitations of `VCDM-M2`:

1. **Look-elsewhere effect (penalty for selecting integer $(q=4, m=1)$):** one may object that $\Delta k = 0$ ignores a possible post-hoc selection of exponents $(q, m)$. Two points apply: (i) the pair $(q=4, m=1)$ is uniquely singled out theoretically as the sole linear coupling $\Lambda_{\mathrm{eff}} \propto \dot{S}_H$ to area entropy $S_H \propto R_H^2$; (ii) even after imposing a strict discrete look-elsewhere penalty over a 12-pair grid ($q \in \lbrace 1\text{–}6 \rbrace$, $m \in \lbrace 1, 2 \rbrace$, $\ln 12 = 2.48$), `VCDM-M2` retains a positive Bayes factor on both datasets ($\ln B_{\mathrm{eff}} = +1.55$ on Set I and $+4.00$ on Set II).
2. **Hubble constant ($H_0$) tension:** `VCDM-M2` does not alleviate, and instead worsens, the conflict with the local SH0ES distance ladder ($73.04 \pm 1.04\thinspace\text{km/s/Mpc}$ [35]): tension grows from $4.49\sigma\text{–}4.56\sigma$ in $\Lambda\text{CDM}$ to **$5.38\sigma\text{–}5.48\sigma$**. This behavior is shared by all late-time phantom-crossing models (Mirage, F42, CPL, BA, HoloEoS) at fixed sound horizon $r_d$. If local $H_0 \approx 73$ proves to be systematics-free new physics, the model will require a separate early-Universe mechanism reducing $r_d$.
3. **DES Y6 (2026) weak-lensing tension:** the $S_8$ tension with DES Y6 is $2.63\sigma\text{–}2.85\sigma$ under combined uncertainty $\sigma_{\mathrm{obs}}\oplus\sigma_{\mathrm{mod}}$ ($\Delta\chi^2_{\mathrm{Y6}} = +3.84\text{ to }+4.61$; up to $+5.56\text{ to }+6.51$, or $3.11\sigma\text{–}3.36\sigma$, in a conservative fixed-MAP upper bound). Although `VCDM-M2` holds 1st place in $\Delta\mathrm{BIC}$ under the DES Y6 penalty and agrees with KiDS-Legacy, DESI Full-Shape, and RSD, the DES Y6 penalty is substantial. Moreover, Table 5 uses an analytic Gaussian approximation; a full joint MCMC with the raw DES Y6 3x2pt likelihood and forthcoming Euclid / Rubin data will be decisive.
4. **Background degeneracies in $(q, m)$ and $\Lambda_0 < 0$:** Strikes 2 and 3 show that current background data do not distinguish the linear response $(q=4, m=1)$ from the quadratic node $(q=5, m=2)$ along the $q - m \approx 3$ ridge ($\Delta\chi^2 = +0.62$) and do not exclude a negative bare cosmological constant admixture $\Lambda_0 < 0$ ($f_{\mathrm{dyn}} = 1.5$: $\Delta\chi^2 = +0.15$). Choosing $(4, 1, 1)$ rests on minimality ($\Delta k = 0$, zero bare $\Lambda_0$, and linearity in $\dot{S}_H$), while empirical separation will require full DESI and Euclid releases.
5. **Unobservability of the ultra-large-scale ISW signature and independent `CLASS-VCDM` verification:** the intrinsic difference between exact VCDM ($\Gamma \equiv 0$), PPF, and $\Lambda\text{CDM}$ in the late ISW effect and ISW $\times g$ tomography at $\ell \le 30$ is swamped by cosmic variance ($\le 0.141\sigma$). While Rubicons 2 and 3 validated both asymptotic regimes ($K \sim 1$ and $K \gg 100$), an independent cross-check of the full 9-model MCMC in a modified Boltzmann code `CLASS-VCDM` with exact coupling to radiation and neutrinos remains a valuable next step.
6. **Absence of a 4D-covariant micro-derivation and of a first-principles derivation of $V_{\ast}$:** the VCDM realization uses a preferred $1+3\text{D}$ foliation (breaking full 4D diffeomorphism invariance at the auxiliary-field level), and the numerical scale $V_{\ast} \approx 5.35 \times 10^{182}\thinspace\ell_P^3$ remains a phenomenological input, just like $\Lambda_0$ in $\Lambda\text{CDM}$.

---

## 7. Conclusion and Reproducibility

We have formulated and thoroughly tested the parameter-free ($\Delta k = 0$) cosmological model `VCDM-M2`, in which dark energy is generated by the growth rate of the Hubble-horizon entropy ($\Lambda_{\mathrm{eff}} = \frac{\ell_P^2}{c V_{\ast}^{(\Lambda)}}\dot{S}_H$) under strict independent conservation of matter and radiation.

* **Observational summary:** with zero added shape parameters, the model reproduces the DESI DR2 smooth phantom crossing ($z_\times = 0.541\text{–}0.542 \pm 0.009$, $w_0 = -0.876 \pm 0.001$), ranks decisively 1st in Bayes factor $\ln B$, $\Delta\mathrm{AIC}$, and $\Delta\mathrm{BIC}$ among 9 leading 2025–2026 models across two independent raw datasets ($\ln B = +4.03 \pm 0.10$ on Set I without supernovae and $\ln B = +6.48 \pm 0.06$ on Set II with ACT DR6, SPT-3G D1, and DES-Dovekie), recovers the integer exponent $q = 4$ across all 5 SN catalogs, DESI jackknife, and without CMB, verifies the safety of PPF to $10^{-3}$ in $\chi^2_{\mathrm{low}\ell.\mathrm{TT}}$, and remains 1st in $\Delta\mathrm{BIC}$ after adding 10 RSD bins and the DES Y6 (2026) penalty.
* **Falsifiable predictions:** the model rigidly predicts the narrow corridor $w_0 = -0.876 \pm 0.002$ and $z_\times = 0.542 \pm 0.010$ (with no tuning freedom), unchanged $\sigma_8(0) \approx 0.808\text{–}0.812$ at $S_8 \approx 0.826\text{–}0.829$, and the absence of an eternal de Sitter future. Any displacement of observed $(w_0, z_\times)$ outside this tight corridor, or confirmation of $S_8 < 0.79$ with precision $\lesssim 0.006$, will unambiguously falsify the model.

### Reproducibility and List of Figures

All source code (with automated `--selftest` verified on Python 3.14 / NumPy 2.x), text reports, and 7 figures at 200 DPI are published in the open repository [https://github.com/eestebesov/vcdm-m2](https://github.com/eestebesov/vcdm-m2) and archived on Zenodo via GitHub release integration (DOI linked in `README.md` and `CITATION.cff`):
1. `run_vcdm_m2_full_benchmark_en.py` (`v1.9.1-en`) — 9-model `Cobaya + CAMB` MCMC benchmark, $\Delta\mathrm{AIC/BIC/DIC}$, TG-RIS and Laplace $\ln B$.
2. `run_vcdm_torture_test_en.py` (`v1.1.1-en`) — C++17 engine for the 5-strike stress test (5 SN catalogs, 5D MCMC $(q, m)$, $\Lambda_0$ test, DESI DR2 jackknife, no-CMB test).
3. `run_vcdm_rubicon2_isw_en.py` (`v1.3.1-en`) — exact 2-ODE/3-ODE `EXACT VCDM vs PPF` audit, raw `planck_2018_lowl.TT`, and ISW $\times$ galaxy tomography.
4. `run_vcdm_rubicon3_growth_en.py` (`v1.2.1-en`) — linear growth $f\sigma_8(z)$ with AP correction across 10 RSD bins, nonlinear $C_L^{\phi\phi}$ in CAMB, and DES Y6 / KiDS-Legacy / ACT DR6 budget.

**Figure Captions (included in the repository under `figures/`):**
* **Figure 1 (`benchmark_dashboard_camspec_none.png`):** 6-panel summary of the 9-model MCMC on Set I (`Planck PR4 CamSpec + DESI DR2`, no SN): 68% contours in $(H_0, \Omega_m)$ and $(\Omega_m, S_8)$ with SH0ES, DES Y6, and KiDS-Legacy bands, reconstructions of $w_{\mathrm{DE}}(z)$ and $\rho_{\mathrm{DE}}(z)/\rho_{\mathrm{DE}}(0)$, summary of $\Delta\mathrm{AIC/BIC/DIC}$ and $-2\ln B$, and normalized Bayesian model weights $P(M_i \mid D)$.
* **Figure 2 (`benchmark_dashboard_pactspt_desdovekie.png`):** Same for Set II (`Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie`); the PEDE outlier ($+66.1$) is placed past the right boundary of Panel 5 with an explicit annotation.
* **Figure 3 (`torture_dashboard_desdovekie.png`):** 6-panel dashboard of the 5-strike stress test (`DES-Dovekie`): stability of $q$ across 5 SN catalogs (Strike 1), 2D ridge $(q, m)$ with $\rho = +0.95$ (Strike 2), bare $\Lambda_0$ profile in $f_{\mathrm{dyn}}$ (Strike 3), 7-bin DESI DR2 jackknife (Strike 4), no-Planck $\Delta\chi^2(q)$ profile (Strike 5), and $\Delta\mathrm{BIC}$ comparison against competing models (8-start optimization).
* **Figure 4 (`rubicon2_dashboard_camspec_none.png`):** Rubicon 2 audit on Set I: sign flip of $\mu_g(k,z)-1$ at $z_\times = 0.542$, potential decay $\Phi(k,0)/\Phi_{\mathrm{init}}$ (`EXACT VCDM` vs. `PPF` vs. `Smooth` vs. $\Lambda\text{CDM}$), late-ISW auto-spectrum ($\ell = 2\text{–}29$), two-bin ISW $\times g$ tomography ($z < 0.54$ and $z > 0.54$), and raw $\Delta\chi^2$ in `planck_2018_lowl.TT`.
* **Figure 5 (`rubicon2_dashboard_pactspt_desdovekie.png`):** Same for Set II (`pactspt_desdovekie`).
* **Figure 6 (`rubicon3_dashboard_camspec_none.png`):** Rubicon 3 audit on Set I: growth curve $f\sigma_8(z)$ vs. 10 independent RSD bins, relative shift $\Delta f\sigma_8 / f\sigma_8(\Lambda\mathrm{CDM})$, $S_8$ decomposition in the $(\Omega_m, \sigma_8)$ plane with DES Y6, KiDS-Legacy, and ACT DR6 bands, growth index $\gamma(z)$, net $\Delta\chi^2$ and $\Delta\mathrm{BIC}$ budget under DES Y6 + RSD, and nonlinear CAMB lensing spectrum $C_L^{\phi\phi}$.
* **Figure 7 (`rubicon3_dashboard_pactspt_desdovekie.png`):** Same for Set II (`pactspt_desdovekie`).

---

## 8. References (Verified Sources)

1. A. De Felice, A. Doll, S. Mukohyama, *A theory of type-II minimally modified gravity*, JCAP **09** (2020) 034, `arXiv:2004.12549`.
2. A. De Felice, S. Mukohyama, M. C. Pookkillath, *Addressing $H_0$ tension by means of VCDM*, Phys. Lett. B **816** (2021) 136201, `arXiv:2009.08718`.
3. DESI Collaboration (M. Abdul Karim et al.), *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints*, `arXiv:2503.14738` (2025).
4. E. Rosenberg, S. Gratton, G. Efstathiou, *CMB power spectra and cosmological parameters from Planck PR4 with CamSpec*, MNRAS **517** (2022) 4620, `arXiv:2205.10869`.
5. M. Tristram et al., *Cosmological parameters derived from the final Planck data release (PR4)*, A&A **682** (2024) A37, `arXiv:2309.10034`.
6. J. Carron, M. Mirmelstein, A. Lewis, *CMB lensing from Planck PR4 maps*, JCAP **09** (2022) 039, `arXiv:2206.07773`.
7. T. Louis et al. (ACT Collaboration), *The Atacama Cosmology Telescope: DR6 Power Spectra, Likelihoods and $\Lambda$CDM Parameters*, `arXiv:2503.14452` (2025); E. Calabrese et al., `arXiv:2503.14454` (2025).
8. E. Camphuis et al. (SPT-3G Collaboration), *SPT-3G D1: CMB temperature and polarization power spectra and cosmology from 2019 and 2020 observations of the SPT-3G Main field*, `arXiv:2506.20707` (2025).
9. D. Brout et al., *The Pantheon+ Analysis: Cosmological Constraints*, ApJ **938** (2022) 110, `arXiv:2202.04077`; D. Rubin et al., *Union Through UNITY: Cosmology with 2,087 SNe Using a Unified Bayesian Framework*, `arXiv:2311.12098`; DES Collaboration (T. M. C. Abbott et al.), *The Dark Energy Survey: Cosmology Results With $\sim 1500$ New High-redshift Type Ia Supernovae Using The Full 5-year Dataset*, ApJL **973** (2024) L14, `arXiv:2401.02929`; B. Popovic et al. (DES Collaboration), *The Dark Energy Survey Supernova Program: A Reanalysis of Cosmology Results and Evidence for Evolving Dark Energy with an Updated Type Ia Supernova Calibration (Dovekie)*, MNRAS (2026), `doi:10.1093/mnras/stag632`, `arXiv:2511.07517`.
10. A. De Felice, E. Di Valentino, L. A. Escamilla, J. Zidich, *Minimal vacuum histories beyond $\Lambda$CDM: model comparison within VCDM*, `arXiv:2611.16407` (2026).
11. G. Borghetto, A. Malhotra, S. Arora, A. De Felice, S. Mukohyama, G. Tasinato, I. Zavala, *Data-Driven Discovery of a Simple Phantom-Crossing Dark Energy Parametrization*, `arXiv:2606.17951` (2026).
12. A. De Felice, B. Gumjudpai, S. Tsujikawa, J. Zidich, *Holographically motivated Hubble-running dark energy: Phantom-divide crossing in VCDM and observational constraints*, `arXiv:2611.17374` (2026).
13. A. De Felice, L. Castiblanco et al., *Phantom memories: how the matter-density PDF records a phantom-crossing expansion history in VCDM*, `arXiv:2611.35574` (2026).
14. DESI Collaboration (K. Lodha et al.), *Extended Dark Energy analysis using DESI DR2 BAO measurements*, `arXiv:2503.14743` (2025).
15. M. Chevallier, D. Polarski, Int. J. Mod. Phys. D **10** (2001) 213, `gr-qc/0009008`; E. V. Linder, Phys. Rev. Lett. **90** (2003) 091301, `astro-ph/0208512`.
16. E. M. Barboza, J. S. Alcaniz, *A parametric model for dark energy*, Phys. Lett. B **666** (2008) 415, `arXiv:0805.1713`.
17. J. Torrado, A. Lewis, *Cobaya: Code for Bayesian Analysis of hierarchical physical models*, JCAP **05** (2021) 057, `arXiv:2005.05290`; A. Lewis, A. Challinor, A. Lasenby, ApJ **538** (2000) 473.
18. X. Li, A. Shafieloo, *A Simple Phenomenological Emergent Dark Energy Model can Resolve the Hubble Tension*, ApJ **883** (2019) L3, `arXiv:1906.08275`.
19. J. D. Barrow, *Graduated inflationary universes*, Phys. Lett. B **235** (1990) 40.
20. J. A. Nájera, I. Banik, H. Desmond, V. Kalaitzidis, *Comparing Measures of the Hubble and BAO Tensions in $\Lambda$CDM and Possible Solutions in $f(Q)$ Gravity*, Galaxies **14**(2) (2026) 19, `arXiv:2510.20964`.
21. P. Adolf, M. Hirsch, S. Krieg, H. Päs, M. Tabet, *Fitting the DESI BAO Data with Dark Energy Driven by the Cohen–Kaplan–Nelson Bound*, JCAP **08** (2024) 048, `arXiv:2406.09964`; Addendum: JCAP **07** (2025) A01, `arXiv:2504.15332`.
22. S. P. Gerrard, *The Two–Four Law: Dark Energy That Responds to Its Own Share of the Universe*, unrefereed preprint `alphaXiv Exclusive` (December 2026), `alphaxiv.org/abs/2612.two-four-law-state-dependent-dark-energy`.
23. J. de Cruz Pérez, A. Gómez-Valent, J. Solà Peracaula, *Dynamical Dark Energy models in light of the latest observations*, Phys. Rev. D **113** (2026) 083521, `arXiv:2512.20616`.
24. J. Solà Peracaula, A. Gómez-Valent, A. González-Fuentes, *$\Lambda$XCDM: a running vacuum strategy for crossing the phantom divide*, `arXiv:2607.26050` (2026).
25. D. Song, *Spacetime Dynamics and Local Entropy Balance on Causal Horizons*, `arXiv:2512.17961` (2025).
26. Ö. Akarsu, A. De Felice, E. Di Valentino et al., *$\Lambda_{\mathrm{s}}$CDM cosmology from a type-II minimally modified gravity*, MNRAS **546**(1) (2026) staf2276, `arXiv:2402.07716`.
27. M. Scherer, M. A. Sabogal, R. C. Nunes, A. De Felice, *Challenging $\Lambda$CDM: $5\sigma$ Evidence for a Dynamical Dark Energy Late-Time Transition*, Phys. Rev. D **112** (2025) 043513, `arXiv:2504.20664`.
28. S. Arora, A. De Felice, S. Mukohyama, *Dynamical dark energy parameterizations in VCDM*, Phys. Rev. D **112** (2025) 123518, `arXiv:2508.03784`.
29. W. Fang, W. Hu, A. Lewis, *Crossing the Phantom Divide with Parameterized Post-Friedmann Dark Energy*, Phys. Rev. D **78** (2008) 087303, `arXiv:0808.3125`.
30. DES Collaboration (T. M. C. Abbott et al.), *Dark Energy Survey Year 6 Results: Cosmological Constraints from Galaxy Clustering and Weak Lensing*, `arXiv:2601.14559` (2026).
31. A. H. Wright et al. (KiDS Collaboration), *KiDS-Legacy: Cosmological constraints from cosmic shear with the complete Kilo-Degree Survey*, `arXiv:2503.19441` (2025).
32. S. Alam et al. (eBOSS Collaboration), *Completed SDSS-IV extended Baryon Oscillation Spectroscopic Survey: Cosmological implications from two decades of spectroscopic surveys at the Apache Point Observatory*, Phys. Rev. D **103** (2021) 083533, `arXiv:2007.08991`; F. Beutler et al., MNRAS **423** (2012) 3430; C. Howlett et al., MNRAS **449** (2015) 848; A. Pezzotta et al., A&A **604** (2017) A33; T. Okumura et al., PASJ **68** (2016) 38.
33. L. Chen, Q.-G. Huang, K. Wang, *Distance Priors from Planck Final Release*, JCAP **02** (2019) 028, `arXiv:1808.05724`; N. Schöneberg, *The 2024 BBN baryon abundance update*, `arXiv:2401.15054` (2024).
34. F. J. Qu et al. (ACT Collaboration), *The Atacama Cosmology Telescope: A Measurement of the DR6 CMB Lensing Power Spectrum and its Implications for Structure Growth*, ApJ **962** (2024) 112, `arXiv:2304.05202`; DESI Collaboration, *DESI 2024 VII: Cosmological Constraints from the Full-Shape Modeling of Clustering Measurements*, JCAP **07** (2025) 028, `arXiv:2411.12022`.
35. A. G. Riess et al. (SH0ES Team), *A Comprehensive Measurement of the Local Value of the Hubble Constant with $1\thinspace\mathrm{km\thinspace s^{-1}\thinspace Mpc^{-1}}$ Uncertainty from the Hubble Space Telescope and the SH0ES Team*, ApJ **934** (2022) L7, `arXiv:2112.04510`.
36. D. A. Easson, P. H. Frampton, G. F. Smoot, *Entropic Accelerating Universe*, Phys. Lett. B **696** (2011) 273, `arXiv:1002.4278`.
37. N. Komatsu, S. Kimura, *Evolution of the universe in entropic cosmologies via different formulations*, Phys. Rev. D **89** (2014) 123501, `arXiv:1402.3755`.
38. M. Li, *A model of holographic dark energy*, Phys. Lett. B **603** (2004) 1, `hep-th/0403127`; C. Gao, F. Wu, X. Chen, Y.-G. Shen, *Holographic dark energy model from Ricci scalar curvature*, Phys. Rev. D **79** (2009) 043511, `arXiv:0712.1394`.
39. H. Gohar, V. Salzano, *A generalized mass-to-horizon relation: a new global approach to entropic cosmologies and its connection to $\Lambda$CDM*, `arXiv:2307.06239` (2023); T. Denkiewicz, H. Gohar, *Mass-to-horizon entropic cosmology: A unified thermodynamic pathway to cosmic acceleration*, Phys. Rev. D (2026), `doi:10.1103/zqkb-bqth`, `arXiv:2512.22103`.
40. Planck Collaboration (N. Aghanim et al.), *Planck 2018 results. V. CMB power spectra and likelihoods*, A&A **641** (2020) A5, `arXiv:1907.12875`.
41. C. P. Robert, D. Wraith, *Computational methods for Bayesian model choice*, AIP Conf. Proc. **1193** (2009) 251, `arXiv:0907.5123`; J. D. McEwen, C. G. R. Wallis, M. A. Price, A. Spurio Mancini, *Machine learning assisted Bayesian model comparison: learnt harmonic mean estimator*, `arXiv:2111.12720` (2021).
42. L. Susskind, *Computational Complexity and Black Hole Horizons*, `arXiv:1402.5674` (2014).
43. W. Israel, J. M. Stewart, *Transient relativistic thermodynamics and kinetic theory*, Annals Phys. **118** (1979) 341; R. Maartens, *Dissipative cosmology*, Class. Quant. Grav. **12** (1995) 1455.
